# Source 07_brain_injury.R and 08_brain_injury_scan.R first.
# Chi-squared component scores; the final scan is still permutation-calibrated.

brain_scan_setup <- function(x, y, K) {
  n <- length(x)
  K <- min(as.integer(K), length(unique(x))-1L, length(unique(y))-1L)
  stopifnot(n == length(y), K >= 1, all(is.finite(x)), all(is.finite(y)))
  A <- brain_scan_basis(x, K); D <- brain_scan_basis(y, K)
  observed <- brain_scan_profile(A, D)
  ref <- vapply(seq_len(K), function(k)
    dependence::indeptest(x, y, p=k, q=k, basis="poly", ties="average",
                          test="Pillai")$P_stat, 0)
  if (!isTRUE(all.equal(observed, ref, tolerance=1e-9)))
    stop("Profile differs from corrected package.")
  masks <- vapply(seq_len(K), function(k)
    as.numeric(outer(seq_len(K), seq_len(K), function(i,j) i<=k & j<=k)),
    numeric(K*K))
  draw <- function(R) {
    stopifnot(length(R)==1L, R>=1L, R==as.integer(R))
    ans <- matrix(NA_real_, R, K)
    for (b in seq_len(R)) {
      C <- crossprod(A, D[sample.int(n), , drop=FALSE])
      ans[b, ] <- n * drop(crossprod(masks, as.vector(C*C)))
    }
    ans
  }
  list(K=K, observed=observed, draw=draw)
}

brain_chisq_summary <- function(observed, calibration) {
  K <- length(observed); B <- nrow(calibration)
  # Work in log tails to avoid underflow and artificial ties among tiny p-values.
  obs_logp <- pchisq(observed, df=seq_len(K)^2, lower.tail=FALSE, log.p=TRUE)
  null_logp <- matrix(NA_real_, B, K)
  for (k in seq_len(K))
    null_logp[, k] <- pchisq(calibration[, k], df=k*k, lower.tail=FALSE, log.p=TRUE)
  obs_min <- min(obs_logp)
  hit <- apply(null_logp, 1, min) <= obs_min + 1e-12*max(1, abs(obs_min))
  list(p_value=(1+sum(hit))/(B+1), k_min=which.min(obs_logp),
       cell_logp=obs_logp, hits=hit)
}

# Standalone implementation: no pilot permutations are drawn or discarded.
brain_scan_chisq_pair <- function(x, y, K=5L, B=49999L, seed=20261028L) {
  z <- brain_scan_setup(x, y, K)
  set.seed(seed)
  r <- brain_chisq_summary(z$observed, z$draw(B))
  r$hits <- sum(r$hits)
  c(list(K=z$K, profile=z$observed, B=B, seed=seed), r)
}

# Paired comparison: both maps are applied to the SAME calibration draws.
# The pilot is generated solely to reproduce the empirical-map comparator.
compare_brain_scan_pair <- function(x, y, K=5L, R_pilot=20000L,
                                    B=49999L, seed=20261028L) {
  started <- proc.time()[["elapsed"]]
  z <- brain_scan_setup(x, y, K)
  setup_seconds <- proc.time()[["elapsed"]] - started
  K <- z$K
  set.seed(seed)
  started <- proc.time()[["elapsed"]]
  pilot <- z$draw(R_pilot)
  cells <- lapply(seq_len(K), function(k) sort(pilot[, k]))
  pilot_seconds <- proc.time()[["elapsed"]] - started
  started <- proc.time()[["elapsed"]]
  calibration <- z$draw(B)
  calibration_seconds <- proc.time()[["elapsed"]] - started
  started <- proc.time()[["elapsed"]]
  cell_p <- function(v, k)
    (1+R_pilot-findInterval(v-1e-12*pmax(1,abs(v)),cells[[k]]))/(R_pilot+1)
  obs_p <- vapply(seq_len(K), function(k) cell_p(z$observed[k], k), 0)
  null_p <- matrix(NA_real_, B, K)
  for(k in seq_len(K)) null_p[,k] <- cell_p(calibration[,k], k)
  emp_hit <- apply(null_p,1,min) <= min(obs_p)+1e-14
  empirical_map_seconds <- proc.time()[["elapsed"]] - started
  started <- proc.time()[["elapsed"]]
  chi <- brain_chisq_summary(z$observed, calibration)
  chisq_map_seconds <- proc.time()[["elapsed"]] - started
  # Paired SE accounts for the shared outer draws; conditional on the pilot map.
  delta <- as.integer(chi$hits)-as.integer(emp_hit)
  list(K=K, p_empirical=(1+sum(emp_hit))/(B+1), p_chisq=chi$p_value,
       k_empirical=which.min(obs_p), k_chisq=chi$k_min,
       paired_difference_se=sd(delta)*sqrt(B)/(B+1),
       chisq_mc_se=sqrt(((sum(chi$hits)+0.5)/(B+1)) *
                          (1-(sum(chi$hits)+0.5)/(B+1))/B),
       setup_seconds=setup_seconds, pilot_seconds=pilot_seconds,
       calibration_seconds=calibration_seconds,
       empirical_map_seconds=empirical_map_seconds, chisq_map_seconds=chisq_map_seconds)
}

run_brain_scan_cell_comparison <- function(data_file, previous_scan, output_dir,
                                            R_pilot=20000L, B=49999L,
                                            seed=20261028L) {
  check_brain_midranks()
  dat <- prepare_brain_data(data_file)
  previous <- readRDS(previous_scan)
  stopifnot(identical(unname(tools::md5sum(data_file)), previous$metadata$input_md5))
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files=TRUE,no..=TRUE)))
    stop("output_dir must be new or empty.")
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed",.GlobalEnv,inherits=FALSE))
    get(".Random.seed",.GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
    } else assign(".Random.seed",old_seed,.GlobalEnv)
  },add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  ij <- which(upper.tri(matrix(0,ncol(dat),ncol(dat))),arr.ind=TRUE)
  ans <- vector("list",nrow(ij))
  K <- as.integer(floor(nrow(dat)^0.31))+1L
  for(i in seq_len(nrow(ij))) {
    message(sprintf("Paired cell-calibration comparison %d/55",i))
    ans[[i]] <- compare_brain_scan_pair(dat[[ij[i,1]]],dat[[ij[i,2]]],K,
                                        R_pilot,B,seed+1000L*i)
  }
  tab <- cbind(data.frame(var1=names(dat)[ij[,1]],var2=names(dat)[ij[,2]]),
               do.call(rbind,lapply(ans,as.data.frame)))
  key <- function(d) paste(d$var1,d$var2,sep="|")
  ix <- match(key(tab),key(previous$comparison))
  stopifnot(!anyNA(ix))
  if (R_pilot==previous$metadata$R_pilot && B==previous$metadata$B &&
      seed==previous$metadata$seed)
    stopifnot(isTRUE(all.equal(tab$p_empirical,previous$comparison$p_scan[ix],tolerance=1e-12)))
  tab$q_empirical <- p.adjust(tab$p_empirical,"BH")
  tab$q_chisq <- p.adjust(tab$p_chisq,"BH")
  tab$selected_empirical <- tab$q_empirical <= 0.05
  tab$selected_chisq <- tab$q_chisq <= 0.05
  tab$decision_changed <- tab$selected_empirical != tab$selected_chisq
  tab$empirical_total_seconds <- with(tab,setup_seconds+pilot_seconds+
                                      calibration_seconds+empirical_map_seconds)
  tab$chisq_total_seconds <- with(tab,setup_seconds+calibration_seconds+chisq_map_seconds)
  meta <- list(R_pilot=R_pilot,B=B,seed=seed,K=K,weights="uniform",ties="average",
                input_md5=unname(tools::md5sum(data_file)),session=sessionInfo(),
                timing="Stage totals sharing identical outer draws; not two independent wall-clock runs")
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(tab,file.path(output_dir,"brain_scan_cell_comparison.csv"),row.names=FALSE)
  saveRDS(list(comparison=tab,metadata=meta),file.path(output_dir,"brain_scan_cell_comparison.rds"))
  capture.output(meta,file=file.path(output_dir,"run_metadata.txt"))
  message("Empirical cells: ",sum(tab$selected_empirical),"; chi-squared cells: ",
          sum(tab$selected_chisq),"; shared: ",sum(tab$selected_empirical & tab$selected_chisq))
  print(tab[tab$decision_changed,c("var1","var2","q_empirical","q_chisq")])
  print(colSums(tab[c("empirical_total_seconds","chisq_total_seconds","pilot_seconds")]))
  invisible(tab)
}
