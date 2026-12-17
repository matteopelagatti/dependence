# Source 07_brain_injury.R first. This is a conditional permutation extension
# of the paper's square-order Pillai scan, not the continuous-null tabulation.

brain_scan_basis <- function(x, K) unclass(stats::poly(rank(x, ties.method = "average"), K))

brain_scan_profile <- function(A, B) {
  K <- ncol(A)
  C <- crossprod(A, B)^2
  nrow(A) * vapply(seq_len(K), function(k) sum(C[seq_len(k), seq_len(k)]), 0)
}

brain_scan_pair <- function(x, y, K = 5L, R_pilot = 20000L,
                            B = 49999L, seed = 20261028L) {
  n <- length(x)
  K <- min(K, length(unique(x))-1L, length(unique(y))-1L)
  stopifnot(n == length(y), K >= 1L, R_pilot >= 1L, B >= 1L,
            all(is.finite(x)), all(is.finite(y)))
  A <- brain_scan_basis(x, K); D <- brain_scan_basis(y, K)
  observed <- brain_scan_profile(A, D)
  # Check the shortcut against the corrected package at every admissible order.
  reference <- vapply(seq_len(K), function(k)
    dependence::indeptest(x, y, p = k, q = k, basis = "poly",
                          ties = "average", test = "Pillai")$P_stat, 0)
  if (!isTRUE(all.equal(observed, reference, tolerance = 1e-9)))
    stop("Mid-rank scan profile disagrees with dependence::indeptest().")
  masks <- vapply(seq_len(K), function(k)
    as.numeric(outer(seq_len(K), seq_len(K), function(i,j) i <= k & j <= k)),
    numeric(K*K))
  draw <- function(R) {
    ans <- matrix(NA_real_, R, K)
    for (b in seq_len(R)) {
      C <- crossprod(A, D[sample.int(n), , drop = FALSE])
      ans[b, ] <- n * drop(crossprod(masks, as.vector(C*C)))
    }
    ans
  }
  set.seed(seed)
  pilot <- draw(R_pilot)
  cells <- lapply(seq_len(K), function(k) sort(pilot[, k]))
  # Inclusive upper tails, with tolerance for floating-point equality.
  cell_p <- function(z, k)
    (1 + R_pilot - findInterval(z - 1e-12*pmax(1, abs(z)), cells[[k]])) /
    (R_pilot + 1)
  observed_p <- vapply(seq_len(K), function(k) cell_p(observed[k], k), 0)
  # With uniform weights, multiplying every cell p-value by K is immaterial.
  observed_min <- min(observed_p)
  # A second batch calibrates the *whole* scan, conditional on the pilot map.
  # The observed and calibration datasets use exactly the same fixed map.
  calibration <- draw(B)
  calibration_p <- matrix(NA_real_, B, K)
  for (k in seq_len(K)) calibration_p[, k] <- cell_p(calibration[, k], k)
  min_p <- apply(calibration_p, 1, min)
  hits <- sum(min_p <= observed_min + 1e-14)
  list(K = K, profile = observed, cell_pvalues = observed_p,
       k_min = which.min(observed_p), hits = hits, p_value = (1+hits)/(B+1),
       mc_se = sqrt(((hits+0.5)/(B+1))*(1-(hits+0.5)/(B+1))/B))
}

run_brain_scan <- function(data_file, output_dir, fixed_results,
                            R_pilot = 20000L, B = 49999L,
                            seed = 20261028L) {
  check_brain_midranks()
  dat <- prepare_brain_data(data_file)
  fixed <- readRDS(fixed_results)
  if (!identical(unname(tools::md5sum(data_file)), fixed$metadata$input_md5))
    stop("Fixed-order results refer to a different input file.")
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE,
                                                 no.. = TRUE)))
    stop("output_dir must be new or empty.")
  n <- nrow(dat); K <- as.integer(floor(n^0.31))+1L
  ij <- which(upper.tri(matrix(0, ncol(dat), ncol(dat))), arr.ind = TRUE)
  old_kind <- RNGkind()
  old_seed <- if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
    get(".Random.seed", .GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  ans <- vector("list", nrow(ij))
  for (i in seq_len(nrow(ij))) {
    message(sprintf("[%d/55] %s - %s", i, names(dat)[ij[i,1]], names(dat)[ij[i,2]]))
    ans[[i]] <- brain_scan_pair(dat[[ij[i,1]]], dat[[ij[i,2]]], K, R_pilot, B,
                                seed + 1000L*i)
  }
  tab <- data.frame(var1 = names(dat)[ij[,1]], var2 = names(dat)[ij[,2]],
                    K = vapply(ans, `[[`, 0, "K"),
                    k_min = vapply(ans, `[[`, 0L, "k_min"),
                    permutation_hits = vapply(ans, `[[`, 0, "hits"),
                    p_scan = vapply(ans, `[[`, 0, "p_value"),
                    mc_se = vapply(ans, `[[`, 0, "mc_se"))
  tab$q_scan <- p.adjust(tab$p_scan, "BH")
  tab$selected_scan <- tab$q_scan <= 0.05
  key <- function(d) paste(d$var1, d$var2, sep = "|")
  fixed_bn <- fixed$pairs[fixed$pairs$method == "Bn", ]
  ix <- match(key(tab), key(fixed_bn))
  stopifnot(!anyNA(ix))
  tab$q_Bn <- fixed_bn$q_value[ix]
  tab$selected_Bn <- fixed_bn$selected[ix]
  tab$decision_changed <- tab$selected_scan != tab$selected_Bn
  metadata <- list(n = n, K_rule = K, weights = "uniform", ties = "average",
                   scan_path = "(k,k), truncated at min(K, distinct(x)-1, distinct(y)-1)",
                   R_pilot = R_pilot, B = B, seed = seed,
                   adjustment = "BH over 55 scan p-values", input_md5 =
                     unname(tools::md5sum(data_file)), session = sessionInfo(),
                   fixed_metadata = fixed$metadata)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(tab, file.path(output_dir, "brain_scan_comparison.csv"), row.names = FALSE)
  saveRDS(list(comparison = tab, profiles = ans, metadata = metadata),
           file.path(output_dir, "brain_scan_results.rds"))
  capture.output(metadata, file = file.path(output_dir, "run_metadata.txt"))
  message("Scan discoveries: ", sum(tab$selected_scan), "; fixed Bn: ",
          sum(tab$selected_Bn), "; shared: ", sum(tab$selected_scan & tab$selected_Bn))
  print(tab[tab$decision_changed, c("var1", "var2", "K", "k_min", "q_scan", "q_Bn")])
  invisible(tab)
}
