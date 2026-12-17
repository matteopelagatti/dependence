# Source 07_brain_injury.R and 08_brain_injury_scan.R first.
# Full-test elapsed times on the same data and in the same R session.
time_brain_methods <- function(data_file, output_dir) {
  check_brain_midranks()
  stopifnot(requireNamespace("MixedIndTests", quietly = TRUE))
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE,
                                                 no.. = TRUE)))
    stop("output_dir must be new or empty.")
  dat <- prepare_brain_data(data_file)
  ij <- which(upper.tri(matrix(0, ncol(dat), ncol(dat))), arr.ind = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  out <- vector("list", nrow(ij))
  for (i in seq_len(nrow(ij))) {
    x <- dat[[ij[i,1]]]; y <- dat[[ij[i,2]]]
    message(sprintf("Timing pair %d/55", i))
    # Alternate execution order to reduce systematic warm-up/order effects.
    methods <- if (i %% 2) c("scan", "Genest") else c("Genest", "scan")
    elapsed <- pvalues <- setNames(numeric(2), c("scan", "Genest"))
    for (m in methods) {
      gc(verbose = FALSE)
      started <- proc.time()[["elapsed"]]
      if (m == "scan") {
        a <- brain_scan_pair(x, y, K=5L, R_pilot=20000L, B=49999L,
                             seed=20261028L + 1000L*i)
        pvalues[m] <- a$p_value
      } else {
        set.seed(20260627L + 1000L*i)
        a <- MixedIndTests::TestIndCopula(cbind(x,y), trunc.level=2,
                                         B=1000L, par=FALSE, graph=FALSE)
        pvalues[m] <- a$pvalue$Tn2/100
      }
      elapsed[m] <- proc.time()[["elapsed"]] - started
    }
    out[[i]] <- data.frame(var1=names(dat)[ij[i,1]], var2=names(dat)[ij[i,2]],
                           scan_seconds=unname(elapsed["scan"]),
                           Genest_seconds=unname(elapsed["Genest"]),
                           p_scan=unname(pvalues["scan"]),
                           p_Genest=unname(pvalues["Genest"]))
  }
  out <- do.call(rbind, out)
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
  write.csv(out, file.path(output_dir,"brain_timing.csv"),row.names=FALSE)
  capture.output(list(session=sessionInfo(), platform=Sys.info(),
    scan=list(pilot=20000L, calibration=49999L), Genest=list(B=1000L,par=FALSE),
    scope="Full pairwise tests, including basis/profile checks; excludes data loading, GC, BH and file output"),
    file=file.path(output_dir,"timing_metadata.txt"))
  print(colSums(out[c("scan_seconds","Genest_seconds")]))
  invisible(out)
}
