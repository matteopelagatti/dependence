# Brain-injury application: explicit polynomial mid-ranks, order ceiling 3.
# Adapted from May2026/Brain application.R (2026-10-28).
# Source this file, then call run_brain_injury(data_file, output_dir).
# Restricted input data are read in place and are never copied or saved.

check_brain_midranks <- function() {
  x <- c(1, 1, 2, 3, 3, 4, 5, 5, 6, 7, 7, 8)
  y <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8)
  z <- dependence::indeptest(x, y, p = 1, q = 1, basis = "poly",
                            ties = "average", test = c("Pillai", "Bartlett"))
  expected <- length(x) * stats::cor(rank(x), rank(y))^2
  if (!isTRUE(all.equal(z$P_stat, expected, tolerance = 1e-10)) ||
      length(z$B_pvalue) != 1L || !is.finite(z$B_pvalue))
    stop("Installed dependence fails the exact mid-rank check. Install/load ",
         "the corrected repository version before running this application.")
  invisible(TRUE)
}

prepare_brain_data <- function(data_file) {
  raw <- utils::read.csv(data_file, na.strings = c("n/a", "NA", ""),
                         stringsAsFactors = FALSE, check.names = FALSE)
  # Preserve the original analysis population and pooling conventions.
  # Refuse a different file layout rather than apply row exclusions blindly.
  required <- c("Age", "Education", "GOSE", "DTLA", "BNT",
                "ChapmanCorrect", "MECconv", "BDAE", "GCS",
                "Langue", "FASmean", "P", "animals", "vetements")
  if (nrow(raw) != 145L || !all(required %in% names(raw)))
    stop("Expected the original 145-row BrainInjury.csv with named columns: ",
         paste(required, collapse = ", "))
  excluded <- c(5L, 10L, 14L, 17L, 25L, 28L, 45L, 46L, 105L, 139L)
  d <- raw[-excluded, required, drop = FALSE]
  for (nm in required) {
    v <- d[[nm]]
    z <- suppressWarnings(as.numeric(as.character(v)))
    if (any(!is.na(v) & is.na(z))) stop("Non-numeric values in column ", nm)
    d[[nm]] <- z
  }
  if (anyNA(d$Langue) || any(!d$Langue %in% c(1, 2)))
    stop("Langue must be 1 (French) or 2 (English).")
  dat <- d[c("Age", "Education", "GOSE", "DTLA", "BNT",
             "ChapmanCorrect", "MECconv", "BDAE", "GCS")]
  dat$LF <- ifelse(d$Langue == 2, d$FASmean, d$P)
  dat$CF <- ifelse(d$Langue == 2, d$animals, d$vetements)
  names(dat) <- c("Age", "Edu", "GOSE", "DTLA", "BNT", "CC", "MEC",
                  "BDAE", "GCS", "LF", "CF")
  if (any(!is.finite(as.matrix(dat)))) stop("Non-finite values after preprocessing.")
  if (any(vapply(dat, function(z) length(unique(z)) < 2L, logical(1))))
    stop("Each variable needs at least two distinct values.")
  dat
}

run_brain_injury <- function(data_file, output_dir, run_comparators = TRUE,
                             genest_B = 1000L, brs_R = 199L,
                             seed = 20260627L) {
  packages <- c("dependence", "xtable",
                if (run_comparators) c("MixedIndTests", "energy"))
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
  check_brain_midranks()
  stopifnot(length(genest_B) == 1L, genest_B >= 1, genest_B == as.integer(genest_B),
            length(brs_R) == 1L, brs_R >= 1, brs_R == as.integer(brs_R))
  # Use a new directory so an incomplete run cannot masquerade as an old run.
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE,
                                                 no.. = TRUE)))
    stop("output_dir must be new or empty.")
  dat <- prepare_brain_data(data_file)
  n <- nrow(dat); v <- names(dat); nv <- ncol(dat); pq <- 3L; fdr <- 0.05
  orders <- pmin(pq, vapply(dat, function(z) length(unique(z))-1L, integer(1)))
  ij <- which(upper.tri(matrix(0, nv, nv)), arr.ind = TRUE)
  methods <- c("Bn", "Pn", if (run_comparators) c("Genest", "BRS"))
  pvals <- matrix(NA_real_, nrow(ij), length(methods), dimnames = list(NULL, methods))
  statistics <- matrix(NA_real_, nrow(ij), 2L, dimnames = list(NULL, c("Bn", "Pn")))
  first_p <- numeric(nrow(ij))
  # Set all RNG kinds explicitly; preserve the caller's RNG state afterwards.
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
  for (k in seq_len(nrow(ij))) {
    x <- dat[[ij[k, 1]]]; y <- dat[[ij[k, 2]]]
    px <- orders[ij[k, 1]]; qy <- orders[ij[k, 2]]
    message(sprintf("[%d/55] %s - %s", k, v[ij[k, 1]], v[ij[k, 2]]))
    z <- dependence::indeptest(x, y, p = px, q = qy, basis = "poly",
                              ties = "average", test = c("Pillai", "Bartlett"))
    if (z$p != px || z$q != qy) stop("Unexpected order reduction.")
    statistics[k, ] <- c(z$B_stat, z$P_stat)
    pvals[k, c("Bn", "Pn")] <- c(z$B_pvalue, z$P_pvalue)
    first_p[k] <- dependence::indeptest(x, y, p = px, q = qy, basis = "poly",
                                        ties = "first", test = "Bartlett")$B_pvalue
    if (run_comparators) {
      set.seed(seed + 1000L*k)
      g <- MixedIndTests::TestIndCopula(cbind(x, y), trunc.level = 2,
                                       B = genest_B, par = FALSE, graph = FALSE)
      # MixedIndTests reports percentages, not probabilities, in this field.
      pvals[k, "Genest"] <- g$pvalue$Tn2 / 100
      set.seed(seed + 1000L*k + 500L)
      pvals[k, "BRS"] <- energy::indep.test(x, y, method = "mvI", R = brs_R)$p.value
    }
  }
  if (any(!is.finite(pvals)) || any(pvals < 0 | pvals > 1) ||
      any(!is.finite(first_p))) stop("Invalid p-values; no final results written.")
  # Adjust separately for each procedure, always over the full 55-pair family.
  qvals <- apply(pvals, 2, stats::p.adjust, method = "BH")
  selected <- qvals <= fdr
  first_q <- stats::p.adjust(first_p, method = "BH")
  pairs <- data.frame(var1 = v[ij[, 1]], var2 = v[ij[, 2]],
                      p = unname(orders[ij[, 1]]), q = unname(orders[ij[, 2]]))
  tidy <- do.call(rbind, lapply(methods, function(m)
    data.frame(pairs, method = m, p_value = pvals[, m],
               q_value = qvals[, m], selected = selected[, m])))
  kappa <- function(a, b) {
    observed <- mean(a == b)
    expected <- mean(a)*mean(b) + (1-mean(a))*(1-mean(b))
    if (expected == 1) NA_real_ else (observed-expected)/(1-expected)
  }
  bn <- selected[, "Bn"]
  comparison <- do.call(rbind, lapply(methods, function(m) {
    a <- selected[, m]
    data.frame(test = m, n_significant = sum(a), shared_with_Bn = sum(a & bn),
               Bn_only = sum(bn & !a), other_only = sum(a & !bn),
               kappa_with_Bn = kappa(bn, a))
  }))
  tie_comparison <- data.frame(pairs, p_midrank = pvals[, "Bn"],
                               q_midrank = qvals[, "Bn"],
                               p_first = first_p, q_first = first_q,
                               decision_changed = bn != (first_q <= fdr))
  qmat <- matrix(NA_real_, nv, nv, dimnames = list(v, v))
  qmat[upper.tri(qmat)] <- qvals[, "Bn"]
  qmat[lower.tri(qmat)] <- t(qmat)[lower.tri(qmat)]; diag(qmat) <- 1
  metadata <- list(n = n, p = px, q = qy, basis = "poly", ties = "average",
                   fdr = fdr, adjustment = "BH separately over 55 pairs",
                   seed = seed, genest_B = genest_B, brs_R = brs_R,
                   run_comparators = run_comparators, input_md5 =
                     unname(tools::md5sum(data_file)),
                   package_versions = vapply(packages, function(p)
                     as.character(utils::packageVersion(p)), character(1)),
                   dependence_path = find.package("dependence"),
                   dependence_numeric_method = deparse(body(getFromNamespace(
                     "indeptest.numeric.numeric", "dependence"))),
                   session = utils::sessionInfo())
  result <- list(metadata = metadata, comparison = comparison,
                 pairs = tidy, statistics = statistics, qv_Bn = qmat,
                 tie_comparison = tie_comparison)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tidy, file.path(output_dir, "brain_pairwise.csv"), row.names = FALSE)
  utils::write.csv(comparison, file.path(output_dir, "brain_comparison.csv"), row.names = FALSE)
  utils::write.csv(tie_comparison, file.path(output_dir, "brain_tie_comparison.csv"),
                   row.names = FALSE)
  utils::write.csv(qmat, file.path(output_dir, "brain_Bn_qvalues.csv"))
  saveRDS(result, file.path(output_dir, "brain_results.rds"))
  capture.output(metadata, file = file.path(output_dir, "run_metadata.txt"))
  fmt <- matrix("", nv, nv, dimnames = list(v, v))
  for (k in seq_len(nrow(ij))) {
    value <- qvals[k, "Bn"]
    cell <- if (value < 0.001) "$<0.001$" else formatC(value, format = "f", digits = 3)
    if (value <= fdr) cell <- paste0("\\textbf{", cell, "}")
    fmt[ij[k, 1], ij[k, 2]] <- cell
  }
  print(xtable::xtable(fmt, label = "tab:brain_qvalues",
        caption = paste0("BH-adjusted $q$-values for all 55 pairs; $B_n$ with ",
                         "polynomial mid-rank scores and order ceiling 3, capped at ",
                         "the number of distinct values minus one in each margin. ",
                         "Bold entries have adjusted $p$-values at most $0.05$.")),
        file = file.path(output_dir, "table_brain_qvalues.tex"),
        sanitize.text.function = identity)
  print(xtable::xtable(comparison, label = "tab:brain_comparison", digits = 3),
        file = file.path(output_dir, "table_brain_comparison.tex"),
        include.rownames = FALSE)
  grDevices::pdf(file.path(output_dir, "BrainInjury_heatmap.pdf"), width = 7, height = 6)
  tryCatch({
    graphics::par(mar = c(6, 6, 3, 2))
    upper <- qmat; upper[lower.tri(upper, diag = TRUE)] <- NA_real_
    graphics::image(seq_len(nv), seq_len(nv),
                    t(pmin(-log10(pmax(upper[nv:1, ], 1e-6)), 6)),
                    col = grDevices::hcl.colors(20, "Blues", rev = TRUE),
                    axes = FALSE, xlab = "", ylab = "",
                    main = "Bn: polynomial mid-ranks; BH-adjusted p-values")
    graphics::axis(1, at = seq_len(nv), labels = v, las = 2)
    graphics::axis(2, at = seq_len(nv), labels = rev(v), las = 1)
    graphics::points(ij[bn, 2], nv+1-ij[bn, 1], pch = 16, col = "red3", cex = 0.7)
  }, finally = grDevices::dev.off())
  print(comparison)
  message("Bn discoveries with mid-ranks: ", sum(bn),
          "; with first ranks in the same package: ", sum(first_q <= fdr),
          "; changed decisions: ", sum(tie_comparison$decision_changed))
  invisible(result)
}
