#!/usr/bin/env Rscript
# 08_network_meta_analysis.R -- contrast-based graph-theoretical network
# meta-analysis with a weighted least-squares league table and P-score
# ranking. Base R only; the same model is implemented in netmeta/Ruecker 2012.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

nma_wls <- function(d, reference = NULL) {
  trts <- sort(unique(c(d$treat1, d$treat2)))
  if (is.null(reference)) reference <- trts[1]
  others <- setdiff(trts, reference)
  X <- matrix(0, nrow(d), length(others), dimnames = list(NULL, others))
  for (i in seq_len(nrow(d))) {
    a <- d$treat1[i]; b <- d$treat2[i]
    if (b == reference) X[i, a] <- -1
    else if (a == reference) X[i, b] <- 1
    else { X[i, b] <- 1; X[i, a] <- -1 }
  }
  w <- 1 / d$sei^2
  XtWX <- t(X) %*% (X * w)
  beta <- solve(XtWX, t(X) %*% (w * d$yi))
  vcov <- solve(XtWX)
  fitted <- as.vector(X %*% beta)
  Q_total <- sum(w * (d$yi - fitted)^2)
  df_total <- nrow(d) - length(others)
  # Within-comparison heterogeneity
  Q_within <- 0; df_within <- 0
  for (pair in unique(paste(d$treat1, d$treat2))) {
    idx <- paste(d$treat1, d$treat2) == pair
    wp <- 1 / d$sei[idx]^2
    mu <- sum(wp * d$yi[idx]) / sum(wp)
    Q_within <- Q_within + sum(wp * (d$yi[idx] - mu)^2)
    df_within <- df_within + sum(idx) - 1
  }
  Q_between <- Q_total - Q_within
  df_between <- df_total - df_within
  effects <- c(0, beta); names(effects)[1] <- reference
  se <- c(0, sqrt(diag(vcov))); names(se) <- names(effects)
  pscore <- vapply(seq_along(trts), function(i) {
    mean(vapply(seq_along(trts)[-i], function(j)
      pnorm((effects[j] - effects[i]) / sqrt(se[i]^2 + se[j]^2)), 0))
  }, 0)
  names(pscore) <- trts
  list(reference = reference, treatments = trts, effects = effects, se = se,
       vcov = vcov, Q_total = Q_total, df_total = df_total,
       Q_within = Q_within, df_within = df_within,
       Q_between = Q_between, df_between = df_between,
       p_between = if (df_between > 0) pchisq(Q_between, df_between, lower.tail = FALSE) else NA_real_,
       pscore = pscore, rank = rank(-pscore))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_network_meta.csv"), stringsAsFactors = FALSE)
  r <- nma_wls(d)
  cat("Network meta-analysis, graph-theoretical WLS (synthetic_demo_only=TRUE)\n")
  cat("League table (log OR vs reference):\n")
  print(round(r$effects, 4))
  cat(sprintf("Q_total=%.4f (df=%d) Q_within=%.4f (df=%d) Q_between=%.4f (df=%d) p=%.4f\n",
              r$Q_total, r$df_total, r$Q_within, r$df_within,
              r$Q_between, r$df_between, r$p_between))
  cat("P-scores and ranks:\n")
  print(data.frame(treatment = names(r$pscore), p_score = round(r$pscore, 4),
                   rank = as.integer(r$rank), row.names = NULL))
  cat(sprintf("TREATMENTS=%d SUM_PSCORE=%.4f BEST=%s\n", length(r$treatments),
              sum(r$pscore), names(which.max(r$pscore))))
}

if (sys.nframe() == 0L) main()
