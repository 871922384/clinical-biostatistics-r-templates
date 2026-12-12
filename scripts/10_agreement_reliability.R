#!/usr/bin/env Rscript
# 10_agreement_reliability.R -- Shrout-Fleiss ICC(2,1), Cohen and weighted
# kappa, Bland-Altman limits of agreement, Lin concordance correlation and
# Cronbach alpha. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

icc_2_1 <- function(m) {
  n <- nrow(m); k <- ncol(m); grand <- mean(m)
  ssr <- k * sum((rowMeans(m) - grand)^2)
  ssc <- n * sum((colMeans(m) - grand)^2)
  sst <- sum((m - grand)^2); sse <- sst - ssr - ssc
  msr <- ssr / (n - 1); msc <- ssc / (k - 1); mse <- sse / ((n - 1) * (k - 1))
  (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)
}

kappa_cohen <- function(a, b) {
  tab <- table(factor(a), factor(b)); n <- sum(tab)
  po <- sum(diag(tab)) / n; pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  (po - pe) / (1 - pe)
}

kappa_weighted <- function(a, b, weight = c("linear", "quadratic")) {
  weight <- match.arg(weight)
  lev <- sort(unique(c(a, b))); tab <- table(factor(a, lev), factor(b, lev)); n <- sum(tab)
  idx <- as.matrix(expand.grid(i = seq_along(lev), j = seq_along(lev)))
  d <- abs(idx[, 1] - idx[, 2]) / (length(lev) - 1)
  w <- matrix(if (weight == "linear") 1 - d else 1 - d^2, length(lev), length(lev))
  po <- sum(w * tab) / n
  pe <- sum(w * outer(rowSums(tab), colSums(tab))) / n^2
  (po - pe) / (1 - pe)
}

bland_altman <- function(x, y) {
  d <- x - y; md <- mean(d); s <- sd(d)
  c(mean_diff = md, sd_diff = s, loa_low = md - 1.96 * s, loa_high = md + 1.96 * s)
}

lin_ccc <- function(x, y) {
  2 * cov(x, y) / (var(x) + var(y) + (mean(x) - mean(y))^2)
}

cronbach_alpha <- function(items) {
  k <- ncol(items)
  k / (k - 1) * (1 - sum(apply(items, 2, var)) / var(rowSums(items)))
}

run_agreement <- function(d) {
  m <- cbind(d$rater1, d$rater2)
  list(icc = icc_2_1(m), kappa = kappa_cohen(d$ordinal1, d$ordinal2),
       kappa_linear = kappa_weighted(d$ordinal1, d$ordinal2, "linear"),
       kappa_quadratic = kappa_weighted(d$ordinal1, d$ordinal2, "quadratic"),
       ba = bland_altman(d$rater1, d$rater2), ccc = lin_ccc(d$rater1, d$rater2),
       alpha = cronbach_alpha(as.matrix(d[, c("item1", "item2", "item3")])))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_agreement.csv"), stringsAsFactors = FALSE)
  r <- run_agreement(d)
  cat("Agreement and reliability (synthetic_demo_only=TRUE)\n")
  cat(sprintf("ICC(2,1)=%.4f\n", r$icc))
  cat(sprintf("Cohen kappa=%.4f; linear weighted=%.4f; quadratic weighted=%.4f\n",
              r$kappa, r$kappa_linear, r$kappa_quadratic))
  cat(sprintf("Bland-Altman mean diff=%.4f LoA %.4f to %.4f\n",
              r$ba["mean_diff"], r$ba["loa_low"], r$ba["loa_high"]))
  cat(sprintf("Lin CCC=%.4f Cronbach alpha=%.4f\n", r$ccc, r$alpha))
  cat(sprintf("N=%d ICC=%.4f KAPPA=%.4f CCC=%.4f ALPHA=%.4f\n", nrow(d),
              r$icc, r$kappa, r$ccc, r$alpha))
}

if (sys.nframe() == 0L) main()
