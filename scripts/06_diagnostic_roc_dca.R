#!/usr/bin/env Rscript
# 06_diagnostic_roc_dca.R -- 2x2 accuracy with Wilson intervals, DeLong ROC
# AUC with a confidence interval, and decision-curve analysis. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

wilson_ci <- function(x, n, z = 1.96) {
  if (n == 0) return(c(low = NA_real_, high = NA_real_))
  p <- x / n; den <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(low = max(0, centre - half), high = min(1, centre + half))
}

delong_auc <- function(score, disease) {
  pos <- score[disease == 1]; neg <- score[disease == 0]
  n1 <- length(pos); n0 <- length(neg)
  auc <- mean(outer(pos, neg, function(a, b) (a > b) + 0.5 * (a == b)))
  v10 <- vapply(pos, function(a) mean((a > neg) + 0.5 * (a == neg)), 0)
  v01 <- vapply(neg, function(b) mean((pos > b) + 0.5 * (pos == b)), 0)
  se <- sqrt(var(v10) / n1 + var(v01) / n0)
  c(auc = auc, se = se, ci_low = max(0, auc - 1.96 * se),
    ci_high = min(1, auc + 1.96 * se))
}

accuracy_at <- function(score, disease, cut) {
  test <- as.integer(score >= cut)
  tp <- sum(test == 1 & disease == 1); fp <- sum(test == 1 & disease == 0)
  fn <- sum(test == 0 & disease == 1); tn <- sum(test == 0 & disease == 0)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp)
  list(tp = tp, fp = fp, fn = fn, tn = tn,
       sensitivity = sens, specificity = spec,
       sens_ci = wilson_ci(tp, tp + fn), spec_ci = wilson_ci(tn, tn + fp),
       youden = sens + spec - 1)
}

best_cut <- function(score, disease) {
  cuts <- sort(unique(score))
  vals <- vapply(cuts, function(c) accuracy_at(score, disease, c)$youden, 0)
  cuts[which.max(vals)]
}

decision_curve <- function(prob, disease, thresholds) {
  n <- length(disease)
  data.frame(threshold = thresholds,
             net_benefit = vapply(thresholds, function(pt) {
               pred <- prob >= pt
               sum(pred & disease == 1) / n - sum(pred & disease == 0) / n * pt / (1 - pt)
             }, 0),
             treat_all = vapply(thresholds, function(pt) {
               mean(disease == 1) - mean(disease == 0) * pt / (1 - pt)
             }, 0))
}

run_diagnostic <- function(d) {
  cut <- best_cut(d$score, d$disease)
  acc <- accuracy_at(d$score, d$disease, cut)
  auc <- delong_auc(d$score, d$disease)
  cal <- glm(disease ~ score, data = d, family = binomial())
  prob <- fitted(cal)
  dca <- decision_curve(prob, d$disease, c(0.10, 0.20, 0.30, 0.40, 0.50))
  list(cut = cut, accuracy = acc, auc = auc, dca = dca)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_diagnostic.csv"), stringsAsFactors = FALSE)
  r <- run_diagnostic(d)
  cat("Diagnostic accuracy, DeLong AUC and DCA (synthetic_demo_only=TRUE)\n")
  cat(sprintf("Youden cut=%.2f sensitivity=%.4f (%.4f-%.4f) specificity=%.4f (%.4f-%.4f)\n",
              r$cut, r$accuracy$sensitivity, r$accuracy$sens_ci[1], r$accuracy$sens_ci[2],
              r$accuracy$specificity, r$accuracy$spec_ci[1], r$accuracy$spec_ci[2]))
  cat(sprintf("DeLong AUC=%.4f (95%% CI %.4f-%.4f)\n",
              r$auc["auc"], r$auc["ci_low"], r$auc["ci_high"]))
  cat("Decision curve:\n"); print(round(r$dca, 4), row.names = FALSE)
  cat(sprintf("N=%d DISEASE=%d AUC=%.4f\n", nrow(d), sum(d$disease), r$auc["auc"]))
}

if (sys.nframe() == 0L) main()
