#!/usr/bin/env Rscript
# 09_propensity_score_balance.R -- propensity-score estimation, IPTW and
# overlap weights, and covariate balance via standardized mean differences.
# Base R only (Newton-Raphson logistic regression).

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

logit_fit <- function(X, y, maxit = 100, tol = 1e-10) {
  beta <- rep(0, ncol(X))
  for (it in seq_len(maxit)) {
    eta <- as.vector(X %*% beta); p <- plogis(eta)
    W <- pmax(p * (1 - p), 1e-10)
    H <- t(X) %*% (X * W); g <- t(X) %*% (y - p)
    step <- solve(H, g); beta <- beta + step
    if (max(abs(step)) < tol) break
  }
  p <- plogis(as.vector(X %*% beta))
  list(beta = beta, p = p, vcov = solve(t(X) %*% (X * pmax(p * (1 - p), 1e-10))))
}

weighted_smd <- function(x, treat, w) {
  m1 <- sum(w[treat == 1] * x[treat == 1]) / sum(w[treat == 1])
  m0 <- sum(w[treat == 0] * x[treat == 0]) / sum(w[treat == 0])
  v1 <- sum(w[treat == 1] * (x[treat == 1] - m1)^2) / sum(w[treat == 1])
  v0 <- sum(w[treat == 0] * (x[treat == 0] - m0)^2) / sum(w[treat == 0])
  (m1 - m0) / sqrt((v1 + v0) / 2)
}

run_ps <- function(d) {
  X <- cbind(1, age = d$age, sex = d$sex, bmi = d$bmi, severity = d$severity)
  fit <- logit_fit(X, d$treatment)
  ps <- fit$p
  iptw <- d$treatment / ps + (1 - d$treatment) / (1 - ps)
  overlap <- d$treatment * (1 - ps) + (1 - d$treatment) * ps
  vars <- c("age", "sex", "bmi", "severity")
  before <- vapply(vars, function(v) weighted_smd(d[[v]], d$treatment, rep(1, nrow(d))), 0)
  after <- vapply(vars, function(v) weighted_smd(d[[v]], d$treatment, iptw), 0)
  rd <- weighted.mean(d$outcome[d$treatment == 1], iptw[d$treatment == 1]) -
        weighted.mean(d$outcome[d$treatment == 0], iptw[d$treatment == 0])
  list(ps = ps, iptw = iptw, overlap = overlap, before = before, after = after,
       max_before = max(abs(before)), max_after = max(abs(after)),
       risk_difference = rd,
       ess_treated = sum(iptw[d$treatment == 1])^2 / sum(iptw[d$treatment == 1]^2),
       ess_control = sum(iptw[d$treatment == 0])^2 / sum(iptw[d$treatment == 0]^2))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_propensity.csv"), stringsAsFactors = FALSE)
  r <- run_ps(d)
  cat("Propensity score, IPTW/overlap weights and balance (synthetic_demo_only=TRUE)\n")
  print(data.frame(covariate = names(r$before), smd_before = round(r$before, 4),
                   smd_after_iptw = round(r$after, 4), row.names = NULL))
  cat(sprintf("Max |SMD| before=%.4f after=%.4f\n", r$max_before, r$max_after))
  cat(sprintf("IPTW risk difference=%.4f; ESS treated=%.1f control=%.1f\n",
              r$risk_difference, r$ess_treated, r$ess_control))
  cat(sprintf("N=%d MAX_SMD_BEFORE=%.4f MAX_SMD_AFTER=%.4f\n", nrow(d),
              r$max_before, r$max_after))
}

if (sys.nframe() == 0L) main()
