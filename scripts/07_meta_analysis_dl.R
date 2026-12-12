#!/usr/bin/env Rscript
# 07_meta_analysis_dl.R -- fixed-effect and DerSimonian-Laird random-effects
# meta-analysis with Q, I-squared, tau-squared and the Egger bias test.
# Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

meta_dl <- function(yi, sei) {
  k <- length(yi); w <- 1 / sei^2
  mu_fe <- sum(w * yi) / sum(w); se_fe <- sqrt(1 / sum(w))
  Q <- sum(w * (yi - mu_fe)^2); df <- k - 1
  I2 <- if (Q > 0) max(0, (Q - df) / Q) else 0
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - df) / C)
  ws <- 1 / (sei^2 + tau2)
  mu_re <- sum(ws * yi) / sum(ws); se_re <- sqrt(1 / sum(ws))
  egger <- lm(I(yi / sei) ~ I(1 / sei))
  egger_p <- summary(egger)$coefficients[1, 4]
  list(k = k, fixed = c(estimate = mu_fe, se = se_fe,
                        ci_low = mu_fe - 1.96 * se_fe, ci_high = mu_fe + 1.96 * se_fe),
       random = c(estimate = mu_re, se = se_re,
                  ci_low = mu_re - 1.96 * se_re, ci_high = mu_re + 1.96 * se_re),
       Q = Q, df = df, p_Q = pchisq(Q, df, lower.tail = FALSE),
       I2 = I2, tau2 = tau2, egger_intercept = coef(egger)[1], egger_p = egger_p)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_meta_analysis.csv"), stringsAsFactors = FALSE)
  r <- meta_dl(d$yi, d$sei)
  cat("Fixed-effect and DerSimonian-Laird meta-analysis (synthetic_demo_only=TRUE)\n")
  cat(sprintf("k=%d fixed OR=%.4f (%.4f-%.4f)\n", r$k, exp(r$fixed["estimate"]),
              exp(r$fixed["ci_low"]), exp(r$fixed["ci_high"])))
  cat(sprintf("random OR=%.4f (%.4f-%.4f)\n", exp(r$random["estimate"]),
              exp(r$random["ci_low"]), exp(r$random["ci_high"])))
  cat(sprintf("Q=%.4f df=%d p=%.4f I2=%.4f tau2=%.4f Egger p=%.4f\n",
              r$Q, r$df, r$p_Q, r$I2, r$tau2, r$egger_p))
  cat(sprintf("K=%d I2=%.4f TAU2=%.4f\n", r$k, r$I2, r$tau2))
}

if (sys.nframe() == 0L) main()
