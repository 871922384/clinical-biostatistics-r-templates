#!/usr/bin/env Rscript
# 11_missing_data_rubins_rules.R -- multiple imputation by posterior draws,
# Rubin's combining rules with Barnard-Rubin degrees of freedom, fraction of
# missing information and a tipping-point sensitivity grid. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

rubin_pool <- function(est, se, n, k = 2) {
  m <- length(est); qbar <- mean(est); ubar <- mean(se^2)
  B <- var(est); T <- ubar + (1 + 1 / m) * B
  lambda <- (1 + 1 / m) * B / T
  df_old <- (m - 1) / lambda^2
  df_com <- (n - k) * (1 - lambda)
  df <- if (is.finite(df_com) && df_com > 0) df_old * df_com / (df_old + df_com) else df_old
  fmi <- (lambda + 2 / (df + 3)) / (lambda + 1)
  c(estimate = qbar, se = sqrt(T), df = df, ci_low = qbar - qt(0.975, df) * sqrt(T),
    ci_high = qbar + qt(0.975, df) * sqrt(T), fmi = fmi, lambda = lambda)
}

run_missing <- function(d, m = 5, shift = 0) {
  est <- se <- numeric(m)
  for (i in seq_len(m)) {
    d2 <- d
    obs <- !is.na(d2$y)
    set.seed(1000 + i)
    fit <- lm(y ~ x, data = d[obs, ])
    X <- model.matrix(~ x, data = d)
    b <- coef(fit); V <- vcov(fit); df_res <- fit$df.residual
    s2 <- sum(residuals(fit)^2) / df_res
    s2_star <- s2 * df_res / rchisq(1, df_res)
    b_star <- b + sqrt(s2_star) * (chol(V / s2) %*% rnorm(length(b)))
    d2$y[!obs] <- as.vector(X[!obs, , drop = FALSE] %*% b_star) +
      rnorm(sum(!obs), 0, sqrt(s2_star)) + shift
    fit2 <- lm(y ~ x, data = d2)
    est[i] <- coef(fit2)["x"]; se[i] <- sqrt(vcov(fit2)["x", "x"])
  }
  rubin_pool(est, se, nrow(d))
}

tipping_grid <- function(d) {
  grid <- seq(0, 8, by = 0.25)
  pooled <- lapply(grid, function(s) run_missing(d, shift = s))
  crossing <- which(vapply(pooled, function(p) p["ci_low"] <= 0 && p["ci_high"] >= 0, TRUE))
  data.frame(shift = grid,
             estimate = vapply(pooled, function(p) p["estimate"], 0),
             ci_low = vapply(pooled, function(p) p["ci_low"], 0),
             ci_high = vapply(pooled, function(p) p["ci_high"], 0),
             crosses_zero = seq_along(grid) %in% crossing)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_missing.csv"), stringsAsFactors = FALSE)
  pooled <- run_missing(d)
  grid <- tipping_grid(d)
  tp <- grid$shift[grid$crosses_zero][1]
  cat("Multiple imputation and Rubin's Rules (synthetic_demo_only=TRUE)\n")
  cat(sprintf("Pooled beta_x=%.4f SE=%.4f df=%.2f 95%% CI %.4f-%.4f FMI=%.4f\n",
              pooled["estimate"], pooled["se"], pooled["df"], pooled["ci_low"],
              pooled["ci_high"], pooled["fmi"]))
  cat(sprintf("Missing records=%d of %d\n", sum(is.na(d$y)), nrow(d)))
  cat(sprintf("Tipping point (first shift whose CI includes 0)=%s\n",
              ifelse(is.na(tp), "none on grid", sprintf("%.2f", tp))))
  cat(sprintf("MISSING=%d FMI=%.4f TIPPING=%s\n", sum(is.na(d$y)), pooled["fmi"],
              ifelse(is.na(tp), "NA", sprintf("%.2f", tp))))
}

if (sys.nframe() == 0L) main()
