#!/usr/bin/env Rscript
# 04_survival_km_logrank_rmst.R -- Kaplan-Meier curves, median survival with
# Brookmeyer-Crowley confidence limits, the log-rank test and restricted mean
# survival time (RMST). Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

km_fit <- function(time, event) {
  ord <- order(time); time <- time[ord]; event <- event[ord]
  ut <- sort(unique(time[event == 1]))
  n <- length(time); S <- 1; green <- 0
  out <- data.frame(time = ut, n_risk = NA_integer_, events = NA_integer_,
                    survival = NA_real_, se = NA_real_)
  for (i in seq_along(ut)) {
    n_risk <- sum(time >= ut[i]); d <- sum(time == ut[i] & event == 1)
    S <- S * (1 - d / n_risk)
    if (n_risk > d) green <- green + d / (n_risk * (n_risk - d))
    out$n_risk[i] <- n_risk; out$events[i] <- d
    out$survival[i] <- S; out$se[i] <- S * sqrt(green)
  }
  attr(out, "n") <- n
  out
}

km_median_ci <- function(km, conf = 0.95) {
  z <- qnorm(1 - (1 - conf) / 2)
  S <- km$survival; se <- km$se; t <- km$time
  ok <- S > 0 & S < 1 & is.finite(se) & se > 0
  lower <- upper <- rep(NA_real_, length(S))
  lower[ok] <- exp(-exp(log(-log(S[ok])) + z * se[ok] / (S[ok] * abs(log(S[ok])))))
  upper[ok] <- exp(-exp(log(-log(S[ok])) - z * se[ok] / (S[ok] * abs(log(S[ok])))))
  med <- if (any(S <= 0.5)) t[which(S <= 0.5)[1]] else NA_real_
  lo <- if (any(upper <= 0.5, na.rm = TRUE)) t[which(upper <= 0.5)[1]] else Inf
  hi <- if (any(lower <= 0.5, na.rm = TRUE)) t[which(lower <= 0.5)[1]] else Inf
  c(median = med, ci_low = min(lo, hi), ci_high = max(lo, hi))
}

logrank_test <- function(time, event, group) {
  g <- sort(unique(group)); if (length(g) != 2) stop("log-rank expects two groups")
  times <- sort(unique(time[event == 1]))
  O <- E <- V <- 0
  for (tt in times) {
    at <- time >= tt
    n <- sum(at); n1 <- sum(at & group == g[1])
    d <- sum(time == tt & event == 1); d1 <- sum(time == tt & event == 1 & group == g[1])
    if (n > 1) {
      O <- O + d1; E <- E + d * n1 / n
      V <- V + d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
    }
  }
  chi <- (O - E)^2 / V
  list(observed = O, expected = E, variance = V, chisq = chi,
       df = 1, p_value = pchisq(chi, 1, lower.tail = FALSE))
}

rmst <- function(time, event, tau) {
  km <- km_fit(time, event)
  tt <- c(0, km$time[km$time < tau], tau)
  ss <- c(1, km$survival[km$time < tau])
  sum(ss * diff(tt))
}

run_survival <- function(d, tau = 48) {
  km0 <- km_fit(d$time[d$arm == 0], d$event[d$arm == 0])
  km1 <- km_fit(d$time[d$arm == 1], d$event[d$arm == 1])
  lr <- logrank_test(d$time, d$event, d$arm)
  r0 <- rmst(d$time[d$arm == 0], d$event[d$arm == 0], tau)
  r1 <- rmst(d$time[d$arm == 1], d$event[d$arm == 1], tau)
  list(km0 = km0, km1 = km1, median0 = km_median_ci(km0), median1 = km_median_ci(km1),
       logrank = lr, rmst = c(control = r0, treatment = r1, difference = r1 - r0), tau = tau)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_survival.csv"), stringsAsFactors = FALSE)
  r <- run_survival(d)
  cat("Kaplan-Meier, log-rank and RMST (synthetic_demo_only=TRUE)\n")
  fmt <- function(x) if (is.infinite(x)) "not reached" else sprintf("%.2f", x)
  cat(sprintf("Control median %.2f (BC 95%% CI %s-%s)\n",
              r$median0["median"], fmt(r$median0["ci_low"]), fmt(r$median0["ci_high"])))
  cat(sprintf("Treatment median %.2f (BC 95%% CI %s-%s)\n",
              r$median1["median"], fmt(r$median1["ci_low"]), fmt(r$median1["ci_high"])))
  cat(sprintf("Log-rank chisq=%.4f p=%.6f\n", r$logrank$chisq, r$logrank$p_value))
  cat(sprintf("RMST to tau=%d: control=%.4f treatment=%.4f difference=%.4f\n",
              r$tau, r$rmst["control"], r$rmst["treatment"], r$rmst["difference"]))
  cat(sprintf("N=%d EVENTS=%d\n", nrow(d), sum(d$event)))
}

if (sys.nframe() == 0L) main()
