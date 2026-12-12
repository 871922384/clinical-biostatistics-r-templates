#!/usr/bin/env Rscript
# 01_sample_size_power.R -- analytic sample-size and power for six common
# clinical designs. Base R only; no package is required.
#
# synthetic_demo_only: every input is a teaching scenario, not a real trial.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

compute_sample_size <- function(row, alpha = 0.05, power = 0.80, dropout = 0.10) {
  za <- qnorm(1 - alpha / 2)
  zb <- qnorm(power)
  type <- row[["scenario"]]
  if (type == "two_means") {
    n <- 2 * ((za + zb) * as.numeric(row[["sd"]]) / as.numeric(row[["delta"]]))^2
    formula <- "n/group = 2 * ((z(1-alpha/2) + z(power)) * SD / delta)^2"
  } else if (type == "two_proportions") {
    p1 <- as.numeric(row[["p1"]]); p2 <- as.numeric(row[["p2"]])
    pbar <- (p1 + p2) / 2
    n <- (za * sqrt(2 * pbar * (1 - pbar)) + zb * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p1 - p2)^2
    formula <- "n/group = (z(1-alpha/2)*sqrt(2*pbar*(1-pbar)) + z(power)*sqrt(p1*q1+p2*q2))^2 / (p1-p2)^2"
  } else if (type == "paired_means") {
    n <- ((za + zb) * as.numeric(row[["sd"]]) / as.numeric(row[["delta"]]))^2
    formula <- "n = ((z(1-alpha/2) + z(power)) * SD_diff / delta)^2"
  } else if (type == "logrank") {
    hr <- as.numeric(row[["hazard_ratio"]]); er <- as.numeric(row[["event_rate"]])
    events <- (za + zb)^2 / (log(hr)^2 * 0.25)
    n <- events / er
    formula <- "events = (z(1-alpha/2)+z(power))^2 / (log(HR)^2 * 0.25); n = events / event_rate"
  } else if (type == "non_inferiority") {
    p1 <- as.numeric(row[["p1"]]); p2 <- as.numeric(row[["p2"]])
    d <- abs(as.numeric(row[["delta"]]) - as.numeric(row[["margin"]]))
    n <- (qnorm(1 - alpha) + zb)^2 * (p1 * (1 - p1) + p2 * (1 - p2)) / d^2
    formula <- "n/group = (z(1-alpha)+z(power))^2 * (p1*q1+p2*q2) / (delta-margin)^2"
  } else if (type == "roc_auc") {
    auc <- as.numeric(row[["auc"]])
    n <- ((za + zb) / (2 * (auc - 0.5)))^2
    formula <- "n/group = ((z(1-alpha/2)+z(power)) / (2*(AUC-0.5)))^2 (Hanley-McNeil approximation)"
  } else {
    stop("unknown scenario: ", type)
  }
  n <- ceiling(n)
  total <- 2L * n
  list(scenario = type, n_per_group = n, total_n = total,
       total_with_dropout = ceiling(total / (1 - dropout)),
       formula = formula, alpha = alpha, power = power, dropout = dropout)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_sample_size.csv"),
                stringsAsFactors = FALSE)
  out <- lapply(seq_len(nrow(d)), function(i)
    compute_sample_size(d[i, ], d$alpha[i], d$power[i], d$dropout[i]))
  cat("Sample size and power (synthetic_demo_only=TRUE)\n")
  for (r in out) {
    cat(sprintf("%-18s n/group=%4d total=%5d with_dropout=%5d\n",
                r$scenario, r$n_per_group, r$total_n, r$total_with_dropout))
    cat(sprintf("  formula: %s\n", r$formula))
  }
  cat(sprintf("SCENARIOS=%d\n", length(out)))
}

if (sys.nframe() == 0L) main()
