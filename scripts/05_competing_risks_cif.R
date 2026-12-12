#!/usr/bin/env Rscript
# 05_competing_risks_cif.R -- Aalen-Johansen cumulative incidence function
# (CIF) for competing risks, contrasted with the 1 - Kaplan-Meier estimate
# that treats the competing event as censoring. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

cif_aalen_johansen <- function(time, status, cause = 1) {
  ut <- sort(unique(time[status != 0]))
  S <- 1; cif <- 0
  out <- data.frame(time = ut, survival_overall = NA_real_, cif = NA_real_)
  for (i in seq_along(ut)) {
    n_risk <- sum(time >= ut[i])
    d_all <- sum(time == ut[i] & status != 0)
    d1 <- sum(time == ut[i] & status == cause)
    cif <- cif + S * d1 / n_risk
    S <- S * (1 - d_all / n_risk)
    out$cif[i] <- cif; out$survival_overall[i] <- S
  }
  out
}

cif_one_minus_km <- function(time, status, cause = 1) {
  event <- as.integer(status == cause)
  ut <- sort(unique(time[event == 1]))
  S <- 1
  out <- data.frame(time = ut, cif = NA_real_)
  for (i in seq_along(ut)) {
    n_risk <- sum(time >= ut[i]); d <- sum(time == ut[i] & event == 1)
    S <- S * (1 - d / n_risk); out$cif[i] <- 1 - S
  }
  out
}

run_competing <- function(d, times = c(12, 24, 48)) {
  aj <- cif_aalen_johansen(d$time, d$status, 1)
  km <- cif_one_minus_km(d$time, d$status, 1)
  at <- function(tab, tt) {
    idx <- which(tab$time <= tt)
    if (!length(idx)) 0 else tab$cif[max(idx)]
  }
  data.frame(time = times,
             cif_aalen_johansen = vapply(times, function(t) at(aj, t), 0),
             one_minus_km = vapply(times, function(t) at(km, t), 0))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_competing_risks.csv"), stringsAsFactors = FALSE)
  tab <- run_competing(d)
  cat("Competing-risks CIF vs 1-KM (synthetic_demo_only=TRUE)\n")
  print(tab, row.names = FALSE)
  cat(sprintf("MAX_CIF=%.4f MAX_1KM=%.4f OVERSTATEMENT=%.4f\n",
              max(tab$cif_aalen_johansen), max(tab$one_minus_km),
              max(tab$one_minus_km - tab$cif_aalen_johansen)))
  cat(sprintf("N=%d CAUSE1=%d COMPETING=%d\n", nrow(d),
              sum(d$status == 1), sum(d$status == 2)))
}

if (sys.nframe() == 0L) main()
