#!/usr/bin/env Rscript
# 13_grade_sof_nnt.R -- convert pooled OR / RR / HR into absolute risk
# differences per 1,000 and Altman NNT confidence intervals for a GRADE
# summary-of-findings table. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

risk_from_measure <- function(measure, effect, acr) {
  if (measure == "OR") {
    effect * acr / (1 - acr + effect * acr)
  } else if (measure == "RR") {
    pmin(1, effect * acr)
  } else if (measure == "HR") {
    1 - (1 - acr)^effect
  } else stop("measure must be OR, RR or HR")
}

grade_row <- function(measure, effect, ci_low, ci_high, acr) {
  r <- risk_from_measure(measure, effect, acr)
  rl <- risk_from_measure(measure, ci_low, acr)
  rh <- risk_from_measure(measure, ci_high, acr)
  ard <- r - acr
  ard_lo <- rl - acr; ard_hi <- rh - acr
  nnt <- if (ard == 0) Inf else 1 / abs(ard)
  bounds <- 1 / c(ard_lo, ard_hi)
  bounds <- bounds[is.finite(bounds)]
  nnt_lo <- if (length(bounds)) min(abs(bounds)) else Inf
  nnt_hi <- if (length(bounds)) max(abs(bounds)) else Inf
  if (ard_lo <= 0 && ard_hi >= 0) nnt_hi <- Inf
  c(risk_control = acr, risk_intervention = r, ard = ard,
    ard_per_1000 = 1000 * ard, ard_ci_low = ard_lo, ard_ci_high = ard_hi,
    nnt = nnt, nnt_ci_low = nnt_lo, nnt_ci_high = nnt_hi)
}

run_grade <- function(d) {
  out <- lapply(seq_len(nrow(d)), function(i)
    grade_row(d$measure[i], d$effect[i], d$ci_low[i], d$ci_high[i], d$assumed_control_risk[i]))
  cbind(d[, c("outcome", "measure", "effect", "ci_low", "ci_high", "assumed_control_risk")],
        do.call(rbind, out))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_grade.csv"), stringsAsFactors = FALSE)
  tab <- run_grade(d)
  cat("GRADE absolute effects and NNT (synthetic_demo_only=TRUE)\n")
  print(transform(tab, risk_intervention = round(risk_intervention, 4),
                  ard_per_1000 = round(ard_per_1000, 1), nnt = round(nnt, 2),
                  nnt_ci_low = round(nnt_ci_low, 2), nnt_ci_high = round(nnt_ci_high, 2)),
        row.names = FALSE)
  cat(sprintf("ROWS=%d FIRST_NNT=%.2f\n", nrow(tab), tab$nnt[1]))
}

if (sys.nframe() == 0L) main()
