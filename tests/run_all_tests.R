#!/usr/bin/env Rscript
# tests/run_all_tests.R -- base-R-only verification for all 16 scripts.
# It runs every script as a separate process, re-sources the pure functions
# for numeric assertions, and scans the repository for compliance red lines.

root_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(root_arg)) {
  normalizePath(file.path(dirname(sub("^--file=", "", root_arg[1])), ".."))
} else {
  normalizePath(getwd())
}
if (!dir.exists(file.path(root, "scripts"))) root <- normalizePath(getwd())
setwd(root)

passed <- 0L; failed <- 0L
ok <- function(name, condition, detail = "") {
  if (isTRUE(condition)) {
    passed <<- passed + 1L
    cat(sprintf("PASS  %s\n", name))
  } else {
    failed <<- failed + 1L
    cat(sprintf("FAIL  %s %s\n", name, detail))
  }
}
near <- function(a, b, tol = 1e-4) is.finite(a) && abs(a - b) <= tol
load_env <- function(path) { e <- new.env(parent = globalenv()); sys.source(path, envir = e); e }

scripts <- sort(list.files("scripts", pattern = "\\.R$", full.names = TRUE))
ok("16 scripts present", length(scripts) == 16, length(scripts))

for (f in scripts) {
  out <- suppressWarnings(system2("Rscript", f, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status"); if (is.null(status)) status <- 0L
  ok(paste("runs:", basename(f)), status == 0L,
     paste(tail(out, 3), collapse = " | "))
}

## 01 -----------------------------------------------------------------------
e <- load_env("scripts/01_sample_size_power.R")
r <- e$compute_sample_size(data.frame(scenario = "two_means", sd = 10, delta = 5))
ok("01 two-means n/group = 63", r$n_per_group == 63, r$n_per_group)
r2 <- e$compute_sample_size(data.frame(scenario = "two_proportions", p1 = .45, p2 = .30))
ok("01 two-proportions positive", r2$n_per_group > 0 && r2$total_n == 2 * r2$n_per_group)

## 02 -----------------------------------------------------------------------
e <- load_env("scripts/02_table1_baseline.R")
d <- read.csv("data/synthetic_table1.csv", stringsAsFactors = FALSE)
d$group <- factor(d$group, levels = c("Control", "Treatment"))
tab <- e$build_table1(d)
ok("02 table has 8 rows", nrow(tab) == 8, nrow(tab))
ok("02 SMD max = 0.3658", near(max(abs(tab$smd)), 0.3658, 1e-3), max(abs(tab$smd)))
ok("02 p-values bounded", all(tab$p_value >= 0 & tab$p_value <= 1))

## 03 -----------------------------------------------------------------------
e <- load_env("scripts/03_regression_table2.R")
d <- read.csv("data/synthetic_regression.csv", stringsAsFactors = FALSE)
r <- e$run_regression(d)
ok("03 max VIF = 1.016", near(max(r$vif), 1.0160, 1e-3), max(r$vif))
rr <- r$poisson$rr[r$poisson$term == "treatment"]
ok("03 modified-Poisson RR = 1.247", near(rr, 1.2470, 1e-3), rr)
ok("03 logistic treatment OR > 1", r$logistic$or[r$logistic$term == "treatment"] > 1)

## 04 -----------------------------------------------------------------------
e <- load_env("scripts/04_survival_km_logrank_rmst.R")
d <- read.csv("data/synthetic_survival.csv", stringsAsFactors = FALSE)
r <- e$run_survival(d)
ok("04 log-rank p = 0.000350", near(r$logrank$p_value, 0.000350, 1e-6), r$logrank$p_value)
ok("04 RMST difference = -7.0273", near(r$rmst["difference"], -7.0273, 1e-3), r$rmst["difference"])
ok("04 median CI ordered", r$median1["ci_low"] <= r$median1["ci_high"])

## 05 -----------------------------------------------------------------------
e <- load_env("scripts/05_competing_risks_cif.R")
d <- read.csv("data/synthetic_competing_risks.csv", stringsAsFactors = FALSE)
tab <- e$run_competing(d)
ok("05 1-KM overstates CIF", all(tab$one_minus_km >= tab$cif_aalen_johansen))
ok("05 max CIF = 0.4752", near(max(tab$cif_aalen_johansen), 0.4752, 1e-3),
   max(tab$cif_aalen_johansen))

## 06 -----------------------------------------------------------------------
e <- load_env("scripts/06_diagnostic_roc_dca.R")
d <- read.csv("data/synthetic_diagnostic.csv", stringsAsFactors = FALSE)
r <- e$run_diagnostic(d)
ok("06 DeLong AUC = 0.8301", near(r$auc["auc"], 0.8301, 1e-3), r$auc["auc"])
ok("06 sensitivity/specificity bounded",
   r$accuracy$sensitivity >= 0 && r$accuracy$sensitivity <= 1 &&
   r$accuracy$specificity >= 0 && r$accuracy$specificity <= 1)
ok("06 DCA has five thresholds", nrow(r$dca) == 5)

## 07 -----------------------------------------------------------------------
e <- load_env("scripts/07_meta_analysis_dl.R")
d <- read.csv("data/synthetic_meta_analysis.csv", stringsAsFactors = FALSE)
r <- e$meta_dl(d$yi, d$sei)
ok("07 k = 12 and I2 = 0.8686", r$k == 12 && near(r$I2, 0.8686, 1e-3), r$I2)
ok("07 tau2 = 0.1615", near(r$tau2, 0.1615, 1e-3), r$tau2)
ok("07 random differs from fixed", !near(r$random["estimate"], r$fixed["estimate"], 1e-6))

## 08 -----------------------------------------------------------------------
e <- load_env("scripts/08_network_meta_analysis.R")
d <- read.csv("data/synthetic_network_meta.csv", stringsAsFactors = FALSE)
r <- e$nma_wls(d)
ok("08 P-scores sum to 1.5", near(sum(r$pscore), 1.5, 1e-8), sum(r$pscore))
ok("08 best treatment is C", names(which.max(r$pscore)) == "C")
ok("08 inconsistency Q non-negative", r$Q_between >= -1e-8)

## 09 -----------------------------------------------------------------------
e <- load_env("scripts/09_propensity_score_balance.R")
d <- read.csv("data/synthetic_propensity.csv", stringsAsFactors = FALSE)
r <- e$run_ps(d)
ok("09 IPTW improves balance", r$max_after < r$max_before,
   paste(round(c(r$max_before, r$max_after), 4), collapse = " -> "))
ok("09 max |SMD| after < 0.10", r$max_after < 0.10, r$max_after)
ok("09 weights positive", all(r$iptw > 0) && all(r$overlap > 0))

## 10 -----------------------------------------------------------------------
e <- load_env("scripts/10_agreement_reliability.R")
d <- read.csv("data/synthetic_agreement.csv", stringsAsFactors = FALSE)
r <- e$run_agreement(d)
ok("10 ICC(2,1) = 0.9399", near(r$icc, 0.9399, 1e-3), r$icc)
ok("10 Cohen kappa = 0.7049", near(r$kappa, 0.7049, 1e-3), r$kappa)
ok("10 Cronbach alpha = 0.8717", near(r$alpha, 0.8717, 1e-3), r$alpha)
ok("10 Bland-Altman limits ordered", r$ba["loa_low"] < r$ba["loa_high"])

## 11 -----------------------------------------------------------------------
e <- load_env("scripts/11_missing_data_rubins_rules.R")
d <- read.csv("data/synthetic_missing.csv", stringsAsFactors = FALSE)
p <- e$run_missing(d)
ok("11 pooled beta = 0.4228", near(p["estimate"], 0.4228, 1e-3), p["estimate"])
ok("11 FMI = 0.3664", near(p["fmi"], 0.3664, 1e-3), p["fmi"])
g <- e$tipping_grid(d)
ok("11 tipping grid has a crossing", any(g$crosses_zero), sum(g$crosses_zero))
ok("11 tipping point = 6.50", near(g$shift[g$crosses_zero][1], 6.5, 1e-8),
   g$shift[g$crosses_zero][1])

## 12 -----------------------------------------------------------------------
e <- load_env("scripts/12_multiple_testing_group_seq.R")
d <- read.csv("data/synthetic_multiple_testing.csv", stringsAsFactors = FALSE)
tab <- e$adjust_table(d$p_value)
ok("12 BH rejects 3", sum(tab$bh < 0.05) == 3, sum(tab$bh < 0.05))
ok("12 Holm <= Bonferroni and BY >= BH",
   all(tab$holm <= tab$bonferroni + 1e-12) && all(tab$by >= tab$bh - 1e-12))
b <- e$obf_boundaries(4, 0.05)
ok("12 OBF has 4 looks and declines", nrow(b) == 4 && b$z_boundary[1] > b$z_boundary[4],
   paste(round(b$z_boundary, 3), collapse = ","))

## 13 -----------------------------------------------------------------------
e <- load_env("scripts/13_grade_sof_nnt.R")
d <- read.csv("data/synthetic_grade.csv", stringsAsFactors = FALSE)
tab <- e$run_grade(d)
ok("13 first NNT = 21.07", near(tab$nnt[1], 21.07, 1e-2), tab$nnt[1])
ok("13 protective OR gives negative ARD", tab$ard[1] < 0)
ok("13 NNT interval ordered", tab$nnt_ci_low[1] <= tab$nnt_ci_high[1])

## 14 -----------------------------------------------------------------------
e <- load_env("scripts/14_rct_randomization_audit.R")
d <- read.csv("data/synthetic_rct.csv", stringsAsFactors = FALSE)
r <- e$randomize_trial(d)
ok("14 allocation N = 80", nrow(r$allocation) == 80)
ok("14 digest is 64 hex", grepl("^[0-9a-f]{64}$", r$digest), r$digest)
ok("14 digest verifies", e$verify_digest(r))
tb <- table(r$allocation$stratum, r$allocation$arm)
ok("14 every stratum balanced 20/20", all(tb == 20))

## 15 -----------------------------------------------------------------------
e <- load_env("scripts/15_pubmed_api_oa_client.R")
r <- e$run_client(fixture = TRUE)
ok("15 fixture mesh = 2", r$mesh$count == 2 && length(r$mesh$items) == 2)
ok("15 fixture journals = 2", r$journals$count == 2 && length(r$journals$items) == 2)
ok("15 fixture papers = 2", r$papers$count == 2 && length(r$papers$items) == 2)
parsed <- e$json_parse('{"a":"x\\ny","b":[1,2],"c":true,"d":null}')
ok("15 JSON parser handles escapes", identical(parsed$a, "x\ny") && length(parsed$b) == 2 &&
     isTRUE(parsed$c) && is.null(parsed$d))

## 16 -----------------------------------------------------------------------
e <- load_env("scripts/16_prisma_flow_conservation.R")
d <- read.csv("data/synthetic_prisma.csv", stringsAsFactors = FALSE)
chk <- e$prisma_check(d)
ok("16 four conservation checks pass", nrow(chk) == 4 && all(chk$pass))
ok("16 included = 140", d$n[d$stage == "studies_included"] == 140)

## Compliance and repository hygiene ---------------------------------------
files <- list.files(".", recursive = TRUE, full.names = TRUE, all.files = TRUE)
files <- files[!grepl("(^|/)\\.git(/|$)", files)]
text_files <- files[grepl("\\.(R|md|cff|yml|yaml|json|csv|txt|qmd|Rproj)$", files, ignore.case = TRUE) |
                      basename(files) %in% c("LICENSE", ".gitignore")]
read_text <- function(f) paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
corpus <- vapply(text_files, read_text, "")

banned <- c(
  paste0("pay", "wall"), paste0("im", "pact factor"), paste0("影", "响因子"), paste0("分", "区"),
  paste0("Clar", "ivate"), paste0("\\bJ", "CR\\b"), paste0("Zot", "ero"),
  paste0("endorse", "ment"), paste0("\\bP", "HI\\b"), paste0("HI", "PAA"),
  paste0("\\bpat", "ient"), paste0("\\bdiagnos", "(is|e)\\b"),
  paste0("medical ", "advice"), paste0("hospital", " endor", "sement"),
  paste0("算", "薪"), paste0("工", "资")
)
hits <- character(0)
for (p in banned) {
  idx <- grepl(p, corpus, ignore.case = TRUE)
  if (any(idx)) hits <- c(hits, paste0(p, " -> ", names(corpus)[idx]))
}
ok("compliance scan has 0 hits", length(hits) == 0, paste(hits, collapse = "; "))

secrets <- "-----BEGIN [A-Z ]*PRIVATE KEY-----|sk-[A-Za-z0-9]{20,}|ghp_[A-Za-z0-9]{20,}|AKIA[0-9A-Z]{16}"
ok("no credential-like strings", !any(grepl(secrets, corpus)))
ok("no absolute local paths", !any(grepl("/Users/[A-Za-z0-9._-]+/", corpus)))
ok("no push or publish instructions", !any(grepl("git\\s+push|npm\\s+publish", corpus)))

ok("all 16 data files exist",
   length(list.files("data", pattern = "^synthetic_.*")) >= 16,
   length(list.files("data", pattern = "^synthetic_.*")))

cat(sprintf("\nTESTS_PASSED=%d TESTS_FAILED=%d\n", passed, failed))
if (failed > 0L) quit(status = 1L)
