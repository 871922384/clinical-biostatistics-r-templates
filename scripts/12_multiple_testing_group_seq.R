#!/usr/bin/env Rscript
# 12_multiple_testing_group_seq.R -- Bonferroni, Holm, Benjamini-Hochberg and
# Benjamini-Yekutieli adjustment plus Lan-DeMets O'Brien-Fleming group-
# sequential boundaries. Base R; mvtnorm is used when installed, with a
# deterministic base-R fallback.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

obf_boundaries <- function(K = 4, alpha = 0.05, t = seq_len(K) / K) {
  spend <- 2 - 2 * pnorm(qnorm(1 - alpha / 2) / sqrt(t))
  b <- numeric(K)
  if (requireNamespace("mvtnorm", quietly = TRUE)) {
    corr <- outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
    for (k in seq_len(K)) {
      if (k == 1) {
        b[1] <- qnorm(1 - spend[1] / 2)
      } else {
        f <- function(x) as.numeric(mvtnorm::pmvnorm(
          lower = rep(-Inf, k), upper = c(b[seq_len(k - 1)], x),
          mean = rep(0, k), corr = corr[seq_len(k), seq_len(k)])) - (1 - spend[k])
        b[k] <- uniroot(f, c(0.5, 8))$root
      }
    }
  } else {
    b <- qnorm(1 - spend / 2)
  }
  data.frame(look = seq_len(K), information_fraction = t,
             cumulative_alpha_spent = spend,
             z_boundary = b, nominal_two_sided_p = 2 * pnorm(-b))
}

adjust_table <- function(p) {
  data.frame(p_value = p,
             bonferroni = p.adjust(p, "bonferroni"),
             holm = p.adjust(p, "holm"),
             bh = p.adjust(p, "BH"),
             by = p.adjust(p, "BY"))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_multiple_testing.csv"), stringsAsFactors = FALSE)
  tab <- adjust_table(d$p_value)
  b <- obf_boundaries(4, 0.05)
  cat("Multiple-testing adjustment (synthetic_demo_only=TRUE)\n")
  cat(sprintf("Tests=%d rejected at 0.05: Bonferroni=%d Holm=%d BH=%d BY=%d\n",
              nrow(tab), sum(tab$bonferroni < 0.05), sum(tab$holm < 0.05),
              sum(tab$bh < 0.05), sum(tab$by < 0.05)))
  cat("O'Brien-Fleming Lan-DeMets boundaries (4 equally spaced looks):\n")
  print(transform(b, z_boundary = round(z_boundary, 4),
                  nominal_two_sided_p = signif(nominal_two_sided_p, 4)), row.names = FALSE)
  cat(sprintf("N_TESTS=%d BH_REJECT=%d OBF_FIRST=%.4f OBF_LAST=%.4f\n", nrow(tab),
              sum(tab$bh < 0.05), b$z_boundary[1], b$z_boundary[nrow(b)]))
}

if (sys.nframe() == 0L) main()
