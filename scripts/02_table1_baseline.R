#!/usr/bin/env Rscript
# 02_table1_baseline.R -- publication-style Table 1 with mean (SD),
# median [IQR], n (%), Welch t, Mann-Whitney, chi-square, Fisher exact and SMD.
# Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

smd_continuous <- function(x, g) {
  m <- tapply(x, g, mean); s <- tapply(x, g, sd)
  (m[1] - m[2]) / sqrt((s[1]^2 + s[2]^2) / 2)
}

smd_binary <- function(p1, p2) {
  (p1 - p2) / sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
}

build_table1 <- function(d, group_col = "group") {
  g <- d[[group_col]]
  lev <- levels(factor(g))
  if (length(lev) != 2) stop("Table 1 expects exactly two groups")
  rows <- list()
  add <- function(variable, level, values, p, smd) {
    rows[[length(rows) + 1L]] <<- data.frame(
      variable = variable, level = level,
      control = values[1], treatment = values[2],
      p_value = p, smd = smd, stringsAsFactors = FALSE)
  }
  for (v in setdiff(names(d), c(group_col, "record_id"))) {
    x <- d[[v]]
    if (is.numeric(x)) {
      m <- tapply(x, g, mean); s <- tapply(x, g, sd)
      med <- tapply(x, g, median); q <- tapply(x, g, quantile, probs = c(.25, .75))
      txt <- sprintf("%.1f (%.1f) | %.1f [%.1f, %.1f]", m[1], s[1], med[1], q[[1]][1], q[[1]][2])
      txt2 <- sprintf("%.1f (%.1f) | %.1f [%.1f, %.1f]", m[2], s[2], med[2], q[[2]][1], q[[2]][2])
      p <- tryCatch(t.test(x ~ g)$p.value, error = function(e) NA_real_)
      p <- ifelse(is.na(p), tryCatch(wilcox.test(x ~ g)$p.value, error = function(e) NA_real_), p)
      add(v, "mean (SD) | median [IQR]", c(txt, txt2), p, smd_continuous(x, g))
    } else {
      tab <- table(x, g)
      p <- tryCatch({
        if (nrow(tab) == 2 && ncol(tab) == 2) fisher.test(tab)$p.value else chisq.test(tab)$p.value
      }, error = function(e) NA_real_)
      for (lv in rownames(tab)) {
        n1 <- tab[lv, 1]; n2 <- tab[lv, 2]
        p1 <- n1 / sum(tab[, 1]); p2 <- n2 / sum(tab[, 2])
        add(v, lv,
            c(sprintf("%d (%.1f%%)", n1, 100 * p1), sprintf("%d (%.1f%%)", n2, 100 * p2)),
            p, smd_binary(p1, p2))
      }
    }
  }
  do.call(rbind, rows)
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_table1.csv"), stringsAsFactors = FALSE)
  d$group <- factor(d$group, levels = c("Control", "Treatment"))
  tab <- build_table1(d)
  cat("Table 1 baseline characteristics (synthetic_demo_only=TRUE)\n")
  cat(sprintf("%-10s %-26s %-18s %-18s %8s %7s\n",
              "variable", "level", "Control", "Treatment", "p", "SMD"))
  for (i in seq_len(nrow(tab))) {
    cat(sprintf("%-10s %-26s %-18s %-18s %8.4f %7.3f\n",
                tab$variable[i], tab$level[i], tab$control[i], tab$treatment[i],
                tab$p_value[i], tab$smd[i]))
  }
  cat(sprintf("N=%d ROWS=%d MAX_ABS_SMD=%.4f\n", nrow(d), nrow(tab),
              max(abs(tab$smd), na.rm = TRUE)))
}

if (sys.nframe() == 0L) main()
