#!/usr/bin/env Rscript
# 16_prisma_flow_conservation.R -- PRISMA 2020 screening-count conservation
# checks and a Markdown summary table. Base R only.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

prisma_check <- function(d) {
  n <- setNames(d$n, d$stage)
  checks <- data.frame(
    identity = c(
      "identified = databases + registers",
      "screened = identified - duplicates",
      "assessed = screened - excluded",
      "included = assessed - excluded"
    ),
    left = c(n[["records_databases"]] + n[["records_registers"]],
             n[["records_screened"]], n[["reports_assessed"]], n[["studies_included"]]),
    right = c(n[["records_databases"]] + n[["records_registers"]],
              n[["records_databases"]] + n[["records_registers"]] - n[["duplicates_removed"]],
              n[["records_screened"]] - n[["records_excluded"]],
              n[["reports_assessed"]] - n[["reports_excluded"]]),
    stringsAsFactors = FALSE
  )
  checks$pass <- checks$left == checks$right
  checks$difference <- checks$left - checks$right
  checks
}

markdown_table <- function(d) {
  c("| PRISMA 2020 stage | n |", "| --- | ---: |",
    sprintf("| %s | %d |", d$stage, d$n))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_prisma.csv"), stringsAsFactors = FALSE)
  checks <- prisma_check(d)
  cat("PRISMA 2020 flow conservation (synthetic_demo_only=TRUE)\n")
  for (i in seq_len(nrow(checks))) {
    cat(sprintf("[%s] %s (%d vs %d)\n", ifelse(checks$pass[i], "PASS", "FAIL"),
                checks$identity[i], checks$left[i], checks$right[i]))
  }
  cat("\n"); cat(paste(markdown_table(d), collapse = "\n"), "\n")
  cat(sprintf("CHECKS=%d ALL_PASS=%s INCLUDED=%d\n", nrow(checks),
              all(checks$pass), d$n[d$stage == "studies_included"]))
}

if (sys.nframe() == 0L) main()
