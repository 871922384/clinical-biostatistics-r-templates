#!/usr/bin/env Rscript
# 14_rct_randomization_audit.R -- permuted-block and stratified randomization
# with a SHA-256 audit manifest. Base R only; SHA-256 uses digest when
# installed and otherwise the platform shasum / sha256sum utility.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

sha256_hex <- function(text) {
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(text, algo = "sha256", serialize = FALSE))
  }
  tf <- tempfile()
  on.exit(unlink(tf))
  writeLines(text, tf, sep = "")
  if (nzchar(Sys.which("sha256sum"))) {
    out <- system2("sha256sum", tf, stdout = TRUE)
  } else if (nzchar(Sys.which("shasum"))) {
    out <- system2("shasum", c("-a", "256", tf), stdout = TRUE)
  } else {
    stop("No SHA-256 implementation available")
  }
  sub("[[:space:]].*$", "", out[1])
}

permuted_block <- function(n, block_sizes, seed, arms = c("A", "B")) {
  set.seed(seed)
  alloc <- character(0); i <- 1L
  while (length(alloc) < n) {
    bs <- block_sizes[(i - 1L) %% length(block_sizes) + 1L]
    if (bs %% length(arms) != 0) stop("block size must be divisible by the number of arms")
    block <- sample(rep(arms, each = bs / length(arms)))
    alloc <- c(alloc, block); i <- i + 1L
  }
  alloc[seq_len(n)]
}

randomize_trial <- function(d) {
  rows <- list(); id <- 1L
  for (i in seq_len(nrow(d))) {
    bs <- as.integer(strsplit(d$block_sizes[i], ",")[[1]])
    arm <- permuted_block(d$n[i], bs, d$seed[i])
    rows[[i]] <- data.frame(participant_id = sprintf("P%04d", id:(id + d$n[i] - 1L)),
                            stratum = d$stratum[i], arm = arm,
                            stringsAsFactors = FALSE)
    id <- id + d$n[i]
  }
  out <- do.call(rbind, rows)
  manifest <- paste(out$participant_id, out$stratum, out$arm, sep = ",")
  list(allocation = out, digest = sha256_hex(paste(manifest, collapse = "\n")),
       manifest = manifest)
}

verify_digest <- function(result) {
  identical(result$digest, sha256_hex(paste(result$manifest, collapse = "\n")))
}

main <- function() {
  root <- .repo_root()
  d <- read.csv(file.path(root, "data", "synthetic_rct.csv"), stringsAsFactors = FALSE)
  r <- randomize_trial(d)
  tab <- table(r$allocation$stratum, r$allocation$arm)
  cat("Stratified permuted-block randomization audit (synthetic_demo_only=TRUE)\n")
  print(tab)
  cat(sprintf("SHA-256 digest: %s\n", r$digest))
  cat(sprintf("Digest verified: %s\n", verify_digest(r)))
  cat(sprintf("N=%d SHA256=%s VERIFIED=%s\n", nrow(r$allocation), r$digest,
              verify_digest(r)))
}

if (sys.nframe() == 0L) main()
