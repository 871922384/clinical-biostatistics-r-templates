#!/usr/bin/env Rscript
# 15_pubmed_api_oa_client.R -- zero-dependency client for the public
# global.jikeyan.cn /api/v1/* endpoints (MeSH, OA journals, OA papers).
# Uses base R url() + readLines() and a small base-R JSON parser.
# The committed fixture keeps the unit test fully offline.

synthetic_demo_only <- TRUE

.repo_root <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) return(normalizePath(file.path(dirname(sub("^--file=", "", f[1])), "..")))
  normalizePath(getwd())
}

json_parse <- function(text) {
  chars <- strsplit(paste(text, collapse = "\n"), "", fixed = TRUE)[[1]]
  n <- length(chars); i <- 1L
  peek <- function() if (i <= n) chars[i] else ""
  advance <- function() { ch <- if (i <= n) chars[i] else ""; i <<- i + 1L; ch }
  skip_ws <- function() while (i <= n && chars[i] %in% c(" ", "\n", "\r", "\t")) i <<- i + 1L
  parse_string <- function() {
    advance(); out <- character(0)
    while (i <= n) {
      ch <- advance()
      if (ch == '"') break
      if (ch == "\\") {
        esc <- advance()
        if (esc == "n") out <- c(out, "\n")
        else if (esc == "t") out <- c(out, "\t")
        else if (esc == "r") out <- c(out, "\r")
        else if (esc == "b") out <- c(out, "\b")
        else if (esc == "f") out <- c(out, "\f")
        else if (esc == "u") {
          hex <- paste(chars[i:min(n, i + 3L)], collapse = "")
          i <<- i + 4L
          out <- c(out, intToUtf8(strtoi(hex, 16L)))
        } else out <- c(out, esc)
      } else out <- c(out, ch)
    }
    paste(out, collapse = "")
  }
  number_chars <- strsplit("0123456789eE+-.", "", fixed = TRUE)[[1]]
  parse_number <- function() {
    start <- i
    while (i <= n && chars[i] %in% number_chars) i <<- i + 1L
    as.numeric(paste(chars[start:(i - 1L)], collapse = ""))
  }
  parse_literal <- function() {
    word <- paste(chars[i:min(n, i + 4L)], collapse = "")
    if (startsWith(word, "true")) { i <<- i + 4L; TRUE }
    else if (startsWith(word, "false")) { i <<- i + 5L; FALSE }
    else { i <<- i + 4L; NULL }
  }
  parse_array <- function() {
    advance(); skip_ws(); res <- list()
    if (peek() == "]") { advance(); return(res) }
    repeat {
      res[[length(res) + 1L]] <- parse_value(); skip_ws()
      ch <- advance()
      if (ch == "]") break
      if (ch != ",") stop("JSON array: expected , or ]")
    }
    res
  }
  parse_object <- function() {
    advance(); skip_ws(); res <- list()
    if (peek() == "}") { advance(); return(res) }
    repeat {
      skip_ws(); key <- parse_string(); skip_ws()
      if (advance() != ":") stop("JSON object: expected :")
      res[[key]] <- parse_value(); skip_ws()
      ch <- advance()
      if (ch == "}") break
      if (ch != ",") stop("JSON object: expected , or }")
    }
    res
  }
  parse_value <- function() {
    skip_ws(); ch <- peek()
    if (ch == "{") parse_object()
    else if (ch == "[") parse_array()
    else if (ch == '"') parse_string()
    else if (ch %in% c("t", "f", "n")) parse_literal()
    else parse_number()
  }
  parse_value()
}

fetch_json <- function(url) {
  con <- url(url, open = "rb")
  on.exit(close(con), add = TRUE)
  txt <- readLines(con, warn = FALSE, encoding = "UTF-8")
  json_parse(txt)
}

search_mesh <- function(q, limit = 5, base = "https://global.jikeyan.cn") {
  fetch_json(sprintf("%s/api/v1/mesh/search?q=%s&limit=%d", base, utils::URLencode(q), limit))
}

search_oa_journals <- function(q, limit = 5, base = "https://global.jikeyan.cn") {
  fetch_json(sprintf("%s/api/v1/oa-journals/search?q=%s&limit=%d", base, utils::URLencode(q), limit))
}

search_oa_papers <- function(q, limit = 5, base = "https://global.jikeyan.cn") {
  fetch_json(sprintf("%s/api/v1/oa-papers/search?q=%s&limit=%d", base, utils::URLencode(q), limit))
}

run_client <- function(fixture = TRUE, root = .repo_root()) {
  if (fixture) {
    payload <- json_parse(readLines(file.path(root, "data", "synthetic_pubmed_fixture.json"),
                                    warn = FALSE, encoding = "UTF-8"))
    source <- "offline fixture"
  } else {
    payload <- list(mesh = search_mesh("sepsis", 2),
                    journals = search_oa_journals("critical care", 2),
                    papers = search_oa_papers("sepsis", 2),
                    health = fetch_json("https://global.jikeyan.cn/api/v1/health"))
    source <- "live public API"
  }
  list(source = source, mesh = payload$mesh, journals = payload$journals,
       papers = payload$papers, health = payload$health)
}

main <- function() {
  live <- "--live" %in% commandArgs(trailingOnly = TRUE)
  r <- run_client(fixture = !live)
  cat(sprintf("Public OA API client (%s; synthetic_demo_only=TRUE)\n", r$source))
  cat(sprintf("MeSH hits: %d\n", r$mesh$count))
  for (it in r$mesh$items) cat(sprintf("  %s (%s) %s\n", it$term, it$ui, it$url))
  cat(sprintf("OA journal hits: %d\n", r$journals$count))
  for (it in r$journals$items) cat(sprintf("  %s [%s]\n", it$title, it$issn_l))
  cat(sprintf("OA paper hits: %d\n", r$papers$count))
  for (it in r$papers$items) cat(sprintf("  %s (%s)\n", it$title, it$pmid))
  cat(sprintf("MESH=%d JOURNALS=%d PAPERS=%d SOURCE=%s\n", r$mesh$count,
              r$journals$count, r$papers$count, r$source))
}

if (sys.nframe() == 0L) main()
