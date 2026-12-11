#!/usr/bin/env Rscript
# ==============================================================================
# testthat.R - Master Test Runner for GraRank Conformal Suite
# ==============================================================================

suppressPackageStartupMessages({
  library(testthat)
})

# Determine project execution mode (Package vs Standalone Script Directory)
is_package <- file.exists("DESCRIPTION")

if (is_package) {
  cat("[GraRank Test Runner] Executing R Package Test Suite via test_check()...\n")
  pkg_name <- read.dcf("DESCRIPTION")[1, "Package"]
  test_check(pkg_name)
} else {
  cat("[GraRank Test Runner] Executing Standalone R Test Suite via test_dir()...\n")

  # Source core engine components if present in R/ directory
  r_files <- list.files("R", pattern = "\\.[Rr]$", full.names = TRUE)
  if (length(r_files) > 0) {
    cat(sprintf("Sourcing %d R engine module(s)...\n", length(r_files)))
    invisible(lapply(r_files, source))
  }

  # Ensure target test directory exists
  test_path <- ifelse(dir.exists("tests/testthat"), "tests/testthat", ".")

  # Run unit tests with summary reporter
  reporter <- SummaryReporter$new()
  results <- test_dir(test_path, reporter = reporter, stop_on_failure = FALSE)

  cat("\n======================================================================\n")
  cat("GraRank Unit Test Execution Summary:\n")
  print(results)
  cat("======================================================================\n")
}
