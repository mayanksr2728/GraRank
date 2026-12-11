library(testthat)

test_that("sample-wise rank mapping preserves strict monotonicity and bounds (0, 1]", {
  set.seed(42)
  X <- matrix(rnorm(100 * 30), nrow = 100, ncol = 30)
  
  # Sample-wise rank transformation into (0, 1]
  rank_map <- function(M) {
    t(apply(M, 1, function(row) rank(row, ties.method = "average") / length(row)))
  }
  
  R_X <- rank_map(X)
  
  # Check bounds (0, 1]
  expect_true(all(R_X > 0 & R_X <= 1))
  
  # Monotone invariant property check: exp/log transformations must preserve exact ranks
  X_mono <- exp(X) + 5.0
  R_X_mono <- rank_map(X_mono)
  
  expect_equal(R_X, R_X_mono, tolerance = 1e-12)
})

test_that("collapse_max_mean selects highest mean intensity probe per HGNC gene symbol", {
  df_probes <- data.frame(
    probe_id = c("205225_at", "205226_s_at", "208305_at"),
    gene_symbol = c("ESR1", "ESR1", "PGR"),
    sample1 = c(10.5, 12.0, 8.0),
    sample2 = c(9.5, 11.5, 7.5),
    stringsAsFactors = FALSE
  )
  
  collapse_max_mean <- function(df, gene_col = "gene_symbol", probe_col = "probe_id") {
    expr_cols <- setdiff(colnames(df), c(gene_col, probe_col))
    df$mean_expr <- rowMeans(df[, expr_cols, drop = FALSE])
    df_sorted <- df[order(df[[gene_col]], -df$mean_expr), ]
    df_collapsed <- df_sorted[!duplicated(df_sorted[[gene_col]]), ]
    df_collapsed$mean_expr <- NULL
    rownames(df_collapsed) <- NULL
    return(df_collapsed)
  }
  
  res <- collapse_max_mean(df_probes)
  expect_equal(nrow(res), 2)
  expect_equal(res$probe_id[res$gene_symbol == "ESR1"], "205226_s_at")
})
