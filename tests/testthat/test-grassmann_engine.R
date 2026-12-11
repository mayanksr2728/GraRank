library(testthat)

test_that("topk_basis extracts orthonormal basis on Grassmann manifold Gr(k, p)", {
  set.seed(42)
  p <- 30
  k <- 10
  X <- matrix(rnorm(100 * p), nrow = 100, ncol = p)
  
  topk_basis <- function(M, k) {
    svd_res <- svd(scale(M, center = TRUE, scale = FALSE))
    return(svd_res$v[, 1:k, drop = FALSE])
  }
  
  U <- topk_basis(X, k)
  
  # Verify basis dimensions
  expect_equal(dim(U), c(p, k))
  
  # Verify orthonormality: U^T %*% U = I_k
  I_k <- t(U) %*% U
  expect_equal(I_k, diag(k), tolerance = 1e-10)
})

test_that("principal angles and direction cosines compute correctly across subspaces", {
  set.seed(42)
  p <- 30
  k <- 5
  
  U1 <- qr.Q(qr(matrix(rnorm(p * k), p, k)))
  U2 <- qr.Q(qr(matrix(rnorm(p * k), p, k)))
  
  ang_stats <- function(U1, U2) {
    S <- svd(t(U1) %*% U2)$d
    S <- pmin(pmax(S, -1.0), 1.0)
    thetas <- acos(S)
    return(list(principal_angles = thetas, cos_theta = S))
  }
  
  res <- ang_stats(U1, U2)
  expect_length(res$principal_angles, k)
  expect_true(all(res$cos_theta >= 0.0 & res$cos_theta <= 1.0))
})
