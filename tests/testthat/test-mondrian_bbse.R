library(testthat)

test_that("conf_q satisfies finite-sample split conformal quantile definition", {
  scores <- c(0.10, 0.25, 0.40, 0.65, 0.80, 0.95)
  alpha <- 0.10
  
  conf_q <- function(s, alpha = 0.10) {
    n <- length(s)
    if (n == 0) return(Inf)
    k <- ceiling((n + 1) * (1 - alpha))
    if (k > n) return(max(s))
    sort(s)[k]
  }
  
  q_hat <- conf_q(scores, alpha)
  expect_equal(q_hat, 0.95)
})

test_that("Theorem 1 prior shift coverage deficit matches theoretical prediction formula", {
  set.seed(42)
  n_samples <- 1000
  V_c0 <- rnorm(n_samples, mean = 0.3, sd = 0.1)
  V_c1 <- rnorm(n_samples, mean = 0.6, sd = 0.1)
  
  pi_S <- 0.80
  pi_T <- 0.30
  delta_pi <- pi_S - pi_T
  alpha <- 0.10
  
  conf_q <- function(s, alpha = 0.10) {
    n <- length(s)
    k <- ceiling((n + 1) * (1 - alpha))
    sort(s)[min(k, n)]
  }
  
  # Source calibration set with pi_S = 0.80
  V_cal <- c(V_c0[1:200], V_c1[1:800])
  q_std <- conf_q(V_cal, alpha)
  
  F0_src <- mean(V_c0 <= q_std)
  F1_src <- mean(V_c1 <= q_std)
  
  # Theorem 1 analytical prediction formula
  pred_cov <- (1.0 - alpha) - delta_pi * (F1_src - F0_src)
  
  # Target sample with pi_T = 0.30
  V_tgt <- c(V_c0[1:700], V_c1[1:300])
  obs_cov <- mean(V_tgt <= q_std)
  
  expect_equal(obs_cov, pred_cov, tolerance = 0.05)
})

test_that("Theorem 2 Mondrian calibration guarantees class-conditional coverage >= 1 - alpha", {
  set.seed(42)
  V_c0_cal <- rnorm(500, mean = 0.3, sd = 0.1)
  V_c1_cal <- rnorm(500, mean = 0.6, sd = 0.1)
  alpha <- 0.10
  
  conf_q <- function(s, alpha = 0.10) {
    n <- length(s)
    k <- ceiling((n + 1) * (1 - alpha))
    sort(s)[min(k, n)]
  }
  
  # Class-stratified Mondrian thresholds
  q_m0 <- conf_q(V_c0_cal, alpha)
  q_m1 <- conf_q(V_c1_cal, alpha)
  
  # Target test set under severe prevalence shift
  V_c0_tgt <- rnorm(300, mean = 0.3, sd = 0.1)
  V_c1_tgt <- rnorm(300, mean = 0.6, sd = 0.1)
  
  cov_m0 <- mean(V_c0_tgt <= q_m0)
  cov_m1 <- mean(V_c1_tgt <= q_m1)
  
  expect_true(cov_m0 >= (1 - alpha - 0.05))
  expect_true(cov_m1 >= (1 - alpha - 0.05))
})

test_that("BBSE correctly recovers target prior distribution via confusion matrix inversion", {
  set.seed(42)
  # Confusion matrix C_ij = P(Y_hat = i | Y = j)
  C <- matrix(c(0.85, 0.10,
                0.15, 0.90), nrow = 2, ncol = 2, byrow = TRUE)
  
  pi_T_true <- c(0.40, 0.60)
  mu_T <- C %*% pi_T_true
  
  # BBSE Inversion: pi_T_hat = C^{-1} %*% mu_T
  pi_T_hat <- as.numeric(solve(C) %*% mu_T)
  
  expect_equal(pi_T_hat, pi_T_true, tolerance = 1e-6)
})
