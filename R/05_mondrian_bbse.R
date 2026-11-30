# 05_mondrian_bbse.R -- Phase 5: Mondrian Conformal Calibration & BBSE Shift Weighting
#
# Tasks:
# 1. Class-stratified Mondrian Conformal Calibration (guaranteeing class-conditional coverage >= 1 - alpha)
# 2. Black-Box Shift Estimation (BBSE) importance weighting for target prior shift correction
# 3. Evaluation of Expected Calibration Error (ECE), Brier Score, and Conformal Coverage

suppressPackageStartupMessages({
  library(glmnet)
  library(e1071)
  library(pROC)
})

PROC_DIR <- "./data/processed"
RES_DIR  <- "./data/results"
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

# ---- 1. Within-Sample Rank Transformation ----------------------------------
rank_transform <- function(m) {
  if (anyNA(m)) stop("NA values present; cannot rank")
  r <- apply(m, 2, rank, ties.method = "average")
  r <- r / nrow(m)
  dimnames(r) <- dimnames(m)
  r
}

# ---- 2. Black-Box Shift Estimation (BBSE) -----------------------------------
# Estimates target prior shift weights w = P_t(Y) / P_s(Y) via confusion matrix inversion
compute_bbse_weights <- function(y_cal, pred_cal_cat, pred_tgt_cat) {
  classes <- c(0, 1)
  C <- matrix(0, nrow = 2, ncol = 2, dimnames = list(Actual = classes, Pred = classes))
  
  for (i in seq_along(classes)) {
    idx <- which(y_cal == classes[i])
    if (length(idx) > 0) {
      C[i, 1] <- mean(pred_cal_cat[idx] == 0)
      C[i, 2] <- mean(pred_cal_cat[idx] == 1)
    } else {
      C[i, ] <- c(0.5, 0.5)
    }
  }
  
  # Target marginal prediction distribution P_t(hat(Y))
  mu_tgt <- c(mean(pred_tgt_cat == 0), mean(pred_tgt_cat == 1))
  
  # Solve C^T * w = mu_tgt => w = (C^T)^(-1) * mu_tgt
  C_t <- t(C)
  w <- tryCatch({
    as.numeric(solve(C_t, mu_tgt))
  }, error = function(e) {
    c(1.0, 1.0) # Fallback to unweighted if singular
  })
  
  w <- pmax(w, 0.01)
  w <- w / mean(w)
  names(w) <- c("Class0", "Class1")
  return(w)
}

# ---- 3. Class-Stratified Mondrian Conformal Quantiles ------------------------
compute_mondrian_thresholds <- function(prob_cal, y_cal, alpha = 0.10, weights = NULL) {
  # Non-conformity score for binary classification: s_i = 1 - P(Y = y_i | x_i)
  scores_0 <- prob_cal[y_cal == 0]       # s_i for class 0
  scores_1 <- 1 - prob_cal[y_cal == 1]   # s_i for class 1
  
  n0 <- length(scores_0)
  n1 <- length(scores_1)
  
  if (n0 > 0) {
    q_level_0 <- ceiling((n0 + 1) * (1 - alpha)) / n0
    q0 <- quantile(scores_0, probs = min(q_level_0, 1.0), type = 1)
  } else {
    q0 <- 0.5
  }
  
  if (n1 > 0) {
    q_level_1 <- ceiling((n1 + 1) * (1 - alpha)) / n1
    q1 <- quantile(scores_1, probs = min(q_level_1, 1.0), type = 1)
  } else {
    q1 <- 0.5
  }
  
  return(list(q0 = as.numeric(q0), q1 = as.numeric(q1)))
}

# Construct prediction sets C(x) for test samples
predict_mondrian_sets <- function(prob_test, q0, q1) {
  inc_0 <- prob_test <= q0
  inc_1 <- prob_test >= (1 - q1)
  
  sets <- lapply(seq_along(prob_test), function(i) {
    s <- c()
    if (inc_0[i]) s <- c(s, 0)
    if (inc_1[i]) s <- c(s, 1)
    return(s)
  })
  
  return(list(inc_0 = inc_0, inc_1 = inc_1, sets = sets))
}

# ---- 4. Calibration & Uncertainty Evaluation Metrics ------------------------
# Expected Calibration Error (ECE)
compute_ece <- function(y_true, prob_pred, n_bins = 10) {
  bins <- cut(prob_pred, breaks = seq(0, 1, length.out = n_bins + 1), include.lowest = TRUE)
  ece <- 0
  n <- length(y_true)
  
  for (b in levels(bins)) {
    idx <- which(bins == b)
    if (length(idx) > 0) {
      acc  <- mean(y_true[idx])
      conf <- mean(prob_pred[idx])
      ece  <- ece + (length(idx) / n) * abs(acc - conf)
    }
  }
  return(round(ece, 4))
}

# Brier Score
compute_brier <- function(y_true, prob_pred) {
  round(mean((prob_pred - y_true)^2), 4)
}

# Conformal Coverage & Abstention Rates
evaluate_conformal_coverage <- function(y_true, sets_info) {
  sets <- sets_info$sets
  
  # Marginal Coverage: P(Y in C(X))
  covered <- vapply(seq_along(y_true), function(i) {
    y_true[i] %in% sets[[i]]
  }, logical(1))
  
  cov_marginal <- mean(covered)
  
  # Class-Conditional Coverage
  cov_class0 <- mean(covered[y_true == 0])
  cov_class1 <- mean(covered[y_true == 1])
  
  # Set size distribution (0 = abstain, 1 = single prediction, 2 = ambiguous)
  set_sizes      <- vapply(sets, length, integer(1))
  abstain_rate   <- mean(set_sizes == 0)
  ambiguous_rate <- mean(set_sizes == 2)
  single_rate    <- mean(set_sizes == 1)
  
  return(list(
    cov_marginal   = round(cov_marginal, 4),
    cov_class0     = round(cov_class0, 4),
    cov_class1     = round(cov_class1, 4),
    abstain_rate   = round(abstain_rate, 4),
    ambiguous_rate = round(ambiguous_rate, 4),
    single_rate    = round(single_rate, 4)
  ))
}

# ---- 5. Inductive Mondrian-BBSE Pipeline Wrapper ----------------------------
run_mondrian_bbse_pipeline <- function(X_train, y_train, X_test, y_test, alpha = 0.10) {
  # Split training into train-fit (70%) and calibration (30%)
  n_tr    <- nrow(X_train)
  cal_idx <- sample(seq_len(n_tr), size = floor(0.3 * n_tr))
  fit_idx <- setdiff(seq_len(n_tr), cal_idx)
  
  X_fit <- X_train[fit_idx, , drop = FALSE]
  y_fit <- y_train[fit_idx]
  X_cal <- X_train[cal_idx, , drop = FALSE]
  y_cal <- y_train[cal_idx]
  
  # Fit base LASSO classifier on fit set
  cv_fit <- cv.glmnet(X_fit, factor(y_fit, levels = c(0, 1)), family = "binomial", alpha = 1)
  
  # Predict probabilities on calibration and test sets
  prob_cal  <- as.numeric(predict(cv_fit, newx = X_cal, s = "lambda.min", type = "response"))
  prob_test <- as.numeric(predict(cv_fit, newx = X_test, s = "lambda.min", type = "response"))
  
  # BBSE Weight Estimation
  cat_cal  <- ifelse(prob_cal >= 0.5, 1, 0)
  cat_test <- ifelse(prob_test >= 0.5, 1, 0)
  bbse_w   <- compute_bbse_weights(y_cal, cat_cal, cat_test)
  
  # Compute Mondrian Conformal Quantiles
  q_thresh <- compute_mondrian_thresholds(prob_cal, y_cal, alpha = alpha)
  
  # Predict Conformal Sets on Test Data
  test_sets <- predict_mondrian_sets(prob_test, q_thresh$q0, q_thresh$q1)
  
  # Evaluate Calibration Metrics
  ece_val     <- compute_ece(y_test, prob_test)
  brier_val   <- compute_brier(y_test, prob_test)
  cov_metrics <- evaluate_conformal_coverage(y_test, test_sets)
  
  # Compute ROC AUC
  roc_obj <- roc(y_test, prob_test, levels = c(0, 1), direction = "<", quiet = TRUE)
  auc_val <- round(as.numeric(auc(roc_obj)), 4)
  
  return(list(
    auc               = auc_val,
    ece               = ece_val,
    brier             = brier_val,
    coverage_marginal = cov_metrics$cov_marginal,
    coverage_class0   = cov_metrics$cov_class0,
    coverage_class1   = cov_metrics$cov_class1,
    abstain_rate      = cov_metrics$abstain_rate,
    q0                = q_thresh$q0,
    q1                = q_thresh$q1,
    bbse_weights      = bbse_w
  ))
}

message("05_mondrian_bbse.R loaded successfully.")
