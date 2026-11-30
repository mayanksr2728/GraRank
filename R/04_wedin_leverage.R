# 04_wedin_leverage.R -- Phase 4: Subspace Projection Energy & Leverage Entropy Filtering
#
# Tasks:
# 1. Extract k-dimensional orthonormal subspace bases via SVD
# 2. Compute Subspace Projection Energy E(g) = ||U_mid(g, :)||^2_2 per gene
# 3. Perform Wedin-bounded leverage pre-filtering to stabilize feature selection
# 4. Calculate Nogueira's Stability Index (Phi) across perturbation resamples

suppressPackageStartupMessages({
  library(Matrix)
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

# ---- 2. Grassmann Subspace Basis Extraction --------------------------------
# Computes thin SVD on centered rank profiles to extract top-k orthonormal basis U_k
extract_subspace_basis <- function(X, k = 20) {
  # Center rank profiles
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  
  # Thin SVD: X = V * Sigma * U^T => U is p x k basis matrix
  k_eff <- min(k, nrow(X) - 1, ncol(X) - 1)
  svd_res <- svd(t(X_centered), nu = k_eff, nv = 0)
  
  U_k <- svd_res$u
  rownames(U_k) <- colnames(X)
  colnames(U_k) <- paste0("PC", seq_len(ncol(U_k)))
  return(U_k)
}

# ---- 3. Subspace Projection Energy Calculation E(g) ------------------------
# E(g) = ||U(g, :)||^2_2 measures feature leverage in spanning the subspace
compute_subspace_leverage <- function(U_k) {
  # Row-wise sum of squares across top-k singular vectors
  energy <- rowSums(U_k^2)
  names(energy) <- rownames(U_k)
  return(energy)
}

# Select top-N genes with maximal Subspace Projection Energy
filter_leverage_genes <- function(U_k, top_n = 10) {
  energy <- compute_subspace_leverage(U_k)
  sorted_genes <- names(sort(energy, decreasing = TRUE))
  selected <- sorted_genes[seq_len(min(top_n, length(sorted_genes)))]
  return(list(selected_genes = selected, energy_scores = energy))
}

# ---- 4. Nogueira's Feature Selection Stability Index (Phi) -----------------
# Calculates stability across M bootstrap resamples:
# Phi = 1 - (var_observed / var_max)
compute_nogueira_stability <- function(selection_matrix) {
  # selection_matrix: M x p binary matrix (1 if gene g selected in run m, 0 otherwise)
  M <- nrow(selection_matrix)
  p <- ncol(selection_matrix)
  
  # Selection frequencies per gene
  pi_g <- colMeans(selection_matrix)
  k_bar <- mean(rowSums(selection_matrix)) # Average panel size
  bar_p <- k_bar / p
  
  var_observed <- mean(pi_g * (1 - pi_g))
  var_max      <- bar_p * (1 - bar_p)
  
  if (var_max == 0) return(1.0)
  
  # Nogueira Index
  phi <- 1 - (var_observed / var_max)
  return(round(phi, 4))
}

# ---- 5. Bootstrap Leverage Stability Evaluator -----------------------------
evaluate_leverage_stability <- function(X_train, y_train, top_n = 10, k_subspace = 20, n_boot = 100) {
  n_samples  <- nrow(X_train)
  p_genes    <- ncol(X_train)
  gene_names <- colnames(X_train)
  
  selection_mat <- matrix(0, nrow = n_boot, ncol = p_genes, dimnames = list(NULL, gene_names))
  
  for (b in seq_len(n_boot)) {
    # Bootstrap resample training data
    boot_idx <- sample(seq_len(n_samples), replace = TRUE)
    X_boot   <- X_train[boot_idx, , drop = FALSE]
    
    # Extract subspace & filter by leverage energy E(g)
    U_boot  <- extract_subspace_basis(X_boot, k = k_subspace)
    lev_res <- filter_leverage_genes(U_boot, top_n = top_n)
    selection_mat[b, lev_res$selected_genes] <- 1
  }
  
  phi_score       <- compute_nogueira_stability(selection_mat)
  selection_freq  <- colMeans(selection_mat)
  top_stable_genes <- names(sort(selection_freq, decreasing = TRUE))[seq_len(top_n)]
  
  return(list(
    phi                   = phi_score,
    top_genes             = top_stable_genes,
    selection_frequencies = sort(selection_freq[top_stable_genes], decreasing = TRUE)
  ))
}

# ---- 6. End-to-End Wedin Leverage Pipeline Wrapper --------------------------
run_wedin_leverage_pipeline <- function(X_train, y_train, X_test, y_test, top_n = 10, k_subspace = 20) {
  # 1. Extract subspace basis on training ranks
  U_tr <- extract_subspace_basis(X_train, k = k_subspace)
  
  # 2. Filter top-N genes by Subspace Projection Energy
  lev_info       <- filter_leverage_genes(U_tr, top_n = top_n)
  selected_genes <- lev_info$selected_genes
  
  # 3. Subset training and test matrices to selected panel
  X_tr_sub <- X_train[, selected_genes, drop = FALSE]
  X_te_sub <- X_test[, selected_genes, drop = FALSE]
  
  # 4. Fit LASSO model on leverage-filtered features
  cv_fit    <- cv.glmnet(X_tr_sub, factor(y_train, levels = c(0, 1)), family = "binomial", alpha = 1)
  pred_link <- as.numeric(predict(cv_fit, newx = X_te_sub, s = "lambda.min", type = "link"))
  prob_pred <- as.numeric(predict(cv_fit, newx = X_te_sub, s = "lambda.min", type = "response"))
  
  # 5. Evaluate ROC AUC
  roc_obj <- roc(y_test, prob_pred, levels = c(0, 1), direction = "<", quiet = TRUE)
  auc_val <- round(as.numeric(auc(roc_obj)), 4)
  acc_val <- round(mean((prob_pred >= 0.5) == (y_test == 1)), 4)
  
  # 6. Evaluate bootstrap selection stability (Phi)
  stab_info <- evaluate_leverage_stability(X_train, y_train, top_n = top_n, k_subspace = k_subspace, n_boot = 50)
  
  return(list(
    auc            = auc_val,
    accuracy       = acc_val,
    selected_genes = selected_genes,
    stability_phi  = stab_info$phi,
    energy_scores  = lev_info$energy_scores[selected_genes]
  ))
}

message("04_wedin_leverage.R loaded successfully.")
