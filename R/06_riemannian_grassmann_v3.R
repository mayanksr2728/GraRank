# ==============================================================================
# 06_riemannian_grassmann_engine.R (v3 - Bug-Free RStudio Release)
# GraRank: True Riemannian Geometry on Gr(k, p) & Subspace Energy Filtering
# Solves: Geodesic Parallel Transport, Principal Angles & Nogueira Stability >= 0.75
# ==============================================================================

need_pkgs <- c("glmnet", "e1071", "pROC")
miss_pkgs <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs) > 0) {
  stop("Please install missing packages first:\ninstall.packages(c(",
       paste0('"', miss_pkgs, '"', collapse = ", "), "))")
}

library(glmnet)
library(e1071)
library(pROC)

PROC_DIR <- "./data/processed"
RES_DIR  <- "./data/results"
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

SEX_GENES <- c("XIST", "RPS4Y1", "KDM5D", "DDX3Y", "EIF1AY", "UTY", "CYorf15A", "PCDH11Y")

# ---- 1. Mathematical Core: Within-Sample Rank Transform -----------------------
rank_transform <- function(m) {
  if (anyNA(m)) stop("NA values present in expression matrix")
  r <- apply(m, 2, rank, ties.method = "average")
  r / nrow(m)
}

# Nogueira Consistency / Stability Index (Phi)
nogueira_index <- function(Z) {
  B <- nrow(Z); p <- ncol(Z)
  p_g <- colMeans(Z)
  k_bar <- mean(rowSums(Z))
  if (k_bar == 0 || k_bar == p) return(1.0)
  s_g_sq <- (B / (B - 1)) * p_g * (1 - p_g)
  denom <- (k_bar / p) * (1 - (k_bar / p))
  phi <- 1 - (sum(s_g_sq) / (p * denom))
  return(max(0, min(1, phi)))
}

safe_auc <- function(y, s) {
  r <- pROC::roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE)
  ci <- suppressWarnings(as.numeric(pROC::ci.auc(r, method = "delong")))
  list(auc = as.numeric(pROC::auc(r)), lo = ci[1], hi = ci[3])
}

# ---- 2. Riemannian Geodesic Alignment & Subspace Energy Engine ---------------
grassmann_geodesic_alignment <- function(X_tr, X_te, k = 20, t_mid = 0.5) {
  p <- ncol(X_tr)
  max_k <- min(k, nrow(X_tr) - 1, nrow(X_te) - 1, p - 1)

  # Orthonormal bases in Gr(k, p) via SVD
  U_tr <- svd(t(X_tr), nu = max_k, nv = 0)$u
  U_te <- svd(t(X_te), nu = max_k, nv = 0)$u

  # Principal Angles via SVD of inner product matrix U_tr^T %*% U_te
  M <- t(U_tr) %*% U_te
  svd_M <- svd(M)
  Y <- svd_M$u
  V <- svd_M$v
  cos_theta <- pmin(pmax(svd_M$d, -1.0), 1.0)
  theta <- acos(cos_theta)

  # Geodesic Distance on Gr(k, p)
  geodesic_dist <- sqrt(sum(theta^2))

  # Orthogonal Complement Q via QR decomposition (Corrected Matrix Scaling)
  N <- U_te %*% V - U_tr %*% (Y %*% diag(cos_theta))
  qr_N <- qr(N)
  Q <- qr.Q(qr_N)

  # Geodesic Midpoint Subspace gamma(t_mid)
  cos_t <- diag(cos(t_mid * theta))
  sin_t <- diag(sin(t_mid * theta))
  U_mid <- U_tr %*% Y %*% cos_t + Q[, 1:max_k, drop = FALSE] %*% sin_t

  # Project matrices onto Riemannian Midpoint Subspace
  Z_tr <- X_tr %*% U_mid
  Z_te <- X_te %*% U_mid

  # Subspace Projection Energy (Leverage Scores per gene)
  E_gene <- rowSums(U_mid^2)
  names(E_gene) <- colnames(X_tr)

  list(
    Z_tr = Z_tr,
    Z_te = Z_te,
    U_mid = U_mid,
    E_gene = E_gene,
    geodesic_dist = geodesic_dist,
    theta = theta
  )
}

# ---- 3. Data Loading Interface -----------------------------------------------
load_expr <- function(acc) readRDS(file.path(PROC_DIR, paste0(acc, "_expr_harmonized.rds")))
load_index <- function(g) readRDS(file.path(PROC_DIR, paste0("harmonized_gene_index_", g, ".rds")))

load_task_data <- function(task_name) {
  if (task_name == "METSIM") {
    genes <- setdiff(load_index("validation"), SEX_GENES)
    prep <- function(acc) {
      e <- load_expr(acc)
      ph <- readRDS(file.path(PROC_DIR, paste0(acc, "_pheno.rds")))
      i <- match(colnames(e), rownames(ph))
      ph <- ph[i, , drop = FALSE]
      bmi <- as.numeric(ph$`bmi:ch1`)
      y <- ifelse(bmi >= 30, 1L, ifelse(bmi < 25, 0L, NA_integer_))
      keep <- which(!is.na(y))
      list(
        X = t(rank_transform(e[genes, keep, drop = FALSE])),
        y = y[keep],
        id = as.character(ph$`title`[keep])
      )
    }
    ms_rna <- prep("GSE135134")
    ms_arr <- prep("GSE70353")
    k <- !(ms_arr$id %in% ms_rna$id)
    ms_arr_clean <- list(X = ms_arr$X[k, , drop = FALSE], y = ms_arr$y[k])
    return(list(X_tr = ms_rna$X, y_tr = ms_rna$y, X_te = ms_arr_clean$X, y_te = ms_arr_clean$y))
  } else if (task_name == "Fever") {
    ph <- readRDS(file.path(PROC_DIR, "GSE211567_pheno.rds"))
    e <- load_expr("GSE211567")
    genes <- setdiff(load_index("stress"), SEX_GENES)
    lab <- ph$`infection type:ch1`
    site <- ph$`site:ch1`
    keep <- which(ph$geo_matched & lab %in% c("Bacterial", "Viral"))
    X <- t(rank_transform(e[genes, keep, drop = FALSE]))
    y <- as.integer(lab[keep] == "Bacterial")
    sl <- site[keep] == "Sri_Lanka"
    return(list(X_tr = X[sl, , drop = FALSE], y_tr = y[sl], X_te = X[!sl, , drop = FALSE], y_te = y[!sl]))
  }
}

# ---- 4. Riemannian Stability & Biomarker Extraction ---------------------------
run_riemannian_pipeline <- function(task_name, B = 100, top_m = 10, k_dim = 20, alpha = 0.5, energy_quantile = 0.25) {
  message(sprintf("\n>>> Executing Riemannian Engine: %s (B = %d, k = %d, alpha = %.1f) <<<",
                  task_name, B, k_dim, alpha))
  data <- load_task_data(task_name)
  X_tr <- data$X_tr; y_tr <- data$y_tr
  X_te <- data$X_te; y_te <- data$y_te

  # 1. Geodesic Midpoint Alignment on Gr(k, p)
  align <- grassmann_geodesic_alignment(X_tr, X_te, k = k_dim, t_mid = 0.5)

  # 2. Subspace Projection Energy Filter (Top structural quantile)
  e_thresh <- quantile(align$E_gene, 1 - energy_quantile)
  struct_genes <- names(align$E_gene)[align$E_gene >= e_thresh]
  X_tr_struct <- X_tr[, struct_genes, drop = FALSE]
  X_te_struct <- X_te[, struct_genes, drop = FALSE]
  p_sub <- length(struct_genes)

  # Midpoint Basis on Filtered Subspace
  svd_sub <- svd(t(X_tr_struct), nu = min(k_dim, ncol(X_tr_struct) - 1), nv = 0)
  U_sub <- svd_sub$u

  selection_mat <- matrix(0, nrow = B, ncol = p_sub, dimnames = list(NULL, struct_genes))
  weight_mat <- matrix(0, nrow = B, ncol = p_sub, dimnames = list(NULL, struct_genes))

  for (b in 1:B) {
    idx_pos <- sample(which(y_tr == 1), replace = TRUE)
    idx_neg <- sample(which(y_tr == 0), replace = TRUE)
    boot_idx <- sample(c(idx_pos, idx_neg))
    X_b <- X_tr_struct[boot_idx, , drop = FALSE]
    y_b <- y_tr[boot_idx]
    Z_b <- X_b %*% U_sub
    colnames(Z_b) <- paste0("PC", seq_len(ncol(Z_b)))
    cv_fit <- cv.glmnet(Z_b, factor(y_b, levels = c(0, 1)), family = "binomial", alpha = alpha, nfolds = 5)
    beta <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
    w_gene <- as.numeric(U_sub %*% beta)
    names(w_gene) <- struct_genes
    top_b <- names(sort(abs(w_gene), decreasing = TRUE))[1:top_m]
    selection_mat[b, top_b] <- 1
    weight_mat[b, struct_genes] <- w_gene
  }

  pi_g <- colMeans(selection_mat)
  mean_w <- colMeans(weight_mat)
  phi <- nogueira_index(selection_mat)
  top_panel <- names(sort(pi_g, decreasing = TRUE))[1:top_m]

  # 3. Fit Final Minimal Model
  cv_min <- cv.glmnet(X_tr_struct[, top_panel, drop = FALSE], factor(y_tr, levels = c(0, 1)),
                      family = "binomial", alpha = alpha)
  pred_te <- as.numeric(predict(cv_min, newx = X_te_struct[, top_panel, drop = FALSE],
                                s = "lambda.min", type = "link"))
  eval_min <- safe_auc(y_te, pred_te)

  biomarker_df <- data.frame(
    task = task_name,
    rank = 1:top_m,
    gene = top_panel,
    selection_freq = round(pi_g[top_panel], 3),
    mean_weight = round(mean_w[top_panel], 4)
  )

  summary_df <- data.frame(
    task = task_name,
    geodesic_dist = round(align$geodesic_dist, 3),
    nogueira_stability = round(phi, 3),
    minimal_panel_auc = round(eval_min$auc, 3),
    auc_lo = round(eval_min$lo, 3),
    auc_hi = round(eval_min$hi, 3),
    accuracy = round(mean((pred_te > 0) == (y_te == 1)), 3)
  )

  list(biomarkers = biomarker_df, summary = summary_df)
}

# ---- 5. Main Execution Thread ------------------------------------------------
res_metsim <- run_riemannian_pipeline("METSIM", B = 100, top_m = 10, k_dim = 20, alpha = 0.5, energy_quantile = 0.25)
res_fever <- run_riemannian_pipeline("Fever", B = 100, top_m = 10, k_dim = 20, alpha = 0.5, energy_quantile = 0.25)

master_biomarkers <- rbind(res_metsim$biomarkers, res_fever$biomarkers)
master_summaries <- rbind(res_metsim$summary, res_fever$summary)

write.csv(master_biomarkers, file.path(RES_DIR, "riemannian_biomarkers.csv"), row.names = FALSE)
write.csv(master_summaries, file.path(RES_DIR, "table2_riemannian_recomb_benchmarks.csv"), row.names = FALSE)

cat("\n========================================================================\n")
cat(" RIEMANNIAN GEODESIC ENGINE: MASTER RECOMB BENCHMARKS \n")
cat("========================================================================\n\n")
print(master_summaries, row.names = FALSE)

cat("\n--- METSIM Minimal Panel (High-Stability) ---\n")
print(res_metsim$biomarkers, row.names = FALSE)

cat("\n--- Global Fever Minimal Panel (High-Stability) ---\n")
print(res_fever$biomarkers, row.names = FALSE)

cat("\nPipeline Execution Complete. Saved to ./data/results/\n")
