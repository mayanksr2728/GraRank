# ==============================================================================
# GraRank: Master End-to-End Pipeline in RStudio (Phases 1 - 5)
# Title: Rank-Geometric Grassmann Subspace Alignment for Cross-Platform &
# Cross-Site Transcriptomic Domain Transfer
# ==============================================================================

# ---- 0. Setup & Dependencies -------------------------------------------------
need_pkgs <- c("glmnet", "e1071", "pROC", "ggplot2", "gridExtra")
miss_pkgs <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs) > 0) {
  stop("Please install missing packages first:\ninstall.packages(c(",
       paste0('"', miss_pkgs, '"', collapse = ", "), "))")
}

library(glmnet)
library(e1071)
library(pROC)
library(ggplot2)
library(gridExtra)

PROC_DIR <- "./data/processed"
RES_DIR  <- "./data/results"
FIG_DIR  <- "./figures"
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RES_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(2026)

# Sex-linked genes filtered to eliminate demographic confounding
SEX_GENES <- c("XIST", "RPS4Y1", "KDM5D", "DDX3Y", "EIF1AY", "UTY", "CYorf15A", "PCDH11Y")

# ---- 1. Mathematical Core Functions -------------------------------------------
# Within-sample relative rank transform (0, 1]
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

# Safe ROC and DeLong Confidence Interval
safe_auc <- function(y, s) {
  r <- pROC::roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE)
  ci <- suppressWarnings(as.numeric(pROC::ci.auc(r, method = "delong")))
  list(auc = as.numeric(pROC::auc(r)), lo = ci[1], hi = ci[3], roc = r)
}

# Subspace Projection via Grassmann Orthonormal Basis Uk
project_grassmann <- function(X_tr, X_te, k = 20) {
  max_k <- min(k, nrow(X_tr) - 1, ncol(X_tr) - 1)
  svd_tr <- svd(t(X_tr), nu = max_k, nv = 0)
  U_k <- svd_tr$u
  Z_tr <- X_tr %*% U_k
  Z_te <- X_te %*% U_k
  colnames(Z_tr) <- paste0("PC", seq_len(ncol(Z_tr)))
  colnames(Z_te) <- paste0("PC", seq_len(ncol(Z_te)))
  list(Z_tr = Z_tr, Z_te = Z_te, U_k = U_k)
}

# Elastic Net (alpha = 0.5) / LASSO (alpha = 1.0) Classifier
fit_glmnet <- function(Z, y, alpha = 0.5) {
  nf <- min(5, min(table(y)))
  if (nf < 3) return(NULL)
  glmnet::cv.glmnet(Z, factor(y, levels = c(0, 1)), family = "binomial",
                    alpha = alpha, nfolds = nf, type.measure = "deviance")
}

pred_glmnet <- function(fit, Z) {
  as.numeric(predict(fit, newx = Z, s = "lambda.min", type = "link"))
}

# ---- 2. Data Loading & Ingestion Interface -----------------------------------
load_expr <- function(acc) readRDS(file.path(PROC_DIR, paste0(acc, "_expr_harmonized.rds")))
load_index <- function(g) readRDS(file.path(PROC_DIR, paste0("harmonized_gene_index_", g, ".rds")))
mk <- function(X, y, batch) list(X = X, y = as.integer(y), batch = rep(batch, length(y)))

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
    k <- !(ms_arr$id %in% ms_rna$id) # Strip patient overlap across cohorts
    ms_arr_clean <- list(X = ms_arr$X[k, , drop = FALSE], y = ms_arr$y[k], id = ms_arr$id[k])
    return(list(tr = mk(ms_rna$X, ms_rna$y, "rnaseq"), te = mk(ms_arr_clean$X, ms_arr_clean$y, "array")))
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
    return(list(tr = mk(X[sl, , drop = FALSE], y[sl], "Sri_Lanka"),
                te = mk(X[!sl, , drop = FALSE], y[!sl], "United_States")))
  }
}

# ---- 3. Phase 3 & 4: Grassmann Engine & Monte Carlo Loop ---------------------
run_pipeline_task <- function(task_name, B = 100, top_m = 10, k_dim = 20, alpha = 0.5) {
  message(sprintf("\n>>> Executing Pipeline Task: %s (k = %d, alpha = %.1f) <<<",
                  task_name, k_dim, alpha))
  data <- load_task_data(task_name)
  tr <- data$tr; te <- data$te
  gene_names <- colnames(tr$X)
  p <- length(gene_names)

  # Phase 3: Grassmann Full Subspace Alignment
  proj_full <- project_grassmann(tr$X, te$X, k = k_dim)
  fit_grass <- fit_glmnet(proj_full$Z_tr, tr$y, alpha = alpha)
  pred_grass <- pred_glmnet(fit_grass, proj_full$Z_te)
  eval_grass <- safe_auc(te$y, pred_grass)

  # Phase 4: Monte Carlo Bootstrap Loop with Locked Uk Basis
  max_k <- min(k_dim, nrow(tr$X) - 1, ncol(tr$X) - 1)
  svd_full <- svd(t(tr$X), nu = max_k, nv = 0)
  U_k_fixed <- svd_full$u

  selection_matrix <- matrix(0, nrow = B, ncol = p, dimnames = list(NULL, gene_names))
  weight_matrix <- matrix(0, nrow = B, ncol = p, dimnames = list(NULL, gene_names))

  for (b in seq_len(B)) {
    idx_pos <- sample(which(tr$y == 1), replace = TRUE)
    idx_neg <- sample(which(tr$y == 0), replace = TRUE)
    boot_idx <- sample(c(idx_pos, idx_neg))
    X_b <- tr$X[boot_idx, , drop = FALSE]
    y_b <- tr$y[boot_idx]
    Z_tr_b <- X_b %*% U_k_fixed
    colnames(Z_tr_b) <- paste0("PC", seq_len(ncol(Z_tr_b)))
    cv_fit <- fit_glmnet(Z_tr_b, y_b, alpha = alpha)
    if (is.null(cv_fit)) next
    beta <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]
    w_gene <- as.numeric(U_k_fixed %*% beta)
    names(w_gene) <- gene_names
    top_genes_fold <- names(sort(abs(w_gene), decreasing = TRUE))[seq_len(top_m)]
    selection_matrix[b, top_genes_fold] <- 1
    weight_matrix[b, ] <- w_gene
  }

  pi_g <- colMeans(selection_matrix)
  mean_weights <- colMeans(weight_matrix)
  nogueira_phi <- nogueira_index(selection_matrix)
  top_panel_genes <- names(sort(pi_g, decreasing = TRUE))[1:top_m]

  # Evaluate Minimal Panel
  X_tr_min <- tr$X[, top_panel_genes, drop = FALSE]
  X_te_min <- te$X[, top_panel_genes, drop = FALSE]
  cv_min <- fit_glmnet(X_tr_min, tr$y, alpha = alpha)
  pred_min <- pred_glmnet(cv_min, X_te_min)
  eval_min <- safe_auc(te$y, pred_min)

  biomarker_df <- data.frame(
    task = task_name,
    rank = 1:top_m,
    gene = top_panel_genes,
    selection_freq = round(pi_g[top_panel_genes], 3),
    mean_weight = round(mean_weights[top_panel_genes], 4)
  )

  summary_df <- data.frame(
    task = task_name,
    n_bootstrap = B,
    panel_size = top_m,
    nogueira_stability = round(nogueira_phi, 3),
    full_grassmann_auc = round(eval_grass$auc, 3),
    minimal_panel_auc = round(eval_min$auc, 3),
    auc_lo = round(eval_min$lo, 3),
    auc_hi = round(eval_min$hi, 3),
    accuracy = round(mean((pred_min > 0) == (te$y == 1)), 3)
  )

  list(biomarkers = biomarker_df, summary = summary_df)
}

# ---- 4. Main Execution Thread ------------------------------------------------
res_metsim <- run_pipeline_task("METSIM", B = 100, top_m = 10, k_dim = 20, alpha = 0.5)
res_fever <- run_pipeline_task("Fever", B = 100, top_m = 10, k_dim = 20, alpha = 0.5)

master_biomarkers <- rbind(res_metsim$biomarkers, res_fever$biomarkers)
master_summaries <- rbind(res_metsim$summary, res_fever$summary)

write.csv(master_biomarkers, file.path(RES_DIR, "phase4_biomarkers.csv"), row.names = FALSE)
write.csv(master_summaries, file.path(RES_DIR, "table1_master_recomb_benchmarks.csv"), row.names = FALSE)

cat("\n========================================================================\n")
cat(" GraRank: MASTER BENCHMARK SUMMARY & BIOMARKERS \n")
cat("========================================================================\n\n")
print(master_summaries, row.names = FALSE)

cat("\n--- METSIM Minimal Panel ---\n")
print(res_metsim$biomarkers, row.names = FALSE)

cat("\n--- Global Fever Minimal Panel ---\n")
print(res_fever$biomarkers, row.names = FALSE)

cat("\nPipeline Execution Complete. Master table saved to ./data/results/\n")
