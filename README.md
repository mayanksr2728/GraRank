# **GraRank**: Joint Rank-Preserving Riemannian Procrustes Alignment (JR-RPA)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![R 4.3+](https://img.shields.io/badge/R-4.3%2B-276DC3.svg)](https://www.r-project.org/)
[![Repository](https://img.shields.io/badge/GitHub-mayanksr2728%2FGraRank-181717.svg)](https://github.com/mayanksr2728/GraRank)

Official implementation and reproducibility benchmark for:

> **Calibrated Cross-Platform Transcriptomic Domain Alignment for Emergency Biodosimetry Triage**

---

## 📌 **Overview**

Machine learning models transferred across transcriptomic platforms (e.g., RNA-seq to quantitative PCR) routinely achieve high discrimination metrics ($\text{ROC AUC} = 0.933\text{--}0.998$). However, safe clinical deployment and emergency triage require reliable confidence calibration guarantees under domain shift.

**GraRank (JR-RPA)** implements an inductive, leakage-free alignment framework:

1. **Within-Sample Relative Rank Transformation**: Converts raw expression values into relative ranks $R(\mathbf{x}) \in (0, 1]^p$, preserving ordinal structures under monotonic platform intensity shifts.
2. **Grassmann Subspace Midpoint Transport**: Extracts orthonormal bases $\mathbf{U}_k \in \text{Gr}(k, p)$ via SVD and projects sample profiles onto an inductive geodesic midpoint $\mathbf{U}_{\text{mid}}$ without test-label leakage.
3. **Subspace Leverage Pre-Filtering**: Filters features by Subspace Projection Energy $E(g) = \Vert{}\mathbf{U}_{\text{mid}}(g, :)\Vert{}_2^2$ to stabilize biomarker selection ($\Phi \ge 0.75$).
4. **Mondrian-BBSE Calibration**: Combines class-stratified Mondrian quantiles with shift-weighted importance estimation to align target-domain prediction coverage with nominal $90\%$ confidence levels.

---

## 📁 **Repository Structure**

```text
GraRank/
├── R/
│   ├── 01_ingest_data.R             # 5-tier HGNC probe harmonization & GEO ingestion
│   ├── 02_rank_transforms.R         # Within-sample relative rank transformation operator
│   ├── 03_grassmann_engine.R        # SVD & Riemannian Geodesic Midpoint transport on Gr(k, p)
│   ├── 04_wedin_leverage.R          # Subspace projection energy & leverage entropy filtering
│   ├── 05_mondrian_bbse.R           # Class-stratified Mondrian calibration & BBSE weights
│   ├── 06_riemannian_grassmann_v3.R # Alignment harness and uncertainty benchmarking
│   ├── generate_figures.R           # Automated figure generator
│   └── master_pipeline-v2.R         # Outer-holdout benchmark runner & cross-validation
├── data/
│   ├── raw/                         # Raw GEO series matrices (GSE56457, GSE47774, etc.)
│   ├── processed/                   # Harmonized label-free HGNC matrices (p = 6,120)
│   └── deduplicated/                # Deduplicated cohort profiles (187 dropped, rho > 0.95)
├── results/
│   ├── tables/                      # Evaluation metrics and benchmark results
│   └── figures/                     # Publication figures
├── LICENSE                          # MIT Open-Source License
└── README.md                        # Main repository documentation


---

## 💻 **Installation & Quickstart**

### **1. Prerequisites**
Requires R version **4.3.0** or higher. Install dependencies in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("GEOquery", "limma", "org.Hs.eg.db", "AnnotationDbi", "sva"))
install.packages(c("glmnet", "e1071", "pROC", "MASS", "Matrix", "ggplot2", "dplyr"))
```

### **2. Clone Repository**

```bash
git clone [https://github.com/mayanksr2728/GraRank.git](https://github.com/mayanksr2728/GraRank.git)
cd GraRank
```

### **3. Run Benchmark Pipeline**

```r
source("R/master_pipeline-v2.R")

# Execute benchmark transfer
results <- run_grarank_benchmark(
  source_id  = "GSE20194",
  target_id  = "GSE25066",
  k_subspace = 10,
  alpha      = 0.10
)

cat("Marginal Coverage:", results$coverage_marginal, "\n")
cat("Expected Calibration Error (ECE):", results$ece, "\n")
```

---

## 📊 **Multi-Cohort Benchmark Results Summary**

| Task / Transfer | Method | ROC AUC | Accuracy | ECE | Coverage (Target 90%) | Null Permutation AUC |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **METSIM (Array $\to$ RNA-seq)** | **GraRank (JR-RPA)** | **0.968** | **82.6%** | **0.082** | **91.2%** | **0.407** |
| METSIM (Array $\to$ RNA-seq) | QuantileNorm + ElasticNet | 0.836 | 71.5% | 0.215 | 89.7% | 0.500 |
| METSIM (Array $\to$ RNA-seq) | Rank-In + LASSO | 0.889 | 77.5% | 0.126 | 89.7% | 0.500 |
| METSIM (Array $\to$ RNA-seq) | $k$-TSP Pair Classifier | 0.926 | 80.4% | 0.140 | 94.6% | 0.500 |
| **Fever (Sri Lanka $\to$ USA)** | **GraRank (JR-RPA)** | **0.862** | **73.5%** | **0.098** | **90.9%** | **0.436** |

---

## 📄 **License**

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
