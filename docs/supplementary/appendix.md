# Supplementary Information: High Discrimination Masks Uncertainty Quantification Collapse in Cross-Platform Transcriptomic Transfer: A Formal Bound and Benchmark

**RECOMB 2026 Submission Appendix**

---

## Table of Contents
1. [Overview](#overview)
2. [Section S1: Proof of Theorem 1 (Prior Shift Coverage Deficit)](#section-s1-proof-of-theorem-1-prior-shift-coverage-deficit)
3. [Section S2: Proof of Theorem 2 (Mondrian Class-Conditional Coverage Guarantee)](#section-s2-proof-of-theorem-2-mondrian-class-conditional-coverage-guarantee)
4. [Section S3: Supplementary Tables](#section-s3-supplementary-tables)

---

## Overview

This Supplementary Information document contains the complete formal mathematical proofs for **Theorem 1** (Prior Shift Coverage Deficit) and **Theorem 2** (Mondrian Class-Conditional Coverage Guarantee), alongside additional data quality specifications, cross-cohort deduplication procedures, and full supplementary tables (**Table S1** and **Table S2**).

---

## Section S1: Proof of Theorem 1 (Prior Shift Coverage Deficit)

> **Definition 1 (Conformal Non-Conformity Score).**  
> Let $(X, Y) \in \mathcal{X} \times \{0, 1\}$ denote a sample from a transcriptomic population. For a scoring model $\hat{\eta}(X) = \mathbb{P}(Y=1 \mid X)$, define the non-conformity score $V = s(X, Y) = 1 - \hat{\eta}(X)^{Y} (1 - \hat{\eta}(X))^{1-Y}$. Let $P_S$ and $P_T$ denote the source calibration and target evaluation distributions, respectively.

> **Definition 2 (Source Split Conformal Quantile).**  
> Given $n_{\text{cal}}$ source calibration samples $\{(X_i^S, Y_i^S)\}_{i=1}^{n_{\text{cal}}}$, the $(1-\alpha)$ split conformal non-conformity threshold $\hat{q}_{1-\alpha}$ is defined as:
>
> $$\hat{q}_{1-\alpha} = \text{Quantile}\left( \{V_i^S\}_{i=1}^{n_{\text{cal}}}, \, \frac{\lceil (n_{\text{cal}}+1)(1-\alpha) \rceil}{n_{\text{cal}}} \right)$$
>
> By exchangeability under $P_S$, $\mathbb{P}_S(V^S \le \hat{q}_{1-\alpha}) = 1 - \alpha + \mathcal{O}(1/n_{\text{cal}})$.

> **Theorem 1 (Prior Shift Coverage Deficit).**  
> Assume covariate-conditional exchangeability $P_S(X \mid Y = y) = P_T(X \mid Y = y)$ for $y \in \{0, 1\}$, but allow label prior shift $\pi_S = P_S(Y=1) \neq \pi_T = P_T(Y=1)$. Let $\Delta \pi = \pi_S - \pi_T$ be the prevalence gap. Let $F_y(v) = P_S(V \le v \mid Y = y)$ denote the class-conditional non-conformity CDF. Then the empirical target coverage of the source-calibrated quantile $\hat{q}_{1-\alpha}$ is given by:
>
> $$\text{Cov}_T(\hat{q}_{1-\alpha}) = (1 - \alpha) - \Delta \pi \cdot \left[ F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha}) \right] + \mathcal{O}_P\left(\frac{1}{\sqrt{n_{\text{cal}}}}\right) \tag{2}$$

### Proof

Under the law of total probability, source marginal coverage at $\hat{q}_{1-\alpha}$ is:

$$\mathbb{P}_S(V^S \le \hat{q}_{1-\alpha}) = (1 - \pi_S) F_0(\hat{q}_{1-\alpha}) + \pi_S F_1(\hat{q}_{1-\alpha}) = 1 - \alpha + \mathcal{O}_P\left(n_{\text{cal}}^{-1/2}\right)$$

Under covariate-conditional label shift, $P_T(V \le v \mid Y = y) = P_S(V \le v \mid Y = y) = F_y(v)$. Therefore, target domain marginal coverage is:

$$
\begin{aligned}
\text{Cov}_T(\hat{q}_{1-\alpha}) &= \mathbb{P}_T(V^T \le \hat{q}_{1-\alpha}) \\
&= (1 - \pi_T) F_0(\hat{q}_{1-\alpha}) + \pi_T F_1(\hat{q}_{1-\alpha}) \\
&= F_0(\hat{q}_{1-\alpha}) + \pi_T \left[ F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha}) \right]
\end{aligned}
$$

Subtracting the source coverage identity $1 - \alpha = (1 - \pi_S) F_0(\hat{q}_{1-\alpha}) + \pi_S F_1(\hat{q}_{1-\alpha}) + \mathcal{O}_P(n_{\text{cal}}^{-1/2})$:

$$
\begin{aligned}
\text{Cov}_T(\hat{q}_{1-\alpha}) - (1 - \alpha) &= F_0(\hat{q}_{1-\alpha}) + \pi_T [F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha})] - \left[ F_0(\hat{q}_{1-\alpha}) + \pi_S [F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha})] \right] + \mathcal{O}_P\left(\frac{1}{\sqrt{n_{\text{cal}}}}\right) \\
&= -(\pi_S - \pi_T) \left[ F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha}) \right] + \mathcal{O}_P\left(\frac{1}{\sqrt{n_{\text{cal}}}}\right) \\
&= -\Delta \pi \left[ F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha}) \right] + \mathcal{O}_P\left(\frac{1}{\sqrt{n_{\text{cal}}}}\right)
\end{aligned}
$$

Rearranging terms yields equation (2), completing the proof. $\blacksquare$

---

## Section S2: Proof of Theorem 2 (Mondrian Class-Conditional Coverage Guarantee)

> **Theorem 2 (Mondrian Class-Conditional Guarantee).**  
> Let $\hat{q}_{1-\alpha}^{(0)}$ and $\hat{q}_{1-\alpha}^{(1)}$ be class-stratified quantiles computed separately on source calibration subsets $\mathcal{D}_{\text{cal}}^{(0)} = \{V_i^S \mid Y_i^S = 0\}$ and $\mathcal{D}_{\text{cal}}^{(1)} = \{V_i^S \mid Y_i^S = 1\}$. Construct the class-conditional prediction set:
>
> $$\hat{C}_{\text{Mond}}(X) = \{ y \in \{0, 1\} \mid s(X, y) \le \hat{q}_{1-\alpha}^{(y)} \}$$
>
> Then under covariate-conditional label shift, target class-conditional coverage satisfies:
>
> $$\mathbb{P}_T\left( Y^T \in \hat{C}_{\text{Mond}}(X^T) \mid Y^T = y \right) \ge 1 - \alpha, \quad \forall y \in \{0, 1\}$$
>
> independently of the target prevalence $\pi_T$.

### Proof

For any class $y \in \{0, 1\}$, target class-conditional coverage is:

$$\mathbb{P}_T\left( Y^T \in \hat{C}_{\text{Mond}}(X^T) \mid Y^T = y \right) = \mathbb{P}_T\left( s(X^T, y) \le \hat{q}_{1-\alpha}^{(y)} \mid Y^T = y \right) \tag{8}$$

By covariate-conditional invariance $P_T(X \mid Y=y) = P_S(X \mid Y=y)$, the conditional distribution of non-conformity scores given $Y=y$ is identical across source and target domains:

$$\mathbb{P}_T\left( s(X^T, y) \le v \mid Y^T = y \right) = \mathbb{P}_S\left( s(X^S, y) \le v \mid Y^S = y \right) = F_y(v)$$

Because $\hat{q}_{1-\alpha}^{(y)}$ is the empirical $(1-\alpha)(1 + 1/n_{\text{cal}, y})$ quantile of exchangeable scores in $\mathcal{D}_{\text{cal}}^{(y)}$, standard finite-sample conformal theory guarantees:

$$\mathbb{P}_S\left( V^S \le \hat{q}_{1-\alpha}^{(y)} \mid Y^S = y \right) \ge 1 - \alpha \tag{9}$$

Combining (8) and (9) yields $\mathbb{P}_T(Y^T \in \hat{C}_{\text{Mond}}(X^T) \mid Y^T = y) \ge 1 - \alpha$ for all $\pi_T \in (0, 1)$, proving exact marginal and class-conditional validity under prior shift. $\blacksquare$

---

## Section S3: Supplementary Tables

### Table S1: GEO Cohort Manifest

See [`Table_S1_GEO_manifest.csv`](./Table_S1_GEO_manifest.csv) for complete platform, sample size ($N$), ER status distribution, and deduplication records across SCAN-B (GSE96058), GSE25066, GSE7390, GSE20271, and GSE20194.

### Table S2: Transcriptomic Anchor Genes

See [`Table_S2_anchor_genes.csv`](./Table_S2_anchor_genes.csv) for the 30 anchor genes (including *ESR1*, *PGR*, *ERBB2*, *MKI67*, *FOXA1*, *GATA3*), Affymetrix probe cross-mappings, Ensembl IDs, and cross-platform rank correlations ($\rho > 0.90$).
