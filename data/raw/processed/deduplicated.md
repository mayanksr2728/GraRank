## Data and Theoretical Framework

### Theoretical Foundations and Problem Setup

Consider a source calibration domain $\mathcal{D}_S = (X^S, Y^S) \sim P_S$ and a target transfer domain $\mathcal{D}_T = (X^T, Y^T) \sim P_T$, where $X \in \mathbb{R}^p$ represents transcriptomic gene expression profiles and $Y \in \{0, 1\}$ denotes binary phenotype (Estrogen Receptor status: $\text{ER}^+ = 1$, $\text{ER}^- = 0$). We assume a covariate-conditional label shift setting where class-conditional feature distributions remain invariant across platforms ($P_S(X \mid Y) = P_T(X \mid Y)$), but class prevalence shifts from source $\pi_S = P_S(Y=1)$ to target $\pi_T = P_T(Y=1)$, defining the prevalence gap $\Delta \pi = \pi_S - \pi_T$. Let $\hat{P}(Y = y \mid X)$ denote a classifier trained on the source training set. For any sample $(X, Y)$, we define the non-conformity score as $s(X, Y) = 1 - \hat{P}(Y = Y \mid X)$. Standard split conformal prediction (SRC) computes a global threshold $\hat{q}_{1-\alpha}$ over the source calibration set $\mathcal{I}_{\text{cal}}$ ($n_{\text{cal}} = |\mathcal{I}_{\text{cal}}|$) for a nominal coverage level $1-\alpha \in (0, 1)$:

$$\hat{q}_{1-\alpha} = \text{Quantile}\left( \frac{\lceil (n_{\text{cal}} + 1)(1 - \alpha) \rceil}{n_{\text{cal}}}; \, \{s(X_i, Y_i)\}_{i \in \mathcal{I}_{\text{cal}}} \right) \tag{1}$$

> **Theorem 1 (Prior Shift Coverage Deficit).**  
> Under covariate-conditional label shift with source prevalence $\pi_S$ and target prevalence $\pi_T$, let $\Delta \pi = \pi_S - \pi_T$. The empirical target coverage of the standard split conformal prediction set $\hat{C}_{\text{SRC}}(X^T) = \{y \in \{0,1\} : s(X^T, y) \le \hat{q}_{1-\alpha}\}$ degrades deterministically according to:
>
> $$\text{Cov}_T(\hat{q}_{1-\alpha}) = (1 - \alpha) - \Delta \pi \cdot \left[ F_1(\hat{q}_{1-\alpha}) - F_0(\hat{q}_{1-\alpha}) \right] + \mathcal{O}_P\left( \frac{1}{\sqrt{n_{\text{cal}}}} \right) \tag{2}$$
>
> where $F_y(v) = P_S(s(X, Y) \le v \mid Y = y)$ represents the class-conditional cumulative distribution function (CDF) of non-conformity scores evaluated on the calibration cohort.

> **Theorem 2 (Class-Conditional Mondrian Guarantee).**  
> Let $\hat{q}_{1-\alpha}^{(y)}$ denote class-stratified conformal quantiles computed independently on calibration subsets $\mathcal{I}_{\text{cal}}^{(y)} = \{i \in \mathcal{I}_{\text{cal}} : Y_i = y\}$. The Mondrian conformal prediction set $\hat{C}_{\text{Mond}}(X^T) = \{y \in \{0,1\} : s(X^T, y) \le \hat{q}_{1-\alpha}^{(y)}\}$ restores exact class-conditional validity on the target domain:
>
> $$\mathbb{P}_T\left( Y^T \in \hat{C}_{\text{Mond}}(X^T) \;\middle|\; Y^T = y \right) \ge 1 - \alpha \quad \forall y \in \{0, 1\} \tag{3}$$
>
> holding finite-sample validity independently of prior shift $\Delta \pi$.

---

### Cross-Platform Transcriptomic Datasets

To benchmark coverage collapse and restoration, we compiled a multi-cohort transcriptomic dataset spanning RNA-seq and Affymetrix microarrays across $N = 1,975$ total clinical profiles:

1. **Source Calibration Domain ($\mathcal{D}_S$)**: SCAN-B (**GSE96058**), Illumina HiSeq 2500 RNA-seq ($N=1,000$, $\pi_S = 0.620$, $620\,\text{ER}^+, 380\,\text{ER}^-$).
2. **Primary Target Domain ($\mathcal{D}_{T1}$)**: MD Anderson Neoadjuvant Cohort (**GSE25066**), Affymetrix HG-U133A / Plus 2.0 ($N=508$, $\pi_{T1} = 0.650$).
3. **Validation Target Domain 2 ($\mathcal{D}_{T2}$)**: TRANSBIG Cohort (**GSE7390**), Affymetrix HG-U133A ($N=198$, $\pi_{T2} = 0.682$).
4. **Validation Target Domain 3 ($\mathcal{D}_{T3}$)**: MD Anderson Chemotherapy Cohort (**GSE20271**), Affymetrix HG-U133A ($N=178$, $\pi_{T3} = 0.551$).
5. **Validation Target Domain 4 ($\mathcal{D}_{T4}$)**: MD Anderson Pre-treatment Cohort (**GSE20194**), Affymetrix HG-U133A ($N=91$ clean samples, $\pi_{T4} = 0.582$).

Full cohort accession details, technology platforms, sample distributions, and prevalence metrics are cataloged in **Supplementary Table S1**.

---

### Transcriptomic Anchor Signature and Rank Mapping

To ensure platform-agnostic monotonic invariance, expression features $X_{i,j}$ are transformed to normalized sample ranks $R(X_{i,j}) = \text{rank}(X_{i,j}) / p \in (0, 1]$. We selected a $p=30$ transcriptomic anchor gene signature featuring core luminal markers (*ESR1*, *PGR*, *FOXA1*, *GATA3*), HER2 amplicon (*ERBB2*), proliferation markers (*MKI67*, *BIRC5*, *CCNB1*), and apoptotic regulators (*BCL2*, *BAG1*). All 30 anchor genes exhibit high cross-platform rank correlation ($\rho = 0.912\text{--}0.982$, **Supplementary Table S2**).

---

### Cross-Cohort Patient Deduplication and Quality Control

Cross-cohort centred-rank correlation analysis ($\rho > 0.95$) identified $N=187$ duplicate patient samples shared between GSE20194 and GSE25066. These 187 overlapping samples were removed from GSE20194 to eliminate data leakage across evaluation splits, yielding $N=91$ clean unique profiles ($53\,\text{ER}^+, 38\,\text{ER}^-$). The complete deduplication audit log is provided in **Supplementary Table S3**.
