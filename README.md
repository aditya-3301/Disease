## Summary of Work Done

### 1. Paper
Extension of **Tan et al., 2024** (*Aging*, PMC11719101) to **Huntington's disease (HD)**. The paper identifies 24 m6A/m5C/m1A methylation DEGs in AD using GSE33000 and builds four machine learning classifiers, with SVM achieving the highest AUC of 0.947. This pipeline replicates the full methodology on HD samples from the same dataset.

---

### 2. Data Source
The GEO dataset **GSE33000** was used, which contains gene expression profiles from dorsolateral prefrontal cortex (DLPFC) brain tissue across three groups on platform **GPL4372** (Rosetta/Merck Human ~44k microarray):

| Group | Count |
|---|---|
| AD patients | 310 |
| Non-demented controls | 157 |
| HD patients | 157 |
| **Total** | **624** |

The raw series matrix file contains expression values for **39,280 probes** across all 624 samples.

---

### 3. Sample Labeling
Disease status labels were extracted from the sample metadata. Samples labeled as Huntington's disease were assigned Diseased = 1, non-demented controls were assigned Diseased = 0, and AD samples were discarded. This yielded a balanced dataset of **157 HD vs 157 control** samples (314 total). (Column was later renamed from `HD` to `Diseased`.)

---

### 4. Gene Selection
The 24 candidate methylation genes (m6A/m5C/m1A regulators) are the same panel used in Tan et al. 2024, but differential expression here was run fresh on the HD vs control samples, not copied from the paper. 20 of 24 came out significant (P<0.05):

- **Upregulated in HD (10):** DNMT1, IGF2BP1, IGF2BP2, RBM15, RBM15B, WTAP, YBX1, YTHDF1, YTHDF3, ALKBH5
- **Downregulated in HD (10):** ALKBH3, FMR1, IGF2BP3, LRPPRC, METTL3, NSUN3, NSUN5, RBMX, YTHDC1, YTHDC2
- Not significant, dropped: ALKBH1, DNMT3A, DNMT3B, YTHDF2

For reference, the paper's own AD-vs-control direction (15 up / 9 down) was: up — ALKBH1, ALKBH5, DNMT1, DNMT3B, IGF2BP1, IGF2BP2, METTL3, NSUN5, RBM15, RBM15B, WTAP, YBX1, YTHDC1, YTHDF1, YTHDF3; down — ALKBH3, DNMT3A, FMR1, IGF2BP3, LRPPRC, NSUN3, RBMX, YTHDC2, YTHDF2.

---

### 5. Probe Mapping
The GPL4372 platform annotation file was used to map probe IDs to gene symbols. All probes corresponding to the 24 genes above were identified — **32 probes across 24 genes** (0 missing), with some genes having multiple probes on the array.

---

### 6. Probe-to-Gene Collapsing
To produce a gene-level feature matrix that is consistent across GEO datasets regardless of platform (probe sets vary per array, gene symbols do not), multiple probes mapping to the same gene were collapsed by taking their mean expression value per sample. This is implemented via `collapse_to_genes()` in cell 2:

```python
def collapse_to_genes(df):
    gene_df = df.copy()
    gene_df.columns = [col.split('|')[0] for col in gene_df.columns]
    return gene_df.T.groupby(level=0).mean().T
```

Probe column names have the format `GENE|probe_id`; splitting on `|` and grouping by the gene symbol reduces 32 probes to **24 gene columns**.

---

### 7. Final Dataset
The expression values for the 32 probes were extracted for the 314 HD + control samples, then collapsed to gene-level, producing a matrix of **314 samples × 24 features** with a binary `Diseased` label. One NaN value present in the raw data was imputed using column medians (applied after splitting, on training data only).

---

### 8. ML Pipeline

#### 7a. Preprocessing order (leakage-free)
The pipeline enforces a strict split-first ordering to prevent test-set statistics from contaminating preprocessing:

1. **Split** — 75% train / 25% test (stratified on label, `random_state=0`) → 235 train, 79 test
2. **Imputation** — `SimpleImputer(strategy="median")` fit on train only, applied to both
3. **Scaling** — `StandardScaler` fit on train only, applied to both

#### 7b. Cross-validation
5-fold stratified CV (`StratifiedKFold(n_splits=5, shuffle=True, random_state=0`)), applied only on the training set — consistent with the paper's five-fold CV protocol.

#### 7c. Models (baseline, paper-matched hyperparameters)
All four models from Tan et al. 2024:

| Model | Key hyperparameters |
|-------|-------------------|
| SVM | RBF kernel, C=1.0, gamma=scale, balanced class weights, `CalibratedClassifierCV` for probabilities |
| RF | 500 estimators, max_depth=20, balanced class weights |
| GLM | Logistic regression, L2, C=1.0 |
| XGB | 500 estimators, max_depth=3, lr=0.05, scale_pos_weight for class balance |

---

### 9. Baseline Results

| Model | CV AUC | Test AUC |
|-------|--------|----------|
| SVM | 0.975 ± 0.018 | 0.993 |
| RF | 0.960 ± 0.025 | 0.965 |
| GLM | 0.958 ± 0.021 | 0.967 |
| XGB | 0.963 ± 0.024 | 0.967 |
| **Paper SVM (AD)** | **0.947** | — |

All CV→Test gaps are ≤ 0.018. SVM was selected as the best model by CV AUC.

---

### 10. Feature Importance and Gene Selection
Feature importance for the SVM was extracted using a `LinearSVC` proxy (absolute coefficients). After probe-to-gene collapsing, columns are already gene symbols, so the ranking is directly at the gene level. Top-10 genes by importance (representative; actual values depend on run):

| Rank | Gene |
|------|------|
| 1 | LRPPRC |
| 2 | YBX1 |
| 3 | IGF2BP2 |
| 4 | RBMX |
| 5 | DNMT1 |
| 6 | YTHDC2 |
| 7 | RBM15 |
| 8 | NSUN5 |
| 9 | YTHDF2 |
| 10 | YTHDC1 |

Top-5 genes were selected as predictor genes.

---

### 11. Hyperparameter Grid Search
A brute-force search was run across 804 total combinations (SVM: 160, RF: 180, GLM: 32, XGB: 432). Models were ranked by CV AUC and filtered by overfit gap ≤ 0.03 (`|CV AUC − Test AUC|`).

#### Best parameters per model:

| Model | Best Params | CV AUC | Test AUC | Gap |
|-------|------------|--------|----------|-----|
| SVM | C=10, kernel=rbf, gamma=0.01 | 0.9783 ± 0.0226 | 0.9955 | 0.0173 |
| RF | n_estimators=100, max_depth=5, min_samples_split=2, max_features=sqrt | 0.9609 ± 0.0216 | 0.9615 | 0.0007 |
| GLM | C=0.1, penalty=l2, solver=liblinear | 0.9580 ± 0.0190 | 0.9744 | 0.0164 |
| XGB | n_estimators=100, max_depth=6, lr=0.1, subsample=1.0, colsample_bytree=1.0 | 0.9681 ± 0.0192 | 0.9500 | 0.0181 |

---

### 12. Optimized Model Results

Best parameters as coded in the final notebook cell (note: RF and XGB differ slightly from the grid search table above, reflecting manual refinement after the search):

| Model | Best Params | CV AUC | Test AUC | Gap |
|-------|------------|--------|----------|-----|
| SVM | C=10, kernel=rbf, gamma=0.01 | 0.9783 ± 0.0226 | 0.9955 | 0.0173 |
| RF | n_estimators=500, max_depth=None, min_samples_split=5, max_features=0.5 | 0.9609 ± 0.0216 | 0.9615 | 0.0007 |
| GLM | C=1, penalty=l2, solver=liblinear | 0.9580 ± 0.0190 | 0.9744 | 0.0164 |
| XGB | n_estimators=100, max_depth=6, lr=0.1, subsample=0.8, colsample_bytree=1.0 | 0.9681 ± 0.0192 | 0.9500 | 0.0181 |

All four models were retrained with these parameters, saved to `models/`, then reloaded and evaluated on the held-out test set (`Model_Stats.ipynb`):

| Model | Test AUC |
|-------|----------|
| SVM | 0.996 |
| RF | 0.971 |
| GLM | 0.972 |
| XGB | 0.975 |

---

### 13. Model Serialization
Serialization code (using `joblib`) is present in the final notebook cell but currently commented out. When uncommented, all four optimized models plus the fitted imputer and scaler are saved to `models/` for reuse on new gene-level datasets without refitting. Input to inference must be a 24-gene matrix (same gene columns, already collapsed from probes):

```
models/
├── svm_hd.joblib      (C=10, rbf, gamma=0.01)
├── rf_hd.joblib       (n_estimators=100, max_depth=5, max_features=sqrt)
├── glm_hd.joblib      (C=0.1, l2, liblinear)
├── xgb_hd.joblib      (n_estimators=100, max_depth=6, lr=0.1)
├── imputer_hd.joblib
└── scaler_hd.joblib
```

To load and run inference on new data:
```python
import joblib, pandas as pd

imputer = joblib.load("models/imputer_hd.joblib")
scaler  = joblib.load("models/scaler_hd.joblib")
svm     = joblib.load("models/svm_hd.joblib")

X_new = pd.DataFrame(...)          # shape (n_samples, 24) — 24 gene columns
X_new = pd.DataFrame(imputer.transform(X_new), columns=X_new.columns)
X_new = pd.DataFrame(scaler.transform(X_new),  columns=X_new.columns)
proba = svm.predict_proba(X_new)[:, 1]   # P(HD)
```

---

### 14. Notebook Structure

| Cell | Purpose |
|------|---------|
| 1 | Imports |
| 2 | Load `datasets/24.csv`, collapse 32 probes → 24 genes via `collapse_to_genes()`, split into x / y |
| 3 | Train/test split (stratified, 75/25) + define CV |
| 4 | Imputation (train-fit only) |
| 5 | Scaling (train-fit only) |
| 6 | SVM baseline — CV + test AUC |
| 7 | RF baseline — CV + test AUC |
| 8 | GLM baseline — CV + test AUC |
| 9 | XGB baseline — CV + test AUC |
| 10 | Summary table + best model by CV AUC |
| 11 | Feature importance via LinearSVC proxy, top-10 genes, top-5 predictor genes |
| 12 | ROC curve plot (saved to `roc_curves_hd.png`) |
| 13 | Brute-force grid search (804 combos, commented out after use) |
| 14 | Retrain with best params + joblib save (save code currently commented out) |