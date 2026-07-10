## Summary of Work Done

### 1. Paper
Replicated the ML pipeline from **Tan et al., 2024** (*Aging*, PMC11719101) — bioinformatics study identifying m6A/m5C/m1A RNA methylation genes dysregulated in Alzheimer's disease using GEO dataset GSE33000.

---

### 2. Data Extraction (`data_normalized.py`)
- Source file: `GSE33000_series_matrix.txt` (raw GEO Series Matrix)
- Parsed the expression table between `!series_matrix_table_begin` and `!series_matrix_table_end`
- Extracted **39,280 probes × 624 samples** matrix
- Saved as `GSE33000_expression_matrix.csv`

---

### 3. Label Extraction + Dataset Creation (inline script)
- Extracted sample IDs from `!Sample_geo_accession`
- Extracted disease labels from `!Sample_characteristics_ch2` → `disease status` field
- Label mapping: Alzheimer's = 1, Non-demented control = 0, Huntington's = dropped
- Result: **310 AD, 157 control, 157 HD (dropped)**
- Transposed matrix to samples × probes
- Saved as `GSE33000_AD_vs_control.csv` → **467 samples × 39,281 columns** (39,280 probes + 1 label)

---

### 4. Gene Annotation + Probe Filtering (`Gene_mapper.py`)
- Downloaded `GPL4372.annot` (Rosetta/Merck Human 44k array annotation)
- Parsed probe ID → gene symbol mapping
- Filtered to **24 methylation DEG genes** from the paper:
    - ALKBH1, ALKBH3, ALKBH5, DNMT1, DNMT3A, DNMT3B, FMR1, IGF2BP1, IGF2BP2, IGF2BP3, LRPPRC, METTL3, NSUN3, NSUN5, RBM15, RBM15B, RBMX, WTAP, YBX1, YTHDC1, YTHDC2, YTHDF1, YTHDF2, YTHDF3
- Found **32 probes** across all 24 genes (0 missing), some genes have multiple probes
- Saved as `GSE33000_methylation_24genes.csv` → **467 samples × 33 columns** (32 probes + 1 label)

---

### 5. ML Pipeline (`main.ipynb`)
Steps:
- ✅ Load `GSE33000_methylation_24genes.csv`
- ✅ Separate `x` (32 probes) and `y` (Diseased label)
- ✅ Impute NaNs with column median via `SimpleImputer` (3 NaNs in the raw data)
- ✅ Standardize features with `StandardScaler`
- ✅ Train/test split (75/25, stratified, `test_size=0.25`) → 350 train / 117 test samples
- ✅ SVM (RBF, `class_weight='balanced'`, `CalibratedClassifierCV`) evaluated via repeated 5×10-fold CV + held-out test set

**Results:**

| Metric | Value |
|---|---|
| CV AUC (repeated 5×10-fold, 50 folds, full 467 samples) | 0.933 |
| Test AUC (117-sample holdout) | — (run to obtain) |

- Benchmark: **SVM AUC = 0.947** (paper's best model)
- CV AUC is the trustworthy comparison number; repeated 5×10-fold (50 folds) is far more stable than a single 5-fold pass.

---

### Files on Disk
| File | Description |
|---|---|
| `GSE33000_series_matrix.txt` | Raw GEO download |
| `GSE33000_expression_matrix.csv` | Full expression matrix (39,280 probes) |
| `GSE33000_AD_vs_control.csv` | 467 samples, all probes, with labels |
| `GSE33000_methylation_24genes.csv` | 467 samples, 32 probes only, with labels |
| `GPL4372.annot` | Platform annotation file |
| `Gene_mapper.py` | Probe → gene mapping script |
| `main.ipynb` | ML pipeline notebook |