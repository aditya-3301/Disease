#!/usr/bin/env python3
"""
GSE33000 HD vs Control extractor.
  Input:  datasets/raw_txt/GSE33000_series_matrix.txt
  Output: datasets/hd_full.csv        — 314 × 39280 probes + HD label
          datasets/hd_24probes.csv    — 314 × 32 probes (24 methylation genes) + HD label
  GPL:    datasets/gene_mappers/GPL4372.annot.gz  (auto-downloaded)
"""

import os, gzip, urllib.request
import numpy as np
import pandas as pd

# ── Hardcoded paths ───────────────────────────────────────────────────────────
BASE      = os.path.dirname(os.path.abspath(__file__))
MATRIX    = os.path.join(BASE, "datasets", "raw_txt", "GSE33000_series_matrix.txt")
GPL_FILE  = os.path.join(BASE, "datasets", "gene_mappers", "GPL4372.annot.gz")
GPL_URL   = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL4nnn/GPL4372/annot/GPL4372.annot.gz"
OUT_FULL  = os.path.join(BASE, "datasets", "hd_full.csv")
OUT_24    = os.path.join(BASE, "datasets", "hd_24probes.csv")

os.makedirs(os.path.dirname(GPL_FILE), exist_ok=True)

# Exact 24 methylation DEG genes from Tan et al. 2024 (PMC11719101)
# Same gene set used in AD pipeline — m6A/m5C/m1A regulators
METHYLATION_GENES = {
    "ALKBH1", "ALKBH3", "ALKBH5",
    "DNMT1", "DNMT3A", "DNMT3B",
    "FMR1",
    "IGF2BP1", "IGF2BP2", "IGF2BP3",
    "LRPPRC", "METTL3",
    "NSUN3", "NSUN5",
    "RBM15", "RBM15B", "RBMX",
    "WTAP", "YBX1",
    "YTHDC1", "YTHDC2",
    "YTHDF1", "YTHDF2", "YTHDF3",
}

# ── Parse series matrix ───────────────────────────────────────────────────────
def parse_matrix():
    print("Parsing GSE33000_series_matrix.txt ...")
    sample_ids, disease_row, in_table, table_rows = [], {}, False, []

    with open(MATRIX, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [v.strip('"') for v in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch2") and "disease status:" in line:
                vals = [v.strip('"') for v in line.split("\t")[1:]]
                for sid, val in zip(sample_ids, vals):
                    disease_row[sid] = val.lower()
            elif line == "!series_matrix_table_begin":
                in_table = True
            elif line == "!series_matrix_table_end":
                break
            elif in_table:
                table_rows.append(line.split("\t"))

    header    = [v.strip('"') for v in table_rows[0]]
    probe_ids = [r[0].strip('"') for r in table_rows[1:]]
    values    = np.array(
        [[float(v) if v.strip() else np.nan for v in r[1:]] for r in table_rows[1:]],
        dtype=np.float32
    )
    expr = pd.DataFrame(values, index=probe_ids, columns=header[1:])
    print(f"  Expression: {expr.shape[0]} probes × {expr.shape[1]} samples")

    meta = pd.DataFrame({"disease_raw": disease_row})
    print(f"  Disease labels: {meta['disease_raw'].unique().tolist()}")
    return expr, meta

# ── Label: HD=1, control=0, drop AD ──────────────────────────────────────────
def assign_labels(meta):
    def lbl(v):
        if "huntington" in v: return 1
        if "non-demented" in v or "control" in v: return 0
        return None
    meta = meta.copy()
    meta["HD"] = meta["disease_raw"].map(lbl)
    kept = meta.dropna(subset=["HD"]).copy()
    kept["HD"] = kept["HD"].astype(int)
    print(f"  HD={( kept['HD']==1).sum()}  Control={(kept['HD']==0).sum()}  "
          f"Dropped(AD)={len(meta)-len(kept)}")
    return kept

# ── GPL4372 → probe→gene map ──────────────────────────────────────────────────
def load_gpl():
    if not os.path.exists(GPL_FILE):
        print("Downloading GPL4372 annotation ...")
        urllib.request.urlretrieve(GPL_URL, GPL_FILE)
        print("  Done.")

    rows, headers, started = [], [], False
    with gzip.open(GPL_FILE, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(("#", "^", "!")): continue
            parts = line.rstrip("\n").split("\t")
            if not started: headers = parts; started = True; continue
            if parts: rows.append(parts)

    df = pd.DataFrame(rows, columns=headers)
    sym_col = next(c for c in df.columns if "gene symbol" in c.lower())
    print(f"  GPL gene column: '{sym_col}'")

    p2g = {}
    for _, row in df.iterrows():
        sym = str(row[sym_col]).split("///")[0].split(",")[0].strip()
        p2g[str(row["ID"]).strip()] = sym
    return p2g, sym_col

# ── Build CSVs ────────────────────────────────────────────────────────────────
def save_full(expr, labels):
    keep = [c for c in expr.columns if c in labels.index]
    df = expr[keep].T.copy()
    df.insert(0, "HD", labels)
    df.index.name = "sample_id"
    df.to_csv(OUT_FULL)
    print(f"Saved: {OUT_FULL}  {df.shape}")

def save_24(expr, labels, p2g):
    keep = [c for c in expr.columns if c in labels.index]
    sub  = expr[keep]

    # All probes matching our 24 genes (keep all, not just best-var)
    target = [p for p, g in p2g.items() if g in METHYLATION_GENES and p in sub.index]

    missing = METHYLATION_GENES - {p2g[p] for p in target}
    if missing:
        print(f"  WARNING: genes not found on GPL4372: {sorted(missing)}")

    df = sub.loc[target].T.copy()
    df.columns = [f"{p2g[p]}|{p}" for p in target]
    df.insert(0, "HD", labels)
    df.index.name = "sample_id"
    df.to_csv(OUT_24)
    print(f"Saved: {OUT_24}  {df.shape}")
    print(f"  Genes found ({len(METHYLATION_GENES - missing)}/24): "
          f"{sorted(p2g[p] for p in target)}")

# ── Main ──────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    expr, meta = parse_matrix()
    labeled    = assign_labels(meta)
    labels     = labeled["HD"]

    save_full(expr, labels)
    p2g, _ = load_gpl()
    save_24(expr, labels, p2g)

    print("\nDone.")