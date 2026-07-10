"""
Map GSE33000 series matrix probes to gene symbols using GPL4372.annot,
keep only Huntington's disease and non-demented (control) samples,
collapse multi-probe genes by mean, write datasets/GSE30000.csv
"""

import csv

SERIES_MATRIX = "datasets/raw_txt/GSE33000_series_matrix.txt"
ANNOT_FILE = "datasets/gene_mappers/GPL4372.annot"
OUT_FILE = "datasets/GSE30000.csv"


def load_probe_to_gene(annot_path):
    probe2gene = {}
    in_table = False
    with open(annot_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                gene_idx = header.index("Gene symbol")
                continue
            if not in_table:
                continue
            if line.startswith("!platform_table_end"):
                break
            row = line.rstrip("\n").split("\t")
            if len(row) <= gene_idx:
                continue
            probe_id = row[0]
            gene = row[gene_idx].strip()
            if gene:
                probe2gene[probe_id] = gene
    return probe2gene


def find_hd_control_columns(series_path):
    """Scan characteristics_ch2 (disease status) row, return list of
    (col_index, label) for HD and non-demented samples."""
    with open(series_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_characteristics_ch2") and "disease status" in line:
                fields = line.rstrip("\n").split("\t")[1:]  # drop the tag
                fields = [x.strip('"') for x in fields]
                if any("Huntington" in x for x in fields):
                    keep = []
                    for i, val in enumerate(fields):
                        if "Huntington's disease" in val:
                            keep.append((i, "HD"))
                        elif "non-demented" in val:
                            keep.append((i, "control"))
                    return keep
    raise RuntimeError("disease status row with Huntington's disease not found")


def main():
    probe2gene = load_probe_to_gene(ANNOT_FILE)
    keep_cols = find_hd_control_columns(SERIES_MATRIX)
    keep_idx = [i for i, _ in keep_cols]
    labels = [lab for _, lab in keep_cols]

    # gene -> list of value-lists (one list per probe, aligned to keep_idx)
    gene_rows = {}

    with open(SERIES_MATRIX, encoding="utf-8", errors="replace") as f:
        in_table = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                sample_ids_all = [h.strip('"') for h in header[1:]]
                sample_ids = [sample_ids_all[i] for i in keep_idx]
                continue
            if not in_table:
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            row = line.rstrip("\n").split("\t")
            if len(row) < 2:
                continue
            probe_id = row[0].strip('"')
            gene = probe2gene.get(probe_id)
            if not gene:
                continue
            vals_all = row[1:]
            try:
                vals = [float(vals_all[i]) for i in keep_idx]
            except (ValueError, IndexError):
                continue
            gene_rows.setdefault(gene, []).append(vals)

    # collapse multi-probe genes by mean
    genes_sorted = sorted(gene_rows.keys())
    with open(OUT_FILE, "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["gene"] + sample_ids)
        writer.writerow(["group"] + labels)
        for gene in genes_sorted:
            rows = gene_rows[gene]
            n_probes = len(rows)
            n_samples = len(rows[0])
            means = [
                sum(r[j] for r in rows) / n_probes
                for j in range(n_samples)
            ]
            writer.writerow([gene] + means)

    print(f"Wrote {OUT_FILE}: {len(genes_sorted)} genes, "
          f"{len(sample_ids)} samples "
          f"({labels.count('HD')} HD, {labels.count('control')} control)")


if __name__ == "__main__":
    main()