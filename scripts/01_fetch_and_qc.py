import json
from pathlib import Path
import numpy as np
import pandas as pd

DATA_DIR = Path("data")
RESULTS_DIR = Path("results")
DATA_DIR.mkdir(exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)

EXPR_PATH = DATA_DIR / "expression.csv"
META_PATH = DATA_DIR / "metadata.csv"
CLEAN_EXPR_PATH = DATA_DIR / "clean_expression.csv"
CLEAN_META_PATH = DATA_DIR / "clean_metadata.csv"
QC_SUMMARY_PATH = RESULTS_DIR / "qc_summary.json"

def generate_demo_dataset(seed: int = 42):
    rng = np.random.default_rng(seed)
    up_genes = ["IL6", "TNF", "IL1B", "CXCL8", "CCL2", "NFKB1", "STAT1", "STAT3", "IFNG", "IRF7", "ISG15", "OAS1", "MX1", "JAK2", "ICAM1"]
    down_genes = ["PPARG", "ADIPOQ", "LEP", "SREBF1", "FASN", "ACACA", "SCD", "CPT1A", "PGC1A", "IRS1", "GLUT4", "AKT2"]
    bg_genes = [f"GENE_{i:03d}" for i in range(1, 74)]
    genes = up_genes + down_genes + bg_genes
    samples = [f"CTRL_{i}" for i in range(1, 6)] + [f"DIS_{i}" for i in range(1, 6)]
    conditions = ["Control"] * 5 + ["Disease"] * 5
    matrix = rng.normal(loc=7.0, scale=0.8, size=(len(genes), len(samples)))
    for i in range(len(up_genes)):
        matrix[i, 5:] += rng.uniform(1.8, 3.2)
    for i in range(len(up_genes), len(up_genes) + len(down_genes)):
        matrix[i, 5:] -= rng.uniform(1.5, 2.8)
    expr_df = pd.DataFrame(matrix, index=genes, columns=samples)
    expr_df.index.name = "gene_symbol"
    meta_df = pd.DataFrame({"sample_id": samples, "condition": conditions})
    expr_df.to_csv(EXPR_PATH)
    meta_df.to_csv(META_PATH, index=False)

def run_qc():
    if not EXPR_PATH.exists() or not META_PATH.exists():
        generate_demo_dataset()
    expr = pd.read_csv(EXPR_PATH, index_col=0)
    meta = pd.read_csv(META_PATH)
    raw_genes, raw_samples = expr.shape
    missing_values = int(expr.isna().sum().sum())
    dup_genes = int(expr.index.duplicated().sum())
    if dup_genes > 0:
        expr["_mean"] = expr.mean(axis=1)
        expr = expr.sort_values("_mean", ascending=False)
        expr = expr[~expr.index.duplicated(keep="first")].drop(columns=["_mean"])
    expr_clean = expr.dropna(axis=0)
    common_samples = [s for s in meta["sample_id"] if s in expr_clean.columns]
    meta_clean = meta[meta["sample_id"].isin(common_samples)].copy()
    expr_clean = expr_clean[common_samples]
    expr_clean.to_csv(CLEAN_EXPR_PATH)
    meta_clean.to_csv(CLEAN_META_PATH, index=False)
    qc_summary = {
        "raw_genes": raw_genes,
        "raw_samples": raw_samples,
        "clean_genes": int(expr_clean.shape[0]),
        "clean_samples": int(expr_clean.shape[1]),
        "missing_values_raw": missing_values,
        "missing_values_clean": int(expr_clean.isna().sum().sum()),
        "duplicate_genes_removed": dup_genes,
        "condition_counts": meta_clean["condition"].value_counts().to_dict(),
    }
    QC_SUMMARY_PATH.write_text(json.dumps(qc_summary, indent=2), encoding="utf-8")
    print("[INFO] QC Summary:", json.dumps(qc_summary, indent=2))

if __name__ == "__main__":
    run_qc()
