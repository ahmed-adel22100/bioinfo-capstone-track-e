from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import gseapy as gp

DATA_DIR = Path("data")
RESULTS_DIR = Path("results")
RESULTS_DIR.mkdir(exist_ok=True)

def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = np.empty(n, dtype=float)
    min_so_far = 1.0
    for i in range(n - 1, -1, -1):
        val = (ranked[i] * n) / (i + 1)
        min_so_far = min(min_so_far, val)
        adj[order[i]] = min_so_far
    return adj

def main():
    expr = pd.read_csv(DATA_DIR / "clean_expression.csv", index_col=0)
    meta = pd.read_csv(DATA_DIR / "clean_metadata.csv")
    ctrl = meta.loc[meta["condition"] == "Control", "sample_id"].tolist()
    dis = meta.loc[meta["condition"] == "Disease", "sample_id"].tolist()
    rows = []
    for gene, row in expr.iterrows():
        c_vals = row[ctrl].astype(float).values
        d_vals = row[dis].astype(float).values
        log2fc = float(np.mean(d_vals) - np.mean(c_vals))
        t_stat, p_val = stats.ttest_ind(d_vals, c_vals, equal_var=False)
        rows.append({"gene_symbol": gene, "log2FC": log2fc, "t_stat": float(t_stat), "p_value": float(p_val)})
    de_df = pd.DataFrame(rows)
    de_df["fdr"] = benjamini_hochberg(de_df["p_value"].values)
    de_df["regulation"] = np.where((de_df["fdr"] < 0.05) & (de_df["log2FC"] >= 1.0), "Up",
                            np.where((de_df["fdr"] < 0.05) & (de_df["log2FC"] <= -1.0), "Down", "NS"))
    de_df = de_df.sort_values("fdr")
    de_df.to_csv(RESULTS_DIR / "differential_expression.csv", index=False)

    sig_genes = de_df.loc[de_df["regulation"].isin(["Up", "Down"]), "gene_symbol"].tolist()
    gene_sets = {
        "Inflammatory_Cytokine_Signaling": ["IL6", "TNF", "IL1B", "CXCL8", "CCL2", "NFKB1", "ICAM1"],
        "Interferon_JAK_STAT_Pathway": ["STAT1", "STAT3", "IFNG", "IRF7", "ISG15", "OAS1", "MX1", "JAK2"],
        "Lipid_Metabolism_PPAR": ["PPARG", "ADIPOQ", "LEP", "SREBF1", "FASN", "ACACA", "SCD", "CPT1A"],
        "Unrelated_Background_Set": ["GENE_001", "GENE_002", "GENE_003", "GENE_004", "GENE_005"],
    }
    enr = gp.enrich(gene_list=sig_genes, gene_sets=gene_sets, background=de_df["gene_symbol"].tolist(), outdir=None, cutoff=1.0)
    enr.results.sort_values("Adjusted P-value").to_csv(RESULTS_DIR / "enrichment_results.csv", index=False)
    print("[INFO] DE & Enrichment done.")

if __name__ == "__main__":
    main()
