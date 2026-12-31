import json
from pathlib import Path
import pandas as pd

RESULTS_DIR = Path("results")

def test_qc_integrity():
    qc = json.loads((RESULTS_DIR / "qc_summary.json").read_text(encoding="utf-8"))
    assert qc["missing_values_clean"] == 0
    assert qc["clean_samples"] >= 2
    assert qc["clean_genes"] >= 10

def test_reproducible_de_and_enrichment():
    de_df = pd.read_csv(RESULTS_DIR / "differential_expression.csv")
    enr_df = pd.read_csv(RESULTS_DIR / "enrichment_results.csv")
    il6 = de_df.loc[de_df["gene_symbol"] == "IL6"]
    assert not il6.empty and il6["regulation"].values[0] == "Up"
    sig = enr_df.loc[enr_df["Adjusted P-value"] < 0.05, "Term"].tolist()
    assert "Inflammatory_Cytokine_Signaling" in sig
