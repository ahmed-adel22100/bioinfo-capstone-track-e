from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

RESULTS_DIR = Path("results")

def main():
    de_df = pd.read_csv(RESULTS_DIR / "differential_expression.csv")
    enr_df = pd.read_csv(RESULTS_DIR / "enrichment_results.csv")

    df = de_df.copy()
    df["neg_log10_fdr"] = -np.log10(df["fdr"].clip(lower=1e-300))
    plt.figure(figsize=(8, 6))
    sns.scatterplot(data=df, x="log2FC", y="neg_log10_fdr", hue="regulation",
                    palette={"Up": "#d62728", "Down": "#1f77b4", "NS": "#999999"}, alpha=0.85)
    plt.axvline(1.0, linestyle="--", color="black", linewidth=0.8)
    plt.axvline(-1.0, linestyle="--", color="black", linewidth=0.8)
    plt.axhline(-np.log10(0.05), linestyle="--", color="black", linewidth=0.8)
    plt.title("Volcano Plot: Disease vs Control")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "volcano_plot.png", dpi=150)
    plt.close()

    edf = enr_df.copy()
    edf["neg_log10_adj"] = -np.log10(edf["Adjusted P-value"].clip(lower=1e-300))
    edf = edf.sort_values("neg_log10_adj", ascending=True)
    plt.figure(figsize=(9, 5))
    plt.barh(edf["Term"], edf["neg_log10_adj"], color="#2ca02c")
    plt.axvline(-np.log10(0.05), linestyle="--", color="red", linewidth=0.9)
    plt.title("Enriched Pathways (gseapy)")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "enrichment_barplot.png", dpi=150)
    plt.close()
    print("[INFO] Figures saved.")

if __name__ == "__main__":
    main()
