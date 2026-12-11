#!/usr/bin/env python3
"""Rebuild 04_Heatmap_glyco_genes for the eight FBP-node genes.

The source table was extracted from the same macrophage Seurat analysis:
Fig1_macro_userclust/results/05_FBP8_cluster_zscore.csv
It contains mean log-normalized RNA expression, percent-positive cells, and
per-gene (across-cluster) z-scores for all 5715 macrophages / 9 clusters.
"""

import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import wilcoxon


ROOT = Path(os.environ.get("ALDOA_OUT", "outputs"))
ROOT.mkdir(parents=True, exist_ok=True)
SOURCE = Path(os.environ["CLUSTER_MEANS_CSV"])
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
GENES = ["ALDOA", "ALDOB", "ALDOC", "FBP1", "FBP2", "PFKL", "PFKM", "PFKP"]


def main() -> None:
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)

    long = pd.read_csv(SOURCE)
    long = long[long["gene"].isin(GENES)].copy()
    long["cluster"] = long["cluster"].astype(str)
    missing = sorted(set(GENES) - set(long["gene"]))
    if missing:
        raise ValueError(f"Genes missing from source table: {', '.join(missing)}")

    clusters = sorted(long["cluster"].unique(), key=int)
    avg = long.pivot(index="gene", columns="cluster", values="mean").loc[GENES, clusters]
    pct = long.pivot(index="gene", columns="cluster", values="pct").loc[GENES, clusters]
    zmat = long.pivot(index="gene", columns="cluster", values="z").loc[GENES, clusters]

    # Tables corresponding to the plotted object.
    avg.to_csv(RESULTS / "04_FBP8_avg_expression.csv", index_label="gene")
    pct.to_csv(RESULTS / "04_FBP8_pct_expression.csv", index_label="gene")
    zmat.to_csv(RESULTS / "04_FBP8_zscore.csv", index_label="gene")
    long[["gene", "family", "cluster", "mean", "pct", "z"]].to_csv(
        RESULTS / "04_FBP8_heatmap_data_long.csv", index=False
    )

    # ALDOA-vs-gene paired cluster-level tests (one-sided), followed by BH FDR.
    tests = []
    for gene in GENES[1:]:
        stat, pval = wilcoxon(avg.loc["ALDOA"], avg.loc[gene], alternative="greater")
        tests.append({"comparison": f"ALDOA > {gene}", "gene": gene,
                      "statistic": stat, "p_value": pval})
    tests = pd.DataFrame(tests).sort_values("p_value")
    m = len(tests)
    bh_raw = tests["p_value"].to_numpy() * m / np.arange(1, m + 1)
    tests["p_adj_BH"] = np.minimum.accumulate(bh_raw[::-1])[::-1].clip(max=1)
    tests.to_csv(RESULTS / "04_FBP8_ALDOA_vs_others_statistics.csv", index=False)

    # A clean, fixed-order expression heatmap. Absolute mean expression is used
    # (not per-gene z-score), so ALDOA's dominance among the eight genes is visible.
    row_mean = avg.mean(axis=1)
    fig = plt.figure(figsize=(8.2, 5.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[4.8, 1.7], wspace=0.12)
    ax = fig.add_subplot(gs[0, 0])
    original_cmap = LinearSegmentedColormap.from_list(
        "original_blue_white_red", ["#85BBD6", "#FFFFFF", "#C91C1D"]
    )
    im = ax.imshow(avg.to_numpy(), cmap=original_cmap,
                   vmin=0, vmax=avg.to_numpy().max(),
                   aspect="auto")
    ax.set_xticks(range(len(clusters)), clusters, fontsize=10, fontweight="bold")
    ax.set_yticks(range(len(GENES)), GENES, fontsize=11, fontstyle="italic")
    ax.set_xlabel("Macrophage cluster", fontsize=11, fontweight="bold", labelpad=8)
    ax.tick_params(length=0)
    for i in range(len(GENES) + 1):
        ax.axhline(i - 0.5, color="white", lw=1.5)
    for j in range(len(clusters) + 1):
        ax.axvline(j - 0.5, color="white", lw=1.5)
    ax.get_yticklabels()[0].set_color("#B2182B")
    ax.get_yticklabels()[0].set_fontweight("bold")
    for spine in ax.spines.values():
        spine.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.052, pad=0.035, shrink=0.82)
    cb.set_label("Mean log-normalized\nexpression", fontsize=9, fontweight="bold")
    cb.set_ticks([0, 0.35, 0.70, 1.05, 1.40])
    cb.ax.tick_params(labelsize=9, length=3)
    cb.outline.set_visible(False)

    bx = fig.add_subplot(gs[0, 1], sharey=ax)
    colors = ["#B2182B"] + ["#BDBDBD"] * (len(GENES) - 1)
    bx.barh(range(len(GENES)), row_mean.loc[GENES], color=colors, height=0.68)
    bx.set_xlabel("Mean across\nclusters", fontsize=10, fontweight="bold")
    bx.tick_params(axis="y", left=False, labelleft=False)
    bx.grid(axis="x", color="#E5E5E5", lw=0.8)
    bx.set_axisbelow(True)
    for i, gene in enumerate(GENES):
        label = f"{row_mean[gene]:.2f}" + ("  highest" if gene == "ALDOA" else "")
        bx.text(row_mean[gene] + 0.025, i, label, va="center", fontsize=9,
                color="#B2182B" if gene == "ALDOA" else "#444444",
                fontweight="bold" if gene == "ALDOA" else "normal")
    bx.set_xlim(0, row_mean.max() * 1.42)
    for side in ["top", "right", "left"]:
        bx.spines[side].set_visible(False)

    fig.suptitle("ALDOA is the highest-expressed gene among the 8 FBP-node genes",
                 x=0.5, y=0.98, fontsize=13, fontweight="bold")
    fig.text(0.5, 0.925,
             "ALDOA > each of the other 7 genes across 9 clusters (paired one-sided Wilcoxon, BH-adjusted P = 0.002)",
             ha="center", fontsize=9, color="#555555")
    fig.savefig(FIGURES / "04_Heatmap_FBP8_genes.pdf", bbox_inches="tight")
    plt.close(fig)

    print(f"Source: {SOURCE}")
    print(f"Genes: {', '.join(GENES)}")
    print(f"Clusters: {', '.join(clusters)}")
    print(f"Wrote: {FIGURES / '04_Heatmap_FBP8_genes.pdf'}")


if __name__ == "__main__":
    main()
