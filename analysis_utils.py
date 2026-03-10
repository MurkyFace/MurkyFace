from io import StringIO
from typing import Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo, SeqIO
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from scipy.stats import pearsonr, spearmanr


def compute_gene_correlation(
    expr_df: pd.DataFrame, target_df: pd.DataFrame, method: str = "pearson"
) -> pd.DataFrame:
    merged = expr_df.T.merge(target_df, left_index=True, right_on="sample", how="inner")
    y = merged["value"].to_numpy()

    results = []
    for gene in expr_df.index:
        x = merged[gene].to_numpy()
        if method == "spearman":
            corr, pvalue = spearmanr(x, y)
        else:
            corr, pvalue = pearsonr(x, y)
        results.append((gene, corr, pvalue))

    out = pd.DataFrame(results, columns=["gene", "correlation", "pvalue"])
    return out.sort_values("correlation", ascending=False)


def plot_corr_scatter(expr_df: pd.DataFrame, target_df: pd.DataFrame, gene: str):
    merged = expr_df.T.merge(target_df, left_index=True, right_on="sample", how="inner")
    fig, ax = plt.subplots(figsize=(6, 4))
    sns.regplot(x=merged[gene], y=merged["value"], ax=ax)
    ax.set_xlabel(f"{gene} expression")
    ax.set_ylabel("target value")
    ax.set_title(f"Correlation scatter: {gene}")
    return fig


def plot_heatmap(expr_df: pd.DataFrame, top_n: int = 30):
    subset = expr_df.iloc[:top_n, :]
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.heatmap(subset, cmap="viridis", ax=ax)
    ax.set_title(f"Expression heatmap (top {top_n} genes)")
    return fig


def build_phylo_tree_from_fasta(fasta_text: str):
    records = list(SeqIO.parse(StringIO(fasta_text), "fasta"))
    if len(records) < 3:
        raise ValueError("至少需要 3 条序列才能构建系统发育树。")

    seq_len = len(records[0].seq)
    if not all(len(r.seq) == seq_len for r in records):
        raise ValueError("当前示例要求所有输入序列长度一致（请先完成对齐）。")

    alignment = MultipleSeqAlignment(records)
    calculator = DistanceCalculator("identity")
    dm = calculator.get_distance(alignment)

    constructor = DistanceTreeConstructor()
    tree = constructor.nj(dm)

    fig = plt.figure(figsize=(10, 6))
    ax = fig.add_subplot(1, 1, 1)
    Phylo.draw(tree, do_show=False, axes=ax)
    ax.set_title("Phylogenetic Tree (NJ, identity distance)")
    return fig
