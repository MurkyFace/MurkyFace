import argparse

import pandas as pd

from analysis_utils import compute_gene_correlation


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Compute gene-wise correlation with target variable")
    parser.add_argument("--expr", required=True, help="Expression matrix CSV (gene x sample)")
    parser.add_argument("--target", required=True, help="Target CSV with columns: sample,value")
    parser.add_argument("--method", choices=["pearson", "spearman"], default="pearson")
    parser.add_argument("--out", default="correlation.csv")
    args = parser.parse_args()

    expr = pd.read_csv(args.expr, index_col=0)
    target = pd.read_csv(args.target)

    result = compute_gene_correlation(expr, target, method=args.method)
    result.to_csv(args.out, index=False)
    print(f"Saved correlation result to {args.out}")
