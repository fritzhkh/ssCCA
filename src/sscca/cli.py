"""
sscca.cli
=========
Command-line entry point. Installed as the ``sscca`` command.

  sscca run --config config.yaml    run the pipeline, write the CSV + report
  sscca pca --matrix merged.csv     quick PCA on a stacked CSV (convenience)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def _cmd_run(args) -> int:
    from .config import PipelineConfig
    from .pipeline import run
    cfg = PipelineConfig.from_yaml(args.config)
    result = run(cfg)
    print("\nssCCA finished.")
    print(f"  Stacked CSV : {result.stacked_csv}")
    print(f"  Report      : {result.report}")
    return 0


def _cmd_pca(args) -> int:
    import pandas as pd
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler

    raw = pd.read_csv(args.matrix, header=0, dtype=str)

    def _is_num_row(r):
        vals = r.iloc[1:]
        num = sum(1 for v in vals if _is_float(v))
        return num > 0 and num >= len(vals) - num

    data = raw[[_is_num_row(r) for _, r in raw.iterrows()]]
    X = data.iloc[:, 1:].astype(float).values.T   # samples x classes
    if args.autoscale:
        X = StandardScaler().fit_transform(X)
    pca = PCA(n_components=min(args.components, X.shape[0], X.shape[1]), random_state=42)
    scores = pca.fit_transform(X)
    ev = pca.explained_variance_ratio_ * 100
    print("Explained variance (%):", ", ".join(f"PC{i+1}={v:.2f}" for i, v in enumerate(ev)))
    out = Path(args.matrix).with_name(Path(args.matrix).stem + "_pca_scores.csv")
    pd.DataFrame(scores, index=data.columns[1:],
                 columns=[f"PC{i+1}" for i in range(scores.shape[1])]).to_csv(out)
    print(f"PC scores -> {out}")
    return 0


def _is_float(v) -> bool:
    try:
        float(v)
        return True
    except (ValueError, TypeError):
        return False


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="sscca", description="single-sample Chemical Class Analysis")
    sub = p.add_subparsers(dest="cmd", required=True)

    pr = sub.add_parser("run", help="run the pipeline from a YAML config")
    pr.add_argument("--config", required=True)
    pr.set_defaults(func=_cmd_run)

    pp = sub.add_parser("pca", help="quick PCA on a stacked CSV")
    pp.add_argument("--matrix", required=True)
    pp.add_argument("--components", type=int, default=10)
    pp.add_argument("--autoscale", action="store_true",
                    help="autoscale before PCA (off by default; the stacked CSV is already autoscaled)")
    pp.set_defaults(func=_cmd_pca)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
