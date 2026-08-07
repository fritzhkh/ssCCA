"""
test_pca.py - offline self-check for the ssCCA package.

Runs Stage 3 (scoring + significance test) and Stage 4 (merge + scaling) on a
deterministic fixture that carries an injected Case/Control signal in one class,
and checks the outputs are correct, stable, and internally consistent. No
network and no ChEBI OBO are needed.

    pytest tests/test_pca.py
    python tests/test_pca.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sscca import stage3_score, stage4_integration          # noqa: E402
from sscca.config import DatasetConfig, PipelineConfig  # noqa: E402
from sscca.dataflow import Dataset                     # noqa: E402

SEED = 20260710
CLASSES = ["Amino acids", "Fatty acids", "Sugars", "Sterols"]
SIGNAL_CLASS = "Fatty acids"       # elevated in the Case group across all datasets


def _dataset(name, seed, n=20):
    rng = np.random.default_rng(seed)
    samples = [f"{name}_{i}" for i in range(n)]
    diag = ["Case" if i < n // 2 else "Ctrl" for i in range(n)]
    names, rows, cls = [], [], {}
    for c in CLASSES:
        for k in range(3):
            m = f"{c[:2]}{k}_{name}"
            base = np.abs(rng.lognormal(9, 0.6, n))
            if c == SIGNAL_CLASS:
                base = base * np.where(np.array(diag) == "Case", 3.0, 1.0)
            names.append(m); rows.append(base); cls[m] = c
    ds = Dataset(name, samples, {"Diagnosis": diag},
                 pd.DataFrame(rows, index=names, columns=samples))
    ds.chemical_class = cls
    return ds


def _config():
    return PipelineConfig(
        datasets=[DatasetConfig(name=n, path="x") for n in ("DS1", "DS2", "DS3")],
        class_source="chebi_dag", scoring_method="svd", zscore_scope="per_class",
        stat_test="mwu", q_threshold=0.05, primary_factor="Diagnosis").validate()


def _run():
    cfg = _config()
    datasets = {"DS1": _dataset("DS1", SEED + 1),
                "DS2": _dataset("DS2", SEED + 2),
                "DS3": _dataset("DS3", SEED + 3)}
    scored = stage3_score.run(datasets, cfg)
    mr = stage4_integration.run(scored, cfg)
    stats = stage3_score.integrated_class_statistics(
        mr.matrix, mr.metadata, cfg, {n: s.stats for n, s in scored.items()})
    return scored, mr, stats


def test_matrix_is_autoscaled():
    _, mr, _ = _run()
    X = mr.matrix.values.T
    assert np.allclose(X.mean(0), 0, atol=1e-6)
    sd = X.std(0, ddof=0)
    assert np.allclose(sd[sd > 1e-9], 1.0, atol=1e-6)


def test_deterministic():
    a = _run()[1].matrix
    b = _run()[1].matrix.reindex(index=a.index, columns=a.columns)
    assert np.allclose(a.values, b.values, atol=1e-12)


def test_signal_detected():
    _, _, stats = _run()

    def _q(v):
        try:
            return float(v)
        except (ValueError, TypeError):
            return 1.0
    qmap = {r["Chemical class"]: _q(r["q (BH-FDR)"]) for _, r in stats.iterrows()}

    row = stats[stats["Chemical class"] == SIGNAL_CLASS].iloc[0]
    assert row["Significant"] == "Yes"
    assert row["Higher in"] == "Case"                       # matches the injected direction
    assert str(row["Reproducibility (sig in datasets)"]).startswith("3/")
    # the injected class is, by a wide margin, the most significant
    assert qmap[SIGNAL_CLASS] == min(qmap.values())
    assert qmap[SIGNAL_CLASS] < 1e-3


def test_loading_matches_stats():
    # The injected-signal class should be significant AND carry a high |PC1|
    # loading (scores are sign-anchored, so the signal class drives PC1).
    from sklearn.decomposition import PCA
    _, mr, stats = _run()
    pca = PCA(n_components=2).fit(mr.matrix.values.T)
    load = pd.Series(np.abs(pca.components_[0]), index=mr.matrix.index)
    top_classes = set(load.sort_values(ascending=False).head(2).index)
    assert SIGNAL_CLASS in top_classes, f"{SIGNAL_CLASS} not among top-2 loadings"
    sig = stats[stats["Chemical class"] == SIGNAL_CLASS].iloc[0]["Significant"]
    assert sig == "Yes", f"{SIGNAL_CLASS} should be significant"


def test_per_dataset_stats_present():
    scored, _, _ = _run()
    need = {"Chemical class", "p", "q (BH-FDR)", "Significant", "Higher in"}
    for _, sd in scored.items():
        assert sd.stats is not None and need.issubset(sd.stats.columns)


if __name__ == "__main__":
    test_matrix_is_autoscaled()
    test_deterministic()
    test_signal_detected()
    test_loading_matches_stats()
    test_per_dataset_stats_present()
    print("All self-checks passed.")
