"""
Stage 4 - merge + output scaling
================================
Combines the per-dataset class scores into one chemical class x sample matrix
and applies the final scaling, giving the matrix that is written out as the
stacked CSV (rows = chemical classes, columns = samples, with a Dataset row and
harmonised label rows on top).

Reads : the class scores of each dataset.
Writes: one merged, scaled class x sample matrix.

See README.md for the fixed settings.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from typing import Dict, List

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler

from ..dataflow import ScoredDataset


def harmonise_label(value: str, label_map: Dict[str, str]) -> str:
    return label_map.get(str(value).strip(), str(value).strip())


def _scale(X: np.ndarray, mode: str) -> np.ndarray:
    """Scale each chemical class (column) across samples."""
    if mode == "autoscaling":
        return StandardScaler(with_std=True).fit_transform(X)   # mean 0, population std 1
    if mode == "meancentering":
        return StandardScaler(with_std=False).fit_transform(X)  # mean 0
    if mode == "none":
        return X.copy()
    raise ValueError("output_scaling must be 'autoscaling', 'meancentering' or 'none'")


@dataclass
class IntegrationResult:
    classes: List[str]                      # chemical classes kept after the join
    samples: List[str]
    dataset_per_sample: List[str]
    metadata: Dict[str, List[str]]          # factor -> value per sample (incl. Dataset)
    matrix: pd.DataFrame                    # classes x samples, after output scaling
    shared_classes: List[str]
    all_classes: List[str]
    classes_per_dataset: Dict[str, List[str]]
    join_strategy: str
    output_scaling: str


def integrate(scored: List[ScoredDataset], join_strategy: str = "inner",
          output_scaling: str = "autoscaling",
          label_map: Dict[str, str] = None) -> IntegrationResult:
    label_map = label_map or {}
    single = len(scored) == 1

    class_sets = [set(s.scores.index) for s in scored]
    shared = sorted(set.intersection(*class_sets))
    union = sorted(set.union(*class_sets))
    keep = shared if join_strategy == "inner" else union
    if join_strategy not in ("inner", "outer"):
        raise ValueError("join_strategy must be 'inner' or 'outer'")

    samples: List[str] = []
    dataset_per_sample: List[str] = []
    metadata: Dict[str, list] = {}
    blocks = []
    for s in scored:
        blocks.append(s.scores.reindex(keep))
        samples.extend(s.samples)
        dataset_per_sample.extend([s.name] * len(s.samples))
        for factor, values in s.metadata.items():
            metadata.setdefault(factor, [])
            metadata[factor].extend(harmonise_label(v, label_map) for v in values)

    if not single:
        metadata["Dataset"] = list(dataset_per_sample)

    # a factor absent from some datasets is padded so every list spans all samples
    for factor in metadata:
        short = len(samples) - len(metadata[factor])
        if short > 0:
            metadata[factor].extend(["N/A"] * short)

    merged = pd.concat(blocks, axis=1)
    # a class missing from a dataset is filled with that class's mean across samples
    if int(merged.isna().sum().sum()):
        row_mean = merged.mean(axis=1)
        for cls in merged.index:
            missing = merged.loc[cls].isna()
            if missing.any():
                merged.loc[cls, missing] = row_mean[cls]
    merged.columns = samples

    X = merged.values.T.astype(float)                 # samples x classes
    empty = np.all(np.isnan(X), axis=0)
    if empty.any():
        X = X[:, ~empty]
        keep = [c for c, e in zip(keep, empty) if not e]

    matrix = pd.DataFrame(_scale(X, output_scaling).T, index=keep, columns=samples)

    return IntegrationResult(
        classes=keep, samples=samples, dataset_per_sample=dataset_per_sample,
        metadata=metadata, matrix=matrix, shared_classes=shared, all_classes=union,
        classes_per_dataset={s.name: list(s.scores.index) for s in scored},
        join_strategy=join_strategy, output_scaling=output_scaling,
    )


def write_matrix_csv(result: IntegrationResult, out_path: str, primary_factor: str = "Diagnosis",
                     class_header: str = "Assigned_Chemical_Class") -> str:
    """Write the stacked CSV: header, Dataset row, label rows, then class rows."""
    md = result.metadata
    ordered = []
    if "Dataset" in md:
        ordered.append("Dataset")
    if primary_factor in md and primary_factor != "Dataset":
        ordered.append(primary_factor)
    ordered += [f for f in md if f not in ordered]

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([class_header] + list(result.samples))
        for factor in ordered:
            w.writerow([factor] + list(md[factor]))
        for cls in result.matrix.index:
            w.writerow([cls] + [f"{v:.10g}" for v in result.matrix.loc[cls].values])
    return out_path


def run(scored: Dict[str, ScoredDataset], config) -> IntegrationResult:
    """Merge the scored datasets into one matrix."""
    order = [d.name for d in config.datasets]
    ordered = [scored[n] for n in order if n in scored]
    return integrate(ordered, config.join_strategy, config.output_scaling, config.label_map)
