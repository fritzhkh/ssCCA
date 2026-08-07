"""
Shared dataflow objects.

Data moves between stages in memory as two small tables:

  Dataset        metabolite-level data (name, intensities, sample metadata,
                 and the ChEBI ID / chemical class once assigned).
  ScoredDataset  class-level data (one score per chemical class per sample).

A dataset is read once from a CSV into a Dataset; from then on stages hand each
other these objects directly. Only the final integrated matrix and the report are
written back to disk.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import csv
import numpy as np
import pandas as pd

_CHEBI_HEADERS = {"chebi_id", "chebi", "chebiid"}
_REFMET_HEADERS = {"refmet_name", "refmet"}


@dataclass
class Dataset:
    """Metabolite-level data for one dataset."""
    name: str
    samples: List[str]                                  # sample IDs
    metadata: Dict[str, List[str]]                      # factor -> value per sample
    intensities: pd.DataFrame                           # rows = metabolites, cols = samples
    refmet_name: Dict[str, str] = field(default_factory=dict)     # metabolite -> RefMet name
    chebi_id: Dict[str, str] = field(default_factory=dict)        # metabolite -> ChEBI ID
    chemical_class: Dict[str, str] = field(default_factory=dict)  # metabolite -> chemical class
    # metabolite -> assigned ChEBI DAG depth (ChEBI DAG engine only; None otherwise)
    assigned_depth: Dict[str, Optional[float]] = field(default_factory=dict)

    @property
    def metabolites(self) -> List[str]:
        return list(self.intensities.index)


@dataclass
class ScoredDataset:
    """Class-level data for one dataset: one score per chemical class per sample."""
    name: str
    samples: List[str]
    metadata: Dict[str, List[str]]                      # factor -> value per sample
    scores: pd.DataFrame                                # rows = chemical classes, cols = samples
    stats: Optional[pd.DataFrame] = None                # per-class significance test (this dataset)
    power: Optional[pd.DataFrame] = None                # optional per-class power diagnostics


# ---------------------------------------------------------------------------
# Reading an input CSV into a Dataset
# ---------------------------------------------------------------------------
def _is_number(v) -> bool:
    if v is None or (isinstance(v, str) and v.strip() == ""):
        return True                                     # blank cells count as numeric-missing
    try:
        float(v)
        return True
    except (ValueError, TypeError):
        return False


def _to_float(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return np.nan


def looks_log2_transformed(intensities: pd.DataFrame) -> bool:
    """Heuristic: does this matrix already look log2-transformed?

    Raw metabolomics abundances span many orders of magnitude (maxima in the
    thousands to millions), whereas log2 values are compressed into a small range
    (a max under a few tens). We call a matrix already-log2 when its largest
    finite value is below a conservative cutoff, so that Stage 3 does not apply a
    second, damaging log2. The cutoff is deliberately generous: real log2 data
    rarely exceeds ~35 (2**35 is a huge raw intensity), and raw data almost
    always exceeds it.
    """
    vals = intensities.to_numpy(dtype=float)
    finite = vals[np.isfinite(vals)]
    if finite.size == 0:
        return False
    # Negative values only occur after centring/log; treat as already-transformed.
    if np.nanmin(finite) < 0:
        return True
    return float(np.nanmax(finite)) < 35.0


def read_dataset(path: str, name: str) -> Dataset:
    """Parse an input CSV into a Dataset.

    Column A holds the metabolite name. An optional second column may hold a
    RefMet name or a ChEBI ID (recognised from its header); otherwise the sample
    matrix starts at column B. A row is metadata when it carries no numeric
    values across the sample columns.
    """
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    if not rows or len(rows[0]) < 2:
        raise ValueError(f"{name}: need at least a name column and one data column.")

    header = [str(h).strip() for h in rows[0]]
    col_b = header[1].lower()
    has_refmet = col_b in _REFMET_HEADERS
    has_chebi = col_b in _CHEBI_HEADERS
    first_sample = 2 if (has_refmet or has_chebi) else 1
    # tolerate a legacy UpperClass_ChEBI column (unused; samples start after it)
    if has_chebi and len(header) > 2 and header[2].lower() in ("upperclass_chebi", "upperclass"):
        first_sample = 3
    samples = header[first_sample:]

    metadata: Dict[str, List[str]] = {}
    names: List[str] = []
    matrix: List[List[float]] = []
    refmet_name: Dict[str, str] = {}
    chebi_id: Dict[str, str] = {}

    for r in rows[1:]:
        if not r:
            continue
        label = str(r[0]).strip()
        sample_cells = r[first_sample:]
        if sum(1 for v in sample_cells if _is_number(v)) == 0:
            metadata[label] = [str(v).strip() for v in sample_cells]
            continue
        names.append(label)
        matrix.append([_to_float(v) for v in sample_cells])
        if has_refmet:
            refmet_name[label] = str(r[1]).strip()
        if has_chebi:
            chebi_id[label] = str(r[1]).strip()

    intensities = pd.DataFrame(matrix, index=names, columns=samples)
    return Dataset(name=name, samples=samples, metadata=metadata,
                   intensities=intensities, refmet_name=refmet_name, chebi_id=chebi_id)
