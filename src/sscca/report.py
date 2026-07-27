"""
sscca.report
============
Builds the ssCCA Excel report. Formatting rule (your spec): no fill colour and
no font colour anywhere -- structure is shown with thin cell borders only.

Sheets
------
1. Summary          general run summary + per-dataset config & coverage,
                    followed by the cross-dataset coverage details and the
                    redundancy flag.
2. <dataset>        one sheet per dataset: the metabolite assignment table.
3. Shared classes   class x dataset presence matrix (tick if assigned) with an
                    "In all datasets" column.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Border, Side, Font, Alignment
from openpyxl.utils import get_column_letter

_THIN = Side(style="thin", color="000000")
_BORDER = Border(left=_THIN, right=_THIN, top=_THIN, bottom=_THIN)
_BOLD = Font(bold=True)
_WRAP = Alignment(vertical="top", wrap_text=True)
_TICK = "✓"  # ✓


@dataclass
class DatasetSummary:
    name: str
    input_file: str
    chebi_id_source: str            # "pre-annotated" | "ChemEquivMapper"
    class_source: str               # "RefMet" | "ClassyFire" | "ChEBI DAG"
    assigned_depth_selection: str   # RefMet class / ClassyFire level / DAG min_depth
    imputation: str
    log2_transform: str             # "applied" | "Skipped"
    zscore_scope: str
    scoring_method: str
    input_metabolites: int = 0
    chebi_ids_present: int = 0
    metabolites_assigned: int = 0
    metabolites_unassigned: int = 0
    unique_classes: int = 0
    # metabolite assignment table
    assignments: Optional[pd.DataFrame] = None  # cols: Metabolite name, ChEBI ID,
    #                                             Assigned Chemical Class,
    #                                             Assigned Depth, Status
    stats: Optional[pd.DataFrame] = None         # per-class significance (this dataset)
    power: Optional[pd.DataFrame] = None         # optional per-class power diagnostics

    def _cov(self, n: int) -> str:
        tot = self.input_metabolites or (self.metabolites_assigned + self.metabolites_unassigned)
        pct = (100.0 * n / tot) if tot else 0.0
        return f"{n} ({pct:.1f}%)"


@dataclass
class ReportData:
    study_title: str
    class_source: str
    join_strategy: str
    redundancy_flag: str            # e.g. "flag (parent-child pairs flagged, not reassigned)"
    datasets: List[DatasetSummary]
    assigned_by: str = ""           # what classes were assigned from (name / ChEBI ID / structure)
    classes_in_all: int = 0
    metabolites_in_shared: int = 0
    shared_classes: Optional[pd.DataFrame] = None   # index=Class, cols=dataset ticks + "In all datasets"
    merged_stats: Optional[pd.DataFrame] = None     # merged class significance (loading companion)
    stat_note: str = ""
    extra_notes: List[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
def _put(ws, r, c, value, *, bold=False, border=True):
    cell = ws.cell(row=r, column=c, value=value)
    if bold:
        cell.font = _BOLD
    if border:
        cell.border = _BORDER
    cell.alignment = _WRAP
    return cell


def _autofit(ws, max_width=60):
    for col in ws.columns:
        length = 0
        letter = get_column_letter(col[0].column)
        for cell in col:
            if cell.value is not None:
                length = max(length, len(str(cell.value)))
        ws.column_dimensions[letter].width = min(max(12, length + 2), max_width)


def _summary_sheet(wb: Workbook, data: ReportData):
    ws = wb.active
    ws.title = "Summary"
    r = 1
    _put(ws, r, 1, "ssCCA run summary", bold=True, border=False); r += 1
    _put(ws, r, 1, data.study_title, border=False); r += 2

    # ---- General block ----
    general = [
        ("Chemical class source", data.class_source),
        ("Classes assigned from", data.assigned_by),
        ("Join strategy", data.join_strategy),
        ("Number of datasets", len(data.datasets)),
        ("Redundancy handling", data.redundancy_flag),
    ]
    for k, v in general:
        _put(ws, r, 1, k, bold=True)
        _put(ws, r, 2, v)
        r += 1
    r += 1

    # ---- Per-dataset block: rows = fields, one column per dataset ----
    _put(ws, r, 1, "Per-dataset configuration & coverage", bold=True, border=False); r += 1
    fields = [
        ("Input file", lambda d: d.input_file),
        ("ChEBI ID source", lambda d: d.chebi_id_source),
        ("Chemical class assignment", lambda d: d.class_source),
        ("Assigned depth selection", lambda d: d.assigned_depth_selection),
        ("Imputation", lambda d: d.imputation),
        ("Log2 transform", lambda d: d.log2_transform),
        ("Z-score scope", lambda d: d.zscore_scope),
        ("Scoring method", lambda d: d.scoring_method),
        ("Input metabolites", lambda d: d.input_metabolites),
        ("ChEBI IDs present", lambda d: d.chebi_ids_present),
        ("Metabolites assigned", lambda d: d._cov(d.metabolites_assigned)),
        ("Metabolites unassigned", lambda d: d._cov(d.metabolites_unassigned)),
        ("Unique classes", lambda d: d.unique_classes),
    ]
    header_row = r
    _put(ws, r, 1, "Field", bold=True)
    for j, d in enumerate(data.datasets):
        _put(ws, r, 2 + j, d.name, bold=True)
    r += 1
    for label, fn in fields:
        _put(ws, r, 1, label, bold=True)
        for j, d in enumerate(data.datasets):
            _put(ws, r, 2 + j, fn(d))
        r += 1
    r += 1

    # ---- Coverage details ----
    _put(ws, r, 1, "Coverage details", bold=True, border=False); r += 1
    cov = [
        ("Classes present in ALL datasets", data.classes_in_all),
        ("Metabolites classified into the shared classes", data.metabolites_in_shared),
    ]
    for k, v in cov:
        _put(ws, r, 1, k, bold=True)
        _put(ws, r, 2, v)
        r += 1
    for note in data.extra_notes:
        r += 1
        _put(ws, r, 1, note, border=False)

    _autofit(ws)


def _write_df(ws, start_row, df, title=None):
    """Write an optional bold title, a bold header, then the rows -- all bordered
    (no fill colour). Returns the next free row."""
    r = start_row
    if title:
        _put(ws, r, 1, title, bold=True, border=False); r += 1
    if df is None or len(df) == 0:
        _put(ws, r, 1, "(none)", border=False); return r + 2
    cols = list(df.columns)
    for j, c in enumerate(cols, start=1):
        _put(ws, r, j, c, bold=True)
    r += 1
    for _, row in df.iterrows():
        for j, c in enumerate(cols, start=1):
            _put(ws, r, j, row[c])
        r += 1
    return r + 1


def _merged_stats_sheet(wb: Workbook, data: ReportData):
    ws = wb.create_sheet(title="Class statistics")
    r = 1
    if data.stat_note:
        _put(ws, r, 1, data.stat_note, border=False); r += 2
    _write_df(ws, r, data.merged_stats,
              title="Merged cohort - class significance (companion to your loading plot)")
    _autofit(ws)


def _dataset_sheets(wb: Workbook, data: ReportData):
    for d in data.datasets:
        ws = wb.create_sheet(title=(d.name[:31] or "dataset"))
        r = _write_df(ws, 1, d.assignments, title=f"{d.name} - metabolite assignments")
        if d.stats is not None and len(d.stats):
            _write_df(ws, r + 1, d.stats, title="Class statistics (this dataset)")
        _autofit(ws)


def _power_sheets(wb: Workbook, data: ReportData):
    for d in data.datasets:
        if d.power is not None and len(d.power):
            ws = wb.create_sheet(title=(f"{d.name[:23]} power"))
            _write_df(ws, 1, d.power, title=f"{d.name} - power diagnostics")
            _autofit(ws)


def _shared_sheet(wb: Workbook, data: ReportData):
    ws = wb.create_sheet(title="Shared classes")
    sc = data.shared_classes
    if sc is None or len(sc) == 0:
        _put(ws, 1, 1, "Class", bold=True)
        _put(ws, 2, 1, "(no shared classes)", border=False)
        _autofit(ws)
        return
    headers = ["Class"] + list(sc.columns)
    for j, h in enumerate(headers, start=1):
        _put(ws, 1, j, h, bold=True)
    for i, (cls, row) in enumerate(sc.iterrows(), start=2):
        _put(ws, i, 1, cls)
        for j, col in enumerate(sc.columns, start=2):
            _put(ws, i, j, row[col])
    _autofit(ws)


def build_report(path: str, data: ReportData) -> str:
    wb = Workbook()
    _summary_sheet(wb, data)
    if data.merged_stats is not None and len(data.merged_stats):
        _merged_stats_sheet(wb, data)
    _dataset_sheets(wb, data)
    _shared_sheet(wb, data)
    _power_sheets(wb, data)
    wb.save(path)
    return path


def shared_classes_table(per_dataset_vars: Dict[str, List[str]]) -> pd.DataFrame:
    """Build the class x dataset presence matrix with tick marks."""
    all_classes = sorted(set().union(*[set(v) for v in per_dataset_vars.values()]))
    names = list(per_dataset_vars.keys())
    rows = {}
    for cls in all_classes:
        present = {n: (_TICK if cls in set(per_dataset_vars[n]) else "") for n in names}
        present["In all datasets"] = "Yes" if all(cls in set(per_dataset_vars[n]) for n in names) else "No"
        rows[cls] = present
    df = pd.DataFrame.from_dict(rows, orient="index")
    df = df[names + ["In all datasets"]]
    return df
