"""
sscca.pipeline
==============
Threads the stages together in memory:

    read_dataset -> Stage 1 (only when ChEBI IDs must be looked up)
                 -> Stage 2 (the engine chosen by class_source)
                 -> Stage 3 (scoring)
                 -> Stage 4 (integrate datasets + output scaling)

and writes the two deliverables: the stacked class x sample CSV and the report.
No intermediate files are written between stages.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict

import logging

import pandas as pd

from . import (report as _report, stage1_annotate, stage2_chebi_dag,
               stage2_classyfire, stage2_refmet, stage3_score, stage4_integration)
from .config import PipelineConfig
from .dataflow import Dataset, ScoredDataset, looks_log2_transformed, read_dataset

_UNASSIGNED = {"unclassified", "", "-", "nan"}
_log = logging.getLogger(__name__)


def _resolve_skip_log2(config, datasets: Dict[str, Dataset]) -> Dict[str, bool]:
    """Decide, per dataset, whether Stage 3 should skip its log2 transform.

    An explicit ``skip_log2: true`` in the dataset config always skips. Otherwise,
    when the data already looks log2-transformed, we detect that and skip anyway,
    warning the user, so an already-log2 dataset is never log2-transformed twice.
    """
    resolved: Dict[str, bool] = {}
    for d in config.datasets:
        if d.skip_log2:
            resolved[d.name] = True                      # explicitly asked to skip
        elif looks_log2_transformed(datasets[d.name].intensities):
            resolved[d.name] = True
            _log.warning(
                "%s: values look already log2-transformed (max < 35); skipping "
                "log2 to avoid a double transform. Set 'skip_log2: true' in the "
                "config to make this explicit.", d.name)
        else:
            resolved[d.name] = False
    return resolved


@dataclass
class RunResult:
    stacked_csv: str
    report: str
    datasets: Dict[str, Dataset]
    scored: Dict[str, ScoredDataset]
    merge_result: object


# ===========================================================================
def run(config: PipelineConfig) -> RunResult:
    config.validate()

    datasets = {d.name: read_dataset(d.path, d.name) for d in config.datasets}

    # ---- decide the log2 transform per dataset (explicit or auto-detected) ----
    skip_log2_map = _resolve_skip_log2(config, datasets)

    # ---- Stage 1: look up ChEBI IDs only when the DAG needs them ----
    if config.class_source == "chebi_dag":
        need = {name: ds for name, ds in datasets.items()
                if _needs_annotation(config, name, ds)}
        if need:
            datasets.update(stage1_annotate.run(need, config))

    # ---- Stage 2: chemical class mapping ----
    engine = {"chebi_dag": stage2_chebi_dag,
              "refmet": stage2_refmet,
              "classyfire": stage2_classyfire}[config.class_source]
    datasets = engine.run(datasets, config)

    # Guard: if the engine assigned no classes at all, fail with a clear message
    # rather than a cryptic downstream error. The usual cause is a web lookup that
    # returned nothing (no internet, or the RefMet/ClassyFire/ChEBI service down).
    _assigned = sum(
        1 for ds in datasets.values()
        for cls in ds.chemical_class.values()
        if str(cls).strip() and str(cls).strip().lower() not in _UNASSIGNED)
    if _assigned == 0:
        raise RuntimeError(
            f"No metabolite was mapped to a chemical class by the '{config.class_source}' "
            "engine. This usually means the class lookup could not reach its web "
            "service (check your internet connection). RefMet and ClassyFire query "
            "Metabolomics Workbench / ClassyFire; the ChEBI DAG 'api' mode queries "
            "the EBI ChEBI API. Try again when online, or use "
            "chebi_ontology_source='obo' for an offline ChEBI run.")

    # single dataset, RefMet/ClassyFire: keep only classes with >= 2 metabolites
    if config.is_single and config.class_source in ("refmet", "classyfire"):
        _drop_small_classes(next(iter(datasets.values())),
                            config.min_class_size_single())

    # ---- Stage 3: scoring ----
    scored = stage3_score.run(datasets, config, skip_log2_map=skip_log2_map)

    # ---- Stage 4: integrate datasets + output scaling ----
    mr = stage4_integration.run(scored, config)

    # ---- integrated (loading-companion) class statistics ----
    merged_stats = stage3_score.integrated_class_statistics(
        mr.matrix, mr.metadata, config, {n: sd.stats for n, sd in scored.items()})

    # ---- outputs ----
    out = Path(config.output_dir); out.mkdir(parents=True, exist_ok=True)
    stacked_csv = str(out / "sscca_class_scores_integrated.csv")
    stage4_integration.write_matrix_csv(mr, stacked_csv, primary_factor=config.primary_factor)

    report_path = str(out / "sscca_report.xlsx")
    _report.build_report(report_path,
                         _build_report_data(config, datasets, scored, mr,
                                             merged_stats, skip_log2_map))

    return RunResult(stacked_csv=stacked_csv, report=report_path,
                     datasets=datasets, scored=scored, merge_result=mr)


# ===========================================================================
# Helpers
# ===========================================================================
def _needs_annotation(config, name, ds) -> bool:
    """Run Stage 1 when the DAG needs ChEBI IDs that aren't already present, or
    when the dataset explicitly asks for a name-based lookup (ChemEquivMapper or
    the online API)."""
    dcfg = next((d for d in config.datasets if d.name == name), None)
    if dcfg is not None and dcfg.chebi_id_source in ("chemequivmapper", "api"):
        return True
    has_ids = any(str(v).strip() for v in ds.chebi_id.values())
    return not has_ids


def _drop_small_classes(ds: Dataset, min_size: int) -> None:
    counts = defaultdict(int)
    for cls in ds.chemical_class.values():
        counts[cls] += 1
    ds.chemical_class = {m: (cls if counts[cls] >= min_size else "Unclassified")
                         for m, cls in ds.chemical_class.items()}


def _depth_label(config) -> str:
    if config.class_source == "chebi_dag":
        mode = config.effective_chebi_pipeline_mode()
        if mode == "dynamic":
            # chebi_depth is a FLOOR: metabolites keep their natural (deeper)
            # depth but are never assigned shallower than this.
            return f"per-metabolite depth (floor {config.chebi_depth})"
        return f"integer (class-grouping) mode, min class size {mode}"
    return {"refmet": f"RefMet {config.refmet_class_level}",
            "classyfire": f"ClassyFire {config.classyfire_class_level}"}[config.class_source]


def _source_label(config) -> str:
    return {"chebi_dag": "ChEBI DAG", "refmet": "RefMet",
            "classyfire": "ClassyFire"}[config.class_source]


def _chebi_id_source_label(config, dcfg) -> str:
    """What the 'ChEBI ID source' report row should say for this dataset.

    Only the ChEBI DAG engine uses ChEBI IDs. RefMet and ClassyFire assign a
    class from the metabolite name (or structure), so a ChEBI-ID source would be
    misleading; report it as not applicable instead.
    """
    if config.class_source != "chebi_dag":
        return "n/a (class mapped from the metabolite name, not a ChEBI ID)"
    return {"pre-annotated": "pre-annotated (from the input file)",
            "api": "EBI ChEBI search API (name lookup)",
            "chemequivmapper": "ChemEquivMapper (name lookup)"}.get(
                dcfg.chebi_id_source, "ChemEquivMapper (name lookup)")


def _assigned_by_label(config) -> str:
    """One-line statement of what each class was mapped from."""
    return {"chebi_dag": "ChEBI ID (mapped through the ChEBI ontology)",
            "refmet": "metabolite name (RefMet lookup)",
            "classyfire": "chemical structure (ClassyFire taxonomy)"}[config.class_source]


def _assignment_table(ds: Dataset, config):
    # For the ChEBI DAG engine, show the real per-metabolite depth the dynamic
    # pipeline settled on. RefMet/ClassyFire have no ontology depth, so those show
    # the engine's level label instead.
    is_dag = config.class_source == "chebi_dag"
    level_label = _depth_label(config)
    recs, assigned, unassigned, chebi_present = [], 0, 0, 0
    for m in ds.metabolites:
        cls = str(ds.chemical_class.get(m, "")).strip()
        chebi = str(ds.chebi_id.get(m, "")).strip()
        if chebi:
            chebi_present += 1
        is_assigned = cls.lower() not in _UNASSIGNED
        assigned += is_assigned
        unassigned += (not is_assigned)
        if is_dag:
            d = ds.assigned_depth.get(m) if is_assigned else None
            if d is None:
                depth_val = "n/a"
            elif float(d).is_integer():
                depth_val = int(d)
            else:
                depth_val = d
        else:
            depth_val = level_label
        recs.append({"Metabolite name": m, "ChEBI ID": chebi,
                     "Mapped Chemical Class": cls if is_assigned else "Unclassified",
                     "Mapped Depth": depth_val,
                     "Status": "Mapped" if is_assigned else "Unmapped"})
    return pd.DataFrame(recs), assigned, unassigned, chebi_present


def _build_report_data(config, datasets, scored, mr, merged_stats, skip_log2_map=None):
    src = _source_label(config)
    depth = _depth_label(config)
    skip_log2_map = skip_log2_map or {}
    shared = set(mr.shared_classes)
    summaries, mets_in_shared = [], 0
    for d in config.datasets:
        ds = datasets[d.name]
        sd = scored.get(d.name)
        table, assigned, unassigned, chebi_present = _assignment_table(ds, config)
        mets_in_shared += int(table["Mapped Chemical Class"].isin(shared).sum())
        summaries.append(_report.DatasetSummary(
            name=d.name, input_file=Path(d.path).name,
            chebi_id_source=_chebi_id_source_label(config, d),
            class_source=src, assigned_depth_selection=depth,
            imputation=config.imputation_method,
            log2_transform=("Skipped (already log2)" if skip_log2_map.get(d.name, d.skip_log2)
                            else "Applied"),
            zscore_scope=config.zscore_scope,
            scoring_method=(config.scoring_method.upper() if config.scoring_method != "zscore" else "z-score"),
            input_metabolites=len(ds.metabolites), chebi_ids_present=chebi_present,
            metabolites_assigned=assigned, metabolites_unassigned=unassigned,
            unique_classes=len(mr.classes_per_dataset.get(d.name, [])),
            assignments=table,
            stats=(sd.stats if sd is not None else None),
            power=(sd.power if sd is not None else None)))

    shared_df = _report.shared_classes_table(mr.classes_per_dataset)
    test_note = (f"Significance test: {config.stat_test.upper()} on factor "
                 f"'{config.primary_factor}'  |  significant at q < {config.q_threshold} (BH-FDR)")

    # Redundancy handling only applies to the ChEBI DAG engine (parent-child
    # ontology pairs). RefMet/ClassyFire classes have no such hierarchy.
    if config.class_source == "chebi_dag":
        redundancy = ("flag (overlapping parent-child class pairs are flagged in "
                      "the Redundancy_note column, never remapped; appears only "
                      "when such pairs are found)")
    else:
        redundancy = "n/a (no parent-child hierarchy for this engine)"

    extra = [f"Integrated matrix: {len(mr.classes)} classes x {len(mr.samples)} samples "
             f"(join = {mr.join_strategy}, scaling = {mr.output_scaling})."]
    if config.scoring_method in ("svd", "kpca") and stage3_score.ANCHOR_SVD_SIGN:
        extra.append(
            f"{config.scoring_method.upper()} class scores are sign-anchored to "
            "class-mean abundance, so a higher score always means higher class "
            "abundance and the 'higher in' direction is meaningful.")
    if (config.class_source == "chebi_dag"
            and getattr(config, "chebi_ontology_source", "obo") == "api"):
        extra.append(
            "APPROXIMATE RESULT: the ChEBI DAG was built from the EBI ChEBI API "
            "(chebi_ontology_source='api'), which reconstructs only a partial "
            "ontology. Assigned depths and classes can differ from a full-OBO run. "
            "For an authoritative, reproducible result use chebi_ontology_source="
            "'obo' with a local ChEBI OBO.")

    return _report.ReportData(
        study_title=config.study_title, class_source=src,
        assigned_by=_assigned_by_label(config),
        join_strategy=config.join_strategy,
        redundancy_flag=redundancy,
        datasets=summaries, classes_in_all=len(mr.shared_classes),
        metabolites_in_shared=mets_in_shared, shared_classes=shared_df,
        merged_stats=merged_stats, stat_note=test_note,
        extra_notes=extra)
