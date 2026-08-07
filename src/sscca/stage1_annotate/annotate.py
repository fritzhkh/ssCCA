"""
Stage 1 - ChEBI ID annotation
=============================
Assigns a ChEBI ID to each metabolite from its name, running the ChemEquivMapper
pipeline. How far the pipeline runs is set by ``chebi_max_step`` (2-5):

  Step 1  Step1RefMet             RefMet name standardisation (Metabolomics Workbench).
  Step 2  Step2ChebiLookup        ChEBI OBO exact/fuzzy name lookup.
  Step 3  Step3RO                 RO-based ChEBI equivalence + KEGG/Reactome enrichment.
  Step 4  Step4IsASpecialization  is_a specialisation (children).
  Step 5  Step5IsAGeneralisation  is_a generalisation rescue for still-unmapped rows.

The final ChEBI ID per metabolite is the deepest populated step (Step 4 ->
Step 3 -> Step 2); rows unmapped after Step 4 fall back to the Step 5 is_a
generalisation. The chosen candidates are resolved to one canonical ID,
preferring an exact primary-name match, then an exact synonym, then the lowest
numeric ID. Steps 3-5 need the Reactome and KEGG resources and are heavier than
steps 1-2.

Reads : the metabolite names of a Dataset (and its RefMet names, when present,
        which are used as the lookup key).
Writes: the ChEBI ID for each metabolite, stored on the Dataset.

Requires ChemEquivMapper:  pip install git+https://github.com/tiganouri/ChemEquivMapper
See README.md for the fixed settings.

References
----------
  Tiganouri, A. (no date) ChemEquivMapper [software]. Available at:
    https://github.com/tiganouri/ChemEquivMapper (Accessed: 2025).
"""
from __future__ import annotations

import logging
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from ..dataflow import Dataset

log = logging.getLogger(__name__)

# Fixed settings (see README.md)
_MIN_NUMERIC_SAMPLE_VALUES = 1
_REFMET_COLS = ("RefMet_name", "refmet_name")
CHEBI_SOURCE = "download"          # ChEBI resource: bundled | local | download (set per run from config)
CHEBI_LOCAL_OBO_GZ = None          # path to a .obo.gz when CHEBI_SOURCE == "local" (set per run)
REACTOME_SOURCE = "download"       # Reactome resource (steps 3-5)
KEGG_SOURCE = "bundled"            # KEGG resource (steps 3-5)
SPECIES = "Homo sapiens"           # species for the KEGG/Reactome resources

# Preference order for the final ChEBI ID (deepest populated step first). Step 5
# is a separate rescue column, used only when Steps 2-4 produced nothing.
_CHEBI_STEP_COLUMNS = ["CHEBI_ID_Step4", "CHEBI_ID_Step3", "CHEBI_ID_Step2"]
_CHEBI_RESCUE_COLUMN = "CHEBI_IsA_Generalisation"

# Set per run by run() from the run config (chebi_max_step).
MAX_STEP = 5


def _import_chemequiv(chemequiv_src_path: Optional[str] = None):
    """Import ChemEquivMapper (steps 1-5), optionally adding its src/ to the path."""
    if chemequiv_src_path:
        sys.path.insert(0, str(Path(chemequiv_src_path).resolve()))
    try:
        from ChemEquiv.context import PipelineContext
        from ChemEquiv.resources import ChebiResourceConfig
        from ChemEquiv.resources.reactome_resource_manager import ReactomeTXTConfig
        from ChemEquiv.resources.kegg_resource_manager import KEGGTSVConfig
        from ChemEquiv.steps import (Step1RefMet, Step2ChebiLookup, Step3RO,
                                     Step4IsASpecialization, Step5IsAGeneralisation)
    except ImportError as e:
        raise ImportError(
            "Could not import ChemEquiv. Install it first:\n"
            "  pip install git+https://github.com/tiganouri/ChemEquivMapper\n"
            "...or set chemequiv_src_path to the repo's src/ directory.\n"
            f"Original error: {e}"
        ) from e
    return (PipelineContext, ChebiResourceConfig, ReactomeTXTConfig, KEGGTSVConfig,
            Step1RefMet, Step2ChebiLookup, Step3RO, Step4IsASpecialization,
            Step5IsAGeneralisation)


# ---------------------------------------------------------------------------
# Metadata row detection
# ---------------------------------------------------------------------------
def _is_metadata_row(sample_values: pd.Series) -> bool:
    numeric_count = 0
    for v in sample_values:
        if pd.isna(v):
            numeric_count += 1
            continue
        try:
            float(v)
            numeric_count += 1
        except (ValueError, TypeError):
            pass
    return numeric_count < _MIN_NUMERIC_SAMPLE_VALUES


# ---------------------------------------------------------------------------
# ID formatting + choosing one ChEBI ID from a candidate set
# ---------------------------------------------------------------------------
def _chebi_numeric(cid: str) -> int:
    """Numeric part of 'CHEBI:xxxx', used for the lowest-ID tie-break."""
    try:
        return int(cid.split(":")[1])
    except Exception:
        return 999_999_999


def _bare(cid: str) -> str:
    """'CHEBI:16797' -> '16797'."""
    try:
        return str(int(cid.split(":")[1]))
    except Exception:
        return ""


def _lowest_chebi(cell: str) -> str:
    """Most-canonical (lowest numeric) ChEBI ID from a comma-separated cell.
    Kept as a fallback / building block for _best_chebi below."""
    toks = [t.strip() for t in str(cell).split(",") if t.strip()]
    if not toks:
        return ""
    return _bare(min(toks, key=_chebi_numeric))


def _local_norm(s: str) -> str:
    """Normalise a name to letters and digits for exact-match comparison. It only
    needs to recognise 'this candidate's own primary name is the query' vs.
    'this candidate matched via a synonym', not to match ChemEquivMapper's norm."""
    s = str(s or "").strip().lower()
    return re.sub(r"[^a-z0-9]+", "", s)


def _match_quality(term_name: str, term_synonyms: List[str], query_norm: str) -> int:
    """Lower is better: 0 = primary-name exact match, 1 = exact synonym, 2 = fuzzy."""
    if _local_norm(term_name) == query_norm:
        return 0
    for syn in term_synonyms:
        if _local_norm(syn) == query_norm:
            return 1
    return 2


def _best_chebi(name: str, cell: str, onto) -> str:
    """Pick the best ChEBI ID from a comma-separated candidate cell.

    The name index unions every ChEBI term whose primary name OR any synonym
    matches the query, because ChEBI often has several overlapping entries for
    the same compound (a stereoisomer, a salt form, a legacy duplicate). A plain
    lowest-ID pick over that union is unstable as the ontology snapshot shifts.
    This prefers, in order: the candidate whose own primary ChEBI name matches
    the query exactly, then one matched via an exact synonym, then the lowest
    numeric ID; ties within a tier also fall back to the lowest numeric ID.
    """
    toks = [t.strip() for t in str(cell).split(",") if t.strip()]
    if not toks:
        return ""
    if len(toks) == 1:
        return _bare(toks[0])

    query_norm = _local_norm(name)
    scored = []
    for cid in toks:
        quality = 2
        try:
            term = onto[cid]
            term_name = getattr(term, "name", "") or ""
            syns = []
            for s in (getattr(term, "synonyms", None) or []):
                desc = getattr(s, "description", None)
                syns.append(desc if isinstance(desc, str) else str(s))
            quality = _match_quality(term_name, syns, query_norm)
        except Exception:
            pass
        scored.append((quality, _chebi_numeric(cid), cid))

    scored.sort(key=lambda x: (x[0], x[1]))
    return _bare(scored[0][2])


# ---------------------------------------------------------------------------
# ChemEquivMapper cascade (Step 1 .. MAX_STEP)
# ---------------------------------------------------------------------------
def _best_cascade_cell(row: pd.Series) -> str:
    """Deepest populated per-step ChEBI cell for a row (Step 4 -> 3 -> 2), or the
    Step 5 is_a generalisation rescue if Steps 2-4 produced nothing. '' if none."""
    for col in _CHEBI_STEP_COLUMNS:
        val = str(row.get(col, "") or "").strip()
        if val and val.lower() != "nan":
            return val
    rescue = str(row.get(_CHEBI_RESCUE_COLUMN, "") or "").strip()
    if rescue and rescue.lower() != "nan":
        return rescue
    return ""


def _build_pipeline_context(PipelineContext, ReactomeTXTConfig, KEGGTSVConfig,
                            repo_root: Path, need_pathways: bool):
    """A PipelineContext, preloading the Reactome + KEGG indices when steps 3-5
    will run; otherwise a bare context sufficient for steps 1-2."""
    ctx = PipelineContext(repo_root=repo_root)
    if need_pathways:
        log.info("Loading Reactome + KEGG resources for steps 3-5 ...")
        try:
            ctx.load_resources_default(
                reactome_cfg=ReactomeTXTConfig(source=REACTOME_SOURCE),
                kegg_cfg=KEGGTSVConfig(source=KEGG_SOURCE),
                species=SPECIES)
        except FileNotFoundError as e:
            raise FileNotFoundError(
                "Stage 1 steps 3-5 need the KEGG and Reactome resources, which "
                "ChemEquivMapper does not reliably bundle (original error: "
                f"{e}). Either set chebi_max_step: 2 to run only steps 1-2 "
                "(RefMet + ChEBI name lookup, no KEGG/Reactome needed), or provide "
                "the KEGG/Reactome resources ChemEquivMapper expects. The bundled "
                "example config (examples/ibd/config_ibd.yaml) uses chebi_max_step: 2."
            ) from e
    return ctx


def annotate_names(unique_names: List[str], repo_root: Path,
                   chemequiv_src_path: Optional[str] = None) -> Dict[str, str]:
    """Run the ChemEquivMapper cascade (Step 1 .. MAX_STEP) and return
    {name: ChEBI ID} ('' when nothing matches)."""
    (PipelineContext, ChebiResourceConfig, ReactomeTXTConfig, KEGGTSVConfig,
     Step1RefMet, Step2ChebiLookup, Step3RO, Step4IsASpecialization,
     Step5IsAGeneralisation) = _import_chemequiv(chemequiv_src_path)

    need_pathways = MAX_STEP >= 3
    ctx = _build_pipeline_context(PipelineContext, ReactomeTXTConfig, KEGGTSVConfig,
                                  repo_root, need_pathways)
    # For a local ChEBI source, hand ChemEquivMapper the explicit .obo.gz path so
    # it uses the same OBO as the DAG rather than looking in its own default spot.
    if CHEBI_SOURCE == "local" and CHEBI_LOCAL_OBO_GZ is not None:
        chebi_cfg = ChebiResourceConfig(source="local",
                                        local_obo_gz_path=Path(CHEBI_LOCAL_OBO_GZ))
    else:
        chebi_cfg = ChebiResourceConfig(source=CHEBI_SOURCE)

    log.info("Step 1 (Step1RefMet) - RefMet lookup for %d names ...", len(unique_names))
    df = Step1RefMet(repo_root=repo_root).run(
        pd.DataFrame({"metabolite_id": unique_names}), ctx=ctx, map_pathways=need_pathways)
    if "Standardized name" not in df.columns:
        df["Standardized name"] = ""

    log.info("Step 2 (Step2ChebiLookup) - ChEBI OBO name lookup ...")
    df, _chebi_to_kegg, onto = Step2ChebiLookup(repo_root=repo_root, chebi_cfg=chebi_cfg).run(df, ctx=ctx)

    if MAX_STEP >= 3:
        log.info("Step 3 (Step3RO) - RO equivalence + KEGG/Reactome enrichment ...")
        df = Step3RO(repo_root=repo_root, chebi_cfg=chebi_cfg).run(
            df, chebi_col_step2="CHEBI_ID_Step2", kegg_col_step2="KEGG_ID_Step2", ctx=ctx)
    if MAX_STEP >= 4:
        log.info("Step 4 (Step4IsASpecialization) - is_a specialisation ...")
        df = Step4IsASpecialization(repo_root=repo_root, chebi_cfg=chebi_cfg).run(
            df, chebi_col_step3="CHEBI_ID_Step3", kegg_col_step3="KEGG_ID_Step3", ctx=ctx)
    if MAX_STEP >= 5:
        log.info("Step 5 (Step5IsAGeneralisation) - is_a generalisation for unmapped rows ...")
        df, _report = Step5IsAGeneralisation(repo_root=repo_root, chebi_cfg=chebi_cfg).run(
            df, generate_report=False, ctx=ctx)

    # RefMet may return several candidate rows per input name; union each name's
    # deepest-step cell, then resolve to one canonical ID with _best_chebi.
    pooled: Dict[str, List[str]] = {}
    for _, row in df.iterrows():
        nm = str(row.get("Input name", "")).strip()
        if nm:
            pooled.setdefault(nm, []).append(_best_cascade_cell(row))

    resolved: Dict[str, str] = {}
    for nm, parts in pooled.items():
        cell = ",".join(p for p in parts if p and p.lower() != "nan")
        resolved[nm] = _best_chebi(nm, cell, onto)

    hits = sum(1 for v in resolved.values() if v)
    log.info("ChEBI IDs assigned: %d/%d names (steps 1-%d).", hits, len(unique_names), MAX_STEP)
    return resolved


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def annotate(ds: Dataset, repo_root: Path, chemequiv_src_path: Optional[str] = None) -> Dataset:
    """Fill ``ds.chebi_id`` via the ChemEquivMapper cascade for one dataset."""
    lookup_key = {m: (ds.refmet_name.get(m) or m) for m in ds.metabolites}
    unique = list(dict.fromkeys(k for k in lookup_key.values() if k))
    if not unique:
        raise ValueError(f"{ds.name}: no metabolite names to annotate.")
    resolved = annotate_names(unique, repo_root, chemequiv_src_path)
    ds.chebi_id = {m: resolved.get(lookup_key[m], "") for m in ds.metabolites}
    return ds


def annotate_api(ds: Dataset, cache_dir: str) -> Dataset:
    """Fill ``ds.chebi_id`` via the online EBI ChEBI name-search API."""
    from .chebi_name_api import resolve_names
    lookup_key = {m: (ds.refmet_name.get(m) or m) for m in ds.metabolites}
    unique = list(dict.fromkeys(k for k in lookup_key.values() if k))
    if not unique:
        raise ValueError(f"{ds.name}: no metabolite names to annotate.")
    resolved = resolve_names(unique, cache_dir, log=_api_log)
    ds.chebi_id = {m: resolved.get(lookup_key[m], "") for m in ds.metabolites}
    return ds


def _api_log(msg, level="INFO"):
    getattr(log, {"OK": "info", "ERR": "error", "WARN": "warning"}.get(level, "info"))(msg)


def _resolve_local_obo_gz(obo_path) -> Optional[Path]:
    """ChemEquivMapper's local ChEBI source needs a .obo.gz. Given the configured
    obo_path, return a path to a gzipped OBO: use it directly if it is already
    .gz, otherwise gzip the plain .obo once (next to it) and reuse that.
    """
    if not obo_path:
        return None
    p = Path(obo_path)
    if str(p).endswith(".gz"):
        return p if p.exists() else None
    if not p.exists():
        return None
    gz = p.with_suffix(p.suffix + ".gz")            # chebi.obo -> chebi.obo.gz
    if not gz.exists():
        import gzip
        import shutil
        log.info("Gzipping %s -> %s for ChemEquivMapper (one-time) ...", p.name, gz.name)
        with open(p, "rb") as fin, gzip.open(gz, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    return gz


def run(datasets: Dict[str, Dataset], config) -> Dict[str, Dataset]:
    """Annotate every dataset that needs ChEBI IDs looked up.

    Each dataset uses its own ``chebi_id_source``: ``"api"`` resolves names via
    the online EBI ChEBI search (no ChemEquivMapper, no OBO); anything else runs
    the ChemEquivMapper cascade.
    """
    global MAX_STEP, CHEBI_SOURCE, CHEBI_LOCAL_OBO_GZ
    MAX_STEP = int(getattr(config, "chebi_max_step", 5))
    # ChemEquivMapper's Step 2 needs a ChEBI OBO to resolve names to IDs. Default
    # to downloading it, since the "bundled" copy is often missing from installs.
    CHEBI_SOURCE = str(getattr(config, "chemequiv_chebi_source", "download"))
    # When source == "local", ChemEquivMapper needs an explicit .obo.gz path.
    CHEBI_LOCAL_OBO_GZ = (_resolve_local_obo_gz(getattr(config, "obo_path", None))
                          if CHEBI_SOURCE == "local" else None)
    if CHEBI_SOURCE == "local" and CHEBI_LOCAL_OBO_GZ is None:
        raise FileNotFoundError(
            "chemequiv_chebi_source='local' needs a ChEBI OBO, but obo_path is not "
            "set or the file does not exist. Set obo_path to your chebi.obo (or "
            "chebi.obo.gz), e.g. examples/ibd/chebi.obo.")
    repo_root = Path(getattr(config, "chemequiv_repo_root", ".")).resolve()
    src_path = getattr(config, "chemequiv_src_path", None)
    cache_dir = str(getattr(config, "cache_dir", ".sscca_cache"))
    per_dataset = {d.name: d for d in config.datasets}

    out = {}
    for name, ds in datasets.items():
        source = getattr(per_dataset.get(name), "chebi_id_source", "chemequivmapper")
        if source == "api":
            out[name] = annotate_api(ds, cache_dir)
        else:
            out[name] = annotate(ds, repo_root, src_path)
    return out
