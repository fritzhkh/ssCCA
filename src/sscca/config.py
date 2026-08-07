"""
sscca.config
============
One place to describe a whole ssCCA run.

The knobs exposed here are exactly the ones that end up on the Summary sheet of
the report, so "the config" and "what the report documents" never drift apart.

You normally build a config from a small YAML file (see examples/ibd/config_ibd.yaml)
and load it with ``PipelineConfig.from_yaml("config_ibd.yaml")``.

Nothing in this module changes any pipeline numbers; it only records choices and
hands them to the stage runners.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

# ---------------------------------------------------------------------------
# Allowed values (kept identical to the original stage scripts)
# ---------------------------------------------------------------------------
CLASS_SOURCES        = ("refmet", "classyfire", "chebi_dag")
CHEBI_ID_SOURCES     = ("pre-annotated", "chemequivmapper", "api")
CHEBI_ONTOLOGY_SOURCES = ("obo", "api")
REFMET_LEVELS        = ("super_class", "main_class", "sub_class")
CLASSYFIRE_LEVELS    = ("kingdom", "superclass", "class", "subclass", "deepest", "smart")
IMPUTATION_METHODS   = ("half_min", "median", "minimum")
ZSCORE_SCOPES        = ("global", "per_class")
SCORING_METHODS      = ("svd", "zscore", "kpca")
JOIN_STRATEGIES      = ("inner", "outer")
OUTPUT_SCALINGS      = ("autoscaling", "meancentering", "none")
STAT_TESTS           = ("mwu", "kw", "anova")
Q_THRESHOLDS         = (0.05, 0.1)


@dataclass
class DatasetConfig:
    """One input dataset."""
    name: str
    path: str
    # Where the ChEBI IDs come from when class_source == "chebi_dag":
    #   "pre-annotated"    -> a ChEBI_ID column is already present (input format 3)
    #   "chemequivmapper"  -> Stage 1 looks them up from the name (needs ChemEquivMapper + OBO)
    #   "api"              -> Stage 1 looks them up from the name via the EBI ChEBI
    #                         search API (online, no ChemEquivMapper, no OBO download)
    chebi_id_source: str = "chemequivmapper"
    # True when the intensity matrix is already log2-transformed upstream.
    # Prevents a damaging double log2.
    skip_log2: bool = False
    # Optional per-dataset sample filters, e.g.
    #   [{"factor": "Diagnosis", "exclude": ["Pooled sample"]}]
    filters: List[Dict[str, Any]] = field(default_factory=list)

    def __post_init__(self):
        if self.chebi_id_source not in CHEBI_ID_SOURCES:
            raise ValueError(
                f"[{self.name}] chebi_id_source must be one of {CHEBI_ID_SOURCES}; "
                f"got {self.chebi_id_source!r}")


@dataclass
class PipelineConfig:
    """A complete ssCCA run."""
    datasets: List[DatasetConfig]

    # ---- Stage 2: chemical-class assignment -------------------------------
    class_source: str = "chebi_dag"          # refmet | classyfire | chebi_dag
    refmet_class_level: str = "sub_class"     # used when class_source == refmet
    classyfire_class_level: str = "smart"     # used when class_source == classyfire
    chebi_depth: int = 11                     # minimum DAG depth (floor); metabolites keep deeper natural depths, never shallower
    chebi_pipeline_mode: Union[str, int] = "dynamic"   # "dynamic" | integer
    # Where the ChEBI ontology comes from when class_source == "chebi_dag":
    #   "obo" -> download the full ChEBI OBO once (fast reruns, reproducible)
    #   "api" -> query the EBI ChEBI API per ID and walk parents (no big download,
    #            slower first run, cached in cache_dir)
    chebi_ontology_source: str = "obo"
    # The single place that says where the ChEBI OBO lives, used by every stage
    # that needs it (ChEBI DAG, ClassyFire, ChemEquivMapper). Set it to a
    # chebi.obo you already have (recommended: keep it next to your data, e.g.
    # examples/ibd/chebi.obo) and it is used as-is; if missing there it is
    # downloaded to that path. When None, the OBO defaults to a visible
    # "chebi.obo" in the working directory (not hidden inside cache_dir).
    obo_path: Optional[str] = None

    # ---- Stage 3: class scoring -------------------------------------------
    imputation_method: str = "half_min"       # half_min | median | minimum
    zscore_scope: str = "per_class"           # global | per_class
    scoring_method: str = "svd"               # svd | zscore | kpca
    min_metabolites: int = 2                  # SVD/kPCA fallback threshold
    stat_test: str = "mwu"                     # mwu | kw | anova (class significance test)
    q_threshold: float = 0.05                  # BH-FDR significance cutoff (0.05 | 0.1)
    power_diagnostics: bool = False            # optional per-dataset power-diagnostics sheet

    # ---- Stage 4: merge + output scaling ----------------------------------
    join_strategy: str = "inner"              # inner (shared classes) | outer
    output_scaling: str = "autoscaling"       # autoscaling | meancentering | none
    label_map: Dict[str, str] = field(default_factory=dict)
    primary_factor: str = "Diagnosis"

    # ---- Stage 1: ChEBI ID annotation -------------------------------------
    chebi_max_step: int = 5                    # ChemEquivMapper cascade depth (2-5)
    chemequiv_src_path: Optional[str] = None  # path to ChemEquivMapper/src if not pip-installed
    chemequiv_repo_root: str = "."            # working root for the bundled resources
    # Where ChemEquivMapper's Step 2 gets the ChEBI OBO it needs for name -> ID:
    #   "download" -> fetch it (works out of the box)
    #   "bundled"  -> use a copy shipped inside ChemEquivMapper (often absent)
    #   "local"    -> use a file already on disk (see ChemEquivMapper docs)
    chemequiv_chebi_source: str = "download"

    # ---- Output -----------------------------------------------------------
    output_dir: str = "sscca_output"
    study_title: str = "ssCCA run"
    cache_dir: str = ".sscca_cache"           # RefMet/ClassyFire/API response caches (the OBO location is obo_path)

    # ---- Internal / audit -------------------------------------------------
    # Redundancy resolution is always "flag" (parent-child class pairs are
    # flagged, never silently reassigned) so the output stays auditable.
    redundancy_mode: str = "flag"

    # =======================================================================
    # Construction
    # =======================================================================
    @classmethod
    def from_yaml(cls, path: Union[str, Path]) -> "PipelineConfig":
        import yaml
        path = Path(path).resolve()
        with open(path, "r", encoding="utf-8") as fh:
            raw = yaml.safe_load(fh) or {}
        cfg = cls.from_dict(raw)
        cfg._resolve_dataset_paths(path.parent)
        cfg._resolve_obo_path(path.parent)
        return cfg

    def _resolve_obo_path(self, config_dir: Path) -> None:
        """Resolve a relative obo_path against the config file's folder (and repo
        roots), so ``sscca run --config`` finds the OBO from any directory. If the
        file does not exist yet (it will be downloaded), anchor the path to the
        config folder so the download lands next to the config/data, not the cwd."""
        if not self.obo_path:
            return
        p = Path(self.obo_path)
        if p.is_absolute():
            return
        config_dir = Path(config_dir).resolve()
        bases = [config_dir, config_dir.parent, config_dir.parent.parent,
                 config_dir.parent.parent.parent, Path.cwd()]
        for base in bases:
            if (base / p).exists():
                self.obo_path = str((base / p).resolve())
                return
            if (base / p.name).exists():
                self.obo_path = str((base / p.name).resolve())
                return
        # Not found anywhere: anchor to the config folder so a download lands here.
        self.obo_path = str((config_dir / p.name).resolve())

    def _resolve_dataset_paths(self, config_dir: Path) -> None:
        """Make each dataset path absolute so a run works from any directory.

        A path in a config file should be found regardless of the process's
        working directory. For each dataset we take the first location that
        exists, trying in order: the path as written; relative to the config
        file's own folder; and relative to sensible repository roots inferred
        from the config location. If none exists we leave the path unchanged so
        the eventual error names the original path.
        """
        config_dir = Path(config_dir).resolve()
        # Candidate base directories, most specific first. The extra parents cover
        # the common case where the config lives in a sub-folder (e.g.
        # examples/ibd/) but its paths are written relative to the repo root
        # (e.g. examples/ibd/data.csv).
        bases = [config_dir, config_dir.parent, config_dir.parent.parent,
                 config_dir.parent.parent.parent, Path.cwd()]
        for d in self.datasets:
            p = Path(d.path)
            if p.is_absolute() and p.exists():
                continue
            for base in bases:
                candidate = (base / p)
                if candidate.exists():
                    d.path = str(candidate.resolve())
                    break
                # also try matching just the filename inside each base
                by_name = base / p.name
                if by_name.exists():
                    d.path = str(by_name.resolve())
                    break

    @classmethod
    def from_dict(cls, raw: Dict[str, Any]) -> "PipelineConfig":
        raw = dict(raw)
        ds_raw = raw.pop("datasets", [])
        datasets = [DatasetConfig(**d) for d in ds_raw]
        known = {f for f in cls.__dataclass_fields__ if f != "datasets"}
        unknown = set(raw) - known
        if unknown:
            raise ValueError(f"Unknown config keys: {sorted(unknown)}")
        return cls(datasets=datasets, **raw)

    # =======================================================================
    # Derived helpers
    # =======================================================================
    @property
    def is_single(self) -> bool:
        return len(self.datasets) == 1

    def validate(self) -> "PipelineConfig":
        if not self.datasets:
            raise ValueError("At least one dataset is required.")
        _check("class_source", self.class_source, CLASS_SOURCES)
        _check("refmet_class_level", self.refmet_class_level, REFMET_LEVELS)
        _check("classyfire_class_level", self.classyfire_class_level, CLASSYFIRE_LEVELS)
        _check("imputation_method", self.imputation_method, IMPUTATION_METHODS)
        _check("zscore_scope", self.zscore_scope, ZSCORE_SCOPES)
        _check("scoring_method", self.scoring_method, SCORING_METHODS)
        _check("stat_test", self.stat_test, STAT_TESTS)
        _check("q_threshold", self.q_threshold, Q_THRESHOLDS)
        _check("join_strategy", self.join_strategy, JOIN_STRATEGIES)
        _check("output_scaling", self.output_scaling, OUTPUT_SCALINGS)
        _check("chebi_ontology_source", self.chebi_ontology_source, CHEBI_ONTOLOGY_SOURCES)
        if not (isinstance(self.chebi_depth, int) and self.chebi_depth > 0):
            raise ValueError(f"chebi_depth must be a positive int; got {self.chebi_depth!r}")
        if self.chebi_max_step not in (2, 3, 4, 5):
            raise ValueError(f"chebi_max_step must be one of 2, 3, 4, 5; got {self.chebi_max_step!r}")
        if self.chebi_pipeline_mode != "dynamic" and not isinstance(self.chebi_pipeline_mode, int):
            raise ValueError('chebi_pipeline_mode must be "dynamic" or an integer')
        return self

    def effective_chebi_pipeline_mode(self) -> Union[str, int]:
        """Single-dataset rule (your spec): for a single dataset the ChEBI DAG
        switches to integer (class-grouping) mode, default 2, so classes are
        formed with >= 2 distinct compounds instead of the multi-dataset
        'shared across datasets' logic."""
        if self.is_single and self.class_source == "chebi_dag":
            return 2 if self.chebi_pipeline_mode == "dynamic" else self.chebi_pipeline_mode
        return self.chebi_pipeline_mode

    def min_class_size_single(self) -> int:
        """Single-dataset rule (your spec): for RefMet / ClassyFire with only
        one dataset, keep classes that hold at least 2 metabolites (there is no
        cross-dataset 'shared' requirement to lean on)."""
        return 2

    def cache_path(self) -> Path:
        p = Path(self.cache_dir)
        p.mkdir(parents=True, exist_ok=True)
        return p


def _check(name: str, value: Any, allowed) -> None:
    if value not in allowed:
        raise ValueError(f"{name} must be one of {allowed}; got {value!r}")
