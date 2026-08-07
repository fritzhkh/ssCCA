"""
ssCCA - single-sample Chemical Class Analysis
=============================================
Integrate LC-MS metabolomics datasets by shared chemical class.

    from sscca import PipelineConfig, run
    cfg = PipelineConfig.from_yaml("config.yaml")
    result = run(cfg)
    print(result.stacked_csv, result.report)

Stages flow in memory: read_dataset -> Stage 1 (annotate, if needed) ->
Stage 2 (chebi_dag | refmet | classyfire) -> Stage 3 (score) -> Stage 4 (merge).
"""
from .config import DatasetConfig, PipelineConfig
from .dataflow import Dataset, ScoredDataset, read_dataset
from .pipeline import RunResult, run

__version__ = "0.1.0"
__all__ = ["PipelineConfig", "DatasetConfig", "Dataset", "ScoredDataset",
           "read_dataset", "run", "RunResult", "__version__"]
