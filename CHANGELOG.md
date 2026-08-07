# Changelog

Notable changes to ssCCA. Format based on
[Keep a Changelog](https://keepachangelog.com/); the project uses semantic
versioning.

## [0.1.0] - unreleased

Initial release.

### Added
- In-memory pipeline: `read_dataset` -> Stage 1 (ChEBI ID annotation) -> Stage 2
  (class assignment: ChEBI DAG / RefMet / ClassyFire) -> Stage 3 (scoring +
  per-class significance test) -> Stage 4 (merge + output scaling).
- Outputs: a stacked class x sample CSV (autoscaling, PCA-ready) and an Excel
  report with a Summary sheet, a merged **Class statistics** sheet (the companion to a loading
  plot: q-value, direction, effect, cross-dataset reproducibility per class),
  per-dataset metabolite-assignment + statistics sheets, Shared classes, and an
  optional power-diagnostics sheet.
- Per-class significance testing (Mann-Whitney U / Kruskal-Wallis + Dunn /
  ANOVA) with BH-FDR, group-direction, and effect size.
- SVD/kPCA sign anchoring so a higher score always means higher class abundance.
- Config via a dataclass + YAML loader; CLI (`sscca run`, `sscca pca`).
- Per-stage READMEs, an offline self-check (`tests/test_pca.py`), a quick-start
  demo notebook (RefMet engine), and a full tutorial notebook (ChEBI DAG, all
  four stages) on three public IBD datasets.
