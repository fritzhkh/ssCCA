# Stage 3: chemical class scoring

Reduces each chemical class to one score per sample. The metabolites in a class
are preprocessed (imputation, optional log2, z-scoring), duplicate names are
resolved, and the class is summarised by one of three methods.

Reads a dataset's metabolite intensities, their chemical class, and the sample
metadata. Produces one score per chemical class per sample, plus a per-class
significance test between the primary-factor groups.

SVD/kPCA scores are **sign-anchored** so a higher score always means higher
class abundance - this makes the reported direction of change ("higher in
`<group>`") unambiguous. Each class is then tested with the chosen test
(Mann-Whitney U by default) and BH-FDR corrected across classes. The report
presents these two ways: a **merged** table across all datasets (the companion
to a loading plot, with cross-dataset reproducibility) and a **per-dataset**
table on each dataset sheet. An optional power-diagnostics sheet (off by
default) checks whether a class signal is a genuine aggregation gain rather than
a few strong metabolites.

## Config

- `imputation_method` - `half_min`, `median`, or `minimum`; fills zeros and
  missing values before log2.
- `zscore_scope` - `per_class` (z-score inside each class) or `global`
  (z-score every metabolite once, before grouping).
- `scoring_method` - `svd` (PC1 of the class; Tomfohr et al. 2005), `zscore`
  (combined z-score; Lee et al. 2008), or `kpca` (first kernel-PCA component;
  Wieder et al. 2022).
- `min_metabolites` - below this many metabolites, `svd` and `kpca` fall back to
  the z-score method.
- `stat_test` - `mwu` (Mann-Whitney U, default), `kw` (Kruskal-Wallis + Dunn
  post-hoc), or `anova`; the per-class significance test.
- `q_threshold` - BH-FDR significance cutoff, `0.05` (default) or `0.1`.
- `power_diagnostics` - when `true`, add a per-dataset power-diagnostics sheet
  (aggregation-gain / leave-significant-out). Off by default.

## Fixed settings (edit `stage3_score.py` to change)

- `ANCHOR_SVD_SIGN` = `True` - flip the SVD/kPCA component sign so it correlates
  positively with class-mean abundance (higher score = higher abundance).
- `MWU_COMPARISONS` = `[]` - pairwise group comparisons for MWU; empty means all
  pairs. Pairwise columns only appear when the factor has more than two groups.
- `MEMBER_SIG_ALPHA` = `0.05` - per-metabolite raw-p cutoff the power
  diagnostics use to decide which members are "individually significant".

- `CORR_METHOD` = `"spearman"` - correlation used to compare duplicate-named
  metabolites within a class (`"pearson"` is the alternative).
- `HIGH_R_THRESHOLD` = `0.90` - duplicate metabolites correlating at or above this
  are averaged into a single metabolite.
- `LOW_R_THRESHOLD` = `0.30` - duplicates below this are flagged as suspected
  misannotations; either way, sub-threshold duplicates are kept separately with
  `_a` / `_b` suffixes rather than averaged.
- `N_COMPONENTS` = `10` - principal components computed for the SVD score; only
  PC1 is used, so this only bounds the PCA.
- `SKIP_CLASSES` = `{"Unclassified", "unclassified", "", "Assigned_Chemical_Class"}`
  - class labels treated as "no class" and excluded from scoring.
- Log2 is skipped for a dataset flagged as already in log2 space; only missing
  values are then filled (per-metabolite median).
