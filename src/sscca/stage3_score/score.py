"""
Stage 3 - chemical class scoring
================================
Reduces each chemical class to a single score per sample, and tests whether
each class differs between the groups of the primary factor.

For one class, the metabolites assigned to it are preprocessed (imputation,
optional log2, z-scoring), duplicate names are resolved, and the class is
summarised by SVD/PLAGE (PC1 of the class sub-matrix), a combined
z-score, or kernel PCA. SVD and kPCA fall back to the z-score method when a
class has fewer than ``min_metabolites`` metabolites, and their component sign is
anchored so a higher score always means higher class abundance.

Each class is then tested between the primary-factor groups (Mann-Whitney U,
Kruskal-Wallis or ANOVA), BH-FDR corrected across classes, with the direction
of change reported from group medians.

Reads : a dataset's metabolite intensities, their chemical class, and the
        sample metadata.
Writes: one score per chemical class per sample, plus a per-class significance
        table (and an optional power-diagnostics table).

See README.md for the fixed settings.

References
----------
  Tomfohr, J., Lu, J. and Kepler, T.B. (2005) 'Pathway level analysis of gene
    expression using singular value decomposition', BMC Bioinformatics, 6, 225.
  Lee, E. et al. (2008) 'Inferring pathway activity toward precise disease
    classification', PLoS Computational Biology, 4(11), e1000217.
  Wieder, C., Lai, R.P.J. and Ebbels, T.M.D. (2022) 'Single sample pathway
    analysis in metabolomics', BMC Bioinformatics, 23, 481.
  Benjamini, Y. and Hochberg, Y. (1995) 'Controlling the false discovery rate',
    Journal of the Royal Statistical Society: Series B, 57(1), pp. 289-300.
"""
from __future__ import annotations

from collections import defaultdict
from itertools import combinations
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats
from scipy.stats import f_oneway, kruskal, mannwhitneyu, pearsonr, spearmanr
from sklearn.decomposition import PCA, KernelPCA
from sklearn.preprocessing import StandardScaler

from ..dataflow import Dataset, ScoredDataset

try:
    from scikit_posthocs import posthoc_dunn
    HAS_POSTHOCS = True
except ImportError:
    HAS_POSTHOCS = False

# Fixed settings (see README.md)
CORR_METHOD = "spearman"          # correlation used to resolve duplicate names
HIGH_R_THRESHOLD = 0.90           # r >= this: average duplicate metabolites
LOW_R_THRESHOLD = 0.30            # r < this: treat duplicates as suspect
N_COMPONENTS = 10                 # PCA components computed for the SVD score (PC1 is used)
ANCHOR_SVD_SIGN = True            # flip SVD/kPCA PC1 so it correlates positively
#   with the class-mean abundance (higher score = higher class abundance), making
#   the Stage-4 loading sign interpretable as direction. This matches the original
#   Stage3_chemical_class_scoring_IMPROVED.py used to prepare the PCA/loadings.
MWU_COMPARISONS: list = []        # [] -> all pairwise group combinations
MEMBER_SIG_ALPHA = 0.05           # per-member raw-p cutoff for the power diagnostics
SKIP_CLASSES = {"Unclassified", "unclassified", "", "Assigned_Chemical_Class"}


# ---------------------------------------------------------------------------
# Preprocessing
# ---------------------------------------------------------------------------
def _impute_matrix(X: np.ndarray, method: str) -> np.ndarray:
    """Replace NaN and zeros with a small positive per-metabolite fill value."""
    X_imp = X.copy().astype(float)
    for i in range(X_imp.shape[0]):
        row = X_imp[i, :]
        valid = row[(~np.isnan(row)) & (row > 0)]
        if len(valid) == 0:
            fill = 1e-6
        elif method == "median":
            fill = float(np.median(valid))
        elif method == "minimum":
            fill = float(valid.min())
        else:                                    # half_min
            fill = float(valid.min()) / 2.0
        X_imp[i, (np.isnan(row)) | (row == 0)] = fill
    return X_imp


def _preprocess_matrix(X_raw: np.ndarray, imputation_method: str,
                       zscore_scope: str, skip_log2: bool = False) -> np.ndarray:
    """Impute, log2 (unless already log2), and optionally global per-metabolite z-score."""
    if skip_log2:
        X_imp = X_raw.copy().astype(float)
        for i in range(X_imp.shape[0]):
            row = X_imp[i, :]
            nans = np.isnan(row)
            if nans.any():
                observed = row[~nans]
                fill = float(np.median(observed)) if len(observed) > 0 else 0.0
                X_imp[i, nans] = fill
        X_log2 = X_imp
    else:
        X_imp = _impute_matrix(X_raw, imputation_method)
        X_log2 = np.log2(np.where(X_imp <= 0, 1e-9, X_imp))

    if zscore_scope == "global":
        X_zsc = scipy_stats.zscore(X_log2, axis=1)
        return np.where(np.isnan(X_zsc), 0.0, X_zsc)
    return X_log2


# ---------------------------------------------------------------------------
# Duplicate name resolution
# ---------------------------------------------------------------------------
def _pairwise_corr(a: np.ndarray, b: np.ndarray, method: str) -> float:
    """Pairwise correlation with NaN-safe masking; returns 0.0 if n < 3."""
    mask = ~(np.isnan(a) | np.isnan(b))
    x, y = a[mask], b[mask]
    if len(x) < 3:
        return 0.0
    r = spearmanr(x, y)[0] if method == "spearman" else pearsonr(x, y)[0]
    return float(r) if not np.isnan(r) else 0.0


def _resolve_duplicates(names: list, vecs: list, method: str) -> tuple:
    """Resolve metabolites that share a name within a class: highly correlated
    duplicates are averaged; weakly correlated ones are kept with _a/_b suffixes."""
    groups = defaultdict(list)
    for i, nm in enumerate(names):
        groups[nm].append(i)

    final_names, final_vecs = [], []
    for key, idxs in groups.items():
        vs = [vecs[i] for i in idxs]
        if len(idxs) == 1:
            final_names.append(key)
            final_vecs.append(vs[0])
            continue
        n = len(idxs)
        pairs = [(a, b, _pairwise_corr(vs[a], vs[b], method))
                 for a in range(n) for b in range(a + 1, n)]
        max_r = max(p[2] for p in pairs)
        if max_r >= HIGH_R_THRESHOLD:
            best_a, best_b, _ = max(pairs, key=lambda p: p[2])
            keep = {best_a, best_b}
            changed = True
            while changed:
                changed = False
                for i in range(n):
                    if i not in keep and all(
                        _pairwise_corr(vs[i], vs[j], method) >= HIGH_R_THRESHOLD
                        for j in keep):
                        keep.add(i); changed = True
            keep_idx = sorted(keep)
            final_names.append(key)
            final_vecs.append(np.mean([vs[i] for i in keep_idx], axis=0))
        else:
            for i in range(n):
                final_names.append(f"{key}_{chr(ord('a') + i)}")
                final_vecs.append(vs[i])
    return final_names, final_vecs


# ---------------------------------------------------------------------------
# Scoring methods
# ---------------------------------------------------------------------------
def _score_svd(X_sc: np.ndarray, n_samples: int) -> np.ndarray:
    """First principal component of the class sub-matrix, sign-anchored to the
    class-mean abundance and standardised to mean 0 / unit variance."""
    n_comp = min(N_COMPONENTS, X_sc.shape[1], X_sc.shape[0])
    pca = PCA(n_components=n_comp)
    pc1 = pca.fit_transform(X_sc)[:, 0]
    if ANCHOR_SVD_SIGN:
        class_mean = X_sc.mean(axis=1)
        if np.std(pc1) > 1e-9 and np.std(class_mean) > 1e-9:
            if np.corrcoef(pc1, class_mean)[0, 1] < 0:
                pc1 = -pc1
    sd = pc1.std(ddof=1)
    return (pc1 - pc1.mean()) / sd if sd > 1e-9 else np.zeros_like(pc1)


def _score_zscore(X_in: np.ndarray) -> np.ndarray:
    """Combined z-score (Lee et al. 2008): re-standardise each metabolite within
    the class, sum per sample, divide by sqrt(n). Reduces to a plain z-score at n=1."""
    zscores = scipy_stats.zscore(X_in, axis=1)
    return np.sum(zscores, axis=0) / np.sqrt(X_in.shape[0])


def _score_kpca(X_sc: np.ndarray) -> np.ndarray:
    """First kernel-PCA (RBF) component, sign-anchored to class-mean abundance
    and standardised to mean 0 / unit variance."""
    kpca = KernelPCA(n_components=1, kernel="rbf")
    raw = kpca.fit_transform(X_sc)[:, 0]
    if ANCHOR_SVD_SIGN:
        class_mean = X_sc.mean(axis=1)
        if np.std(raw) > 1e-9 and np.std(class_mean) > 1e-9:
            if np.corrcoef(raw, class_mean)[0, 1] < 0:
                raw = -raw
    sd = raw.std(ddof=1)
    return (raw - raw.mean()) / sd if sd > 1e-9 else np.zeros_like(raw)


def compute_class_score(names: list, vecs: list, n_samples: int,
                        scoring_method: str, min_metabolites: int) -> np.ndarray:
    """Return one score per sample for a single class."""
    f_names, f_vecs = _resolve_duplicates(names, vecs, CORR_METHOD)
    n_feat = len(f_names)
    if n_feat == 0:
        return np.zeros(n_samples)
    X_sub = np.vstack(f_vecs)
    if scoring_method == "zscore":
        return _score_zscore(X_sub)
    if n_feat < min_metabolites:
        return _score_zscore(X_sub)
    X_sc = StandardScaler().fit_transform(X_sub.T)
    if scoring_method == "svd":
        return _score_svd(X_sc, n_samples)
    return _score_kpca(X_sc)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------
def _bh_correct(pvals: list) -> list:
    """Benjamini-Hochberg FDR correction; NaN preserved."""
    arr = np.array(pvals, dtype=float)
    valid = ~np.isnan(arr)
    qvals = np.full_like(arr, np.nan)
    if valid.sum() == 0:
        return qvals.tolist()
    p_sub = arr[valid]
    n = len(p_sub)
    order = np.argsort(p_sub)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    q_sub = p_sub * n / ranks
    q_mono = np.minimum.accumulate(q_sub[order][::-1])[::-1][np.argsort(order)]
    qvals[valid] = np.minimum(q_mono, 1.0)
    return qvals.tolist()


def _run_stat(score_vec: np.ndarray, group_labels: np.ndarray,
              groups: list, test: str) -> tuple:
    """Test whether class scores differ across groups. Returns
    (p_overall, test_name, pairwise[list of {comparison, p_raw}])."""
    vectors = {g: score_vec[group_labels == g] for g in groups}
    arrays = [vectors[g] for g in groups if len(vectors[g]) > 0]

    if test == "anova":
        if len(arrays) < 2:
            return np.nan, "ANOVA", []
        _, p = f_oneway(*arrays)
        return float(p), "ANOVA", []

    if test == "kw":
        if len(arrays) < 2:
            return np.nan, "KW", []
        _, p = kruskal(*arrays)
        pw = []
        if p < 0.05 and len(groups) > 1:
            if HAS_POSTHOCS:
                df_pw = posthoc_dunn([score_vec[group_labels == g] for g in groups],
                                     p_adjust="fdr_bh")
                df_pw.index = df_pw.columns = groups
                for ga, gb in combinations(groups, 2):
                    pw.append({"comparison": f"{ga} vs {gb}",
                               "p_raw": float(df_pw.loc[ga, gb])})
            else:
                for ga, gb in combinations(groups, 2):
                    try:
                        _, p_mw = mannwhitneyu(vectors[ga], vectors[gb], alternative="two-sided")
                    except Exception:
                        p_mw = np.nan
                    pw.append({"comparison": f"{ga} vs {gb}", "p_raw": float(p_mw)})
        return float(p), "Kruskal-Wallis + Dunn post-hoc", pw

    # mwu (default)
    comps = MWU_COMPARISONS if MWU_COMPARISONS else list(combinations(groups, 2))
    pw = []
    for ga, gb in comps:
        va = vectors.get(ga, np.array([]))
        vb = vectors.get(gb, np.array([]))
        if len(va) == 0 or len(vb) == 0:
            pw.append({"comparison": f"{ga} vs {gb}", "p_raw": np.nan})
            continue
        try:
            _, p_mw = mannwhitneyu(va, vb, alternative="two-sided")
        except Exception:
            p_mw = np.nan
        pw.append({"comparison": f"{ga} vs {gb}", "p_raw": float(p_mw)})
    valid_ps = [d["p_raw"] for d in pw if not np.isnan(d["p_raw"])]
    p_overall = min(valid_ps) if valid_ps else np.nan
    return p_overall, "Mann-Whitney U", pw


def _group_direction(score_vec: np.ndarray, group_labels: np.ndarray,
                     groups: list) -> tuple:
    """Which group has the higher median class score (direction), and the
    median difference. Independent of any PCA/loading sign."""
    meds = {g: float(np.median(score_vec[group_labels == g]))
            for g in groups if np.any(group_labels == g)}
    if len(meds) < 2:
        return "NA", float("nan")
    hi = max(meds, key=meds.get); lo = min(meds, key=meds.get)
    return hi, meds[hi] - meds[lo]


def _power_diagnostics(cls_label, member_names, member_vecs, score_vec,
                       group_labels, groups, n_samp, scoring_method, min_metabolites,
                       stat_test) -> dict:
    """Confirmatory checks that a class-level signal is a genuine aggregation
    power-gain rather than a few strong members or an artifact."""
    gl = np.asarray(group_labels)
    p_class, _, _ = _run_stat(score_vec, gl, groups, stat_test)

    member_p = []
    for v in member_vecs:
        p_m, _, _ = _run_stat(np.asarray(v), gl, groups, stat_test)
        member_p.append(p_m)
    valid = [(nm, p) for nm, p in zip(member_names, member_p)
             if p is not None and not np.isnan(p)]
    best_name, best_p = min(valid, key=lambda t: t[1]) if valid else ("NA", float("nan"))
    gain = ("YES" if (not np.isnan(p_class) and not np.isnan(best_p)
                      and p_class < best_p) else "NO")

    sig_idx = [i for i, p in enumerate(member_p)
               if p is not None and not np.isnan(p) and p < MEMBER_SIG_ALPHA]
    n_sig = len(sig_idx)
    nonsig = [i for i in range(len(member_vecs)) if i not in sig_idx]

    if n_sig == 0:
        p_leaveout, coord = float("nan"), "n/a (no significant members)"
    elif len(nonsig) == 0:
        p_leaveout, coord = float("nan"), "n/a (all members significant)"
    else:
        red_vec = compute_class_score([member_names[i] for i in nonsig],
                                      [member_vecs[i] for i in nonsig], n_samp,
                                      scoring_method, min_metabolites)
        p_leaveout, _, _ = _run_stat(red_vec, gl, groups, stat_test)
        coord = ("YES - survives removing significant members"
                 if (not np.isnan(p_leaveout) and p_leaveout < MEMBER_SIG_ALPHA)
                 else "NO - driven by significant members")

    corrs = [abs(_pairwise_corr(np.asarray(v), score_vec, CORR_METHOD)) for v in member_vecs]
    corrs = [c for c in corrs if not np.isnan(c)]
    max_corr = max(corrs) if corrs else float("nan")
    n_strong = sum(1 for c in corrs if c >= 0.5)
    hi_group, med_diff = _group_direction(score_vec, gl, groups)

    if n_sig == 0:
        label = "No individual support (validate / possible confounder)"
    elif coord.startswith("YES"):
        label = "Coordinated - aggregation power gain"
    elif coord.startswith("NO"):
        label = "Driven by few significant members"
    else:
        label = "All members individually significant"

    return {
        "Chemical class": cls_label, "N members": len(member_vecs),
        "Higher in": hi_group,
        "Median score diff": (round(float(med_diff), 3) if not np.isnan(med_diff) else "NA"),
        "Class score p": _fmt_p(p_class), "Best member p": _fmt_p(best_p),
        "Best member": best_name, "Aggregation gain (class<best)": gain,
        f"N members sig (p<{MEMBER_SIG_ALPHA})": n_sig,
        "Leave-sig-out p": _fmt_p(p_leaveout), "Coordinated signal": coord,
        "Max member score corr": _fmt_p(max_corr), "N members corr>=0.5": n_strong,
        "Interpretation": label,
    }


def _fmt_p(v):
    """p/q value as a float (rounded), or 'NA' for NaN/None."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "NA"
    return float(round(v, 6)) if v >= 1e-4 else float(f"{v:.6e}")


# ---------------------------------------------------------------------------
# Sample filtering
# ---------------------------------------------------------------------------
def _apply_filters(sample_ids: list, metadata: dict, X: np.ndarray,
                   filters: list) -> tuple:
    """Keep or drop samples by (already-harmonised) metadata value."""
    if not filters:
        return sample_ids, metadata, X
    mask = [True] * len(sample_ids)
    for flt in filters:
        factor = flt.get("factor", "")
        values = metadata.get(factor)
        if values is None:
            continue
        if "keep" in flt:
            allowed = set(flt["keep"])
            for i, v in enumerate(values):
                if v not in allowed:
                    mask[i] = False
        elif "exclude" in flt:
            excluded = set(flt["exclude"])
            for i, v in enumerate(values):
                if v in excluded:
                    mask[i] = False
    keep_idx = [i for i, k in enumerate(mask) if k]
    if len(keep_idx) == len(sample_ids):
        return sample_ids, metadata, X
    sample_ids = [sample_ids[i] for i in keep_idx]
    metadata = {fn: [fv[i] for i in keep_idx] for fn, fv in metadata.items()}
    X = X[:, keep_idx]
    return sample_ids, metadata, X


# ---------------------------------------------------------------------------
# Per-class statistics table
# ---------------------------------------------------------------------------
def class_statistics(per_class, group_labels, groups, stat_test, q_threshold):
    """Build the per-class significance table (p, q, significant, direction,
    effect) for one dataset. ``per_class`` is a list of
    (class, score_vec, member_names, member_vecs, n_features)."""
    rows, ps = [], []
    multi = len(groups) > 2
    for cls, score_vec, names_cls, vecs_cls, n_feat in per_class:
        p, _test, pairwise = _run_stat(score_vec, group_labels, groups, stat_test)
        hi, eff = _group_direction(score_vec, group_labels, groups)
        ps.append(p)
        row = {"Chemical class": cls, "n": n_feat, "p": _fmt_p(p),
               "Higher in": hi,
               "Effect (median diff)": (round(float(eff), 3) if not np.isnan(eff) else "NA")}
        if multi:
            for pw in pairwise:
                row[f"p ({pw['comparison']})"] = _fmt_p(pw["p_raw"])
        rows.append(row)
    qs = _bh_correct(ps)
    for row, q in zip(rows, qs):
        row["q (BH-FDR)"] = _fmt_p(q)
        row["Significant"] = "Yes" if (not np.isnan(q) and q < q_threshold) else "No"
    cols = ["Chemical class", "n", "p", "q (BH-FDR)", "Significant",
            "Higher in", "Effect (median diff)"]
    if rows:
        cols += [c for c in rows[0] if c.startswith("p (")]
    df = pd.DataFrame(rows)
    return df[[c for c in cols if c in df.columns]] if not df.empty else df


def integrated_class_statistics(matrix: pd.DataFrame, metadata: dict, config,
                            per_dataset_stats: dict) -> pd.DataFrame:
    """Significance test for each class on the integrated matrix, by the harmonised
    primary factor (the companion to a loading plot), plus cross-dataset
    reproducibility taken from the per-dataset stats.

    matrix            : classes x samples (merged, output-scaled)
    metadata          : {factor: value per merged sample}
    per_dataset_stats : {dataset_name: per-dataset stats DataFrame (or None)}
    """
    n_samp = matrix.shape[1]
    group_labels = np.array(metadata.get(config.primary_factor, [""] * n_samp))
    groups = sorted(set(group_labels.tolist()))
    if matrix.empty or len(groups) < 2:
        return None

    multi = len(groups) > 2
    rows, ps = [], []
    for cls in matrix.index:
        sv = matrix.loc[cls].values.astype(float)
        p, _test, pairwise = _run_stat(sv, group_labels, groups, config.stat_test)
        hi, eff = _group_direction(sv, group_labels, groups)
        ps.append(p)
        row = {"Chemical class": cls, "p": _fmt_p(p), "Higher in": hi,
               "Effect (median diff)": (round(float(eff), 3) if not np.isnan(eff) else "NA")}
        if multi:
            for pw in pairwise:
                row[f"p ({pw['comparison']})"] = _fmt_p(pw["p_raw"])
        rows.append(row)
    qs = _bh_correct(ps)
    for row, q in zip(rows, qs):
        row["q (BH-FDR)"] = _fmt_p(q)
        row["Significant"] = "Yes" if (not np.isnan(q) and q < config.q_threshold) else "No"

    # reproducibility across datasets (from the per-dataset stats tables)
    for row in rows:
        cls = row["Chemical class"]
        appears, sig, dirs = [], 0, []
        for name, sdf in per_dataset_stats.items():
            if sdf is None or sdf.empty:
                continue
            sub = sdf[sdf["Chemical class"] == cls]
            if sub.empty:
                continue
            appears.append(name)
            if sub.iloc[0]["Significant"] == "Yes":
                sig += 1
            dirs.append(sub.iloc[0]["Higher in"])
        row["Reproducibility (sig in datasets)"] = f"{sig}/{len(appears)}" if appears else "0/0"
        nz = [d for d in dirs if d not in ("NA", None, "")]
        row["Direction consistent"] = ("Yes" if (nz and len(set(nz)) == 1)
                                       else ("No" if nz else "NA"))

    cols = ["Chemical class", "p", "q (BH-FDR)", "Significant", "Higher in",
            "Effect (median diff)", "Reproducibility (sig in datasets)",
            "Direction consistent"]
    if rows:
        cols += [c for c in rows[0] if c.startswith("p (")]
    df = pd.DataFrame(rows)
    return df[[c for c in cols if c in df.columns]]


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def score_dataset(ds: Dataset, config, skip_log2: bool = False,
                  filters: List[dict] = None) -> ScoredDataset:
    label_map = config.label_map or {}
    metadata = {fn: [label_map.get(str(v).strip(), str(v).strip()) for v in vals]
                for fn, vals in ds.metadata.items()}
    sample_ids = list(ds.samples)
    metabolites = list(ds.intensities.index)
    X = ds.intensities.values.astype(float)

    sample_ids, metadata, X = _apply_filters(sample_ids, metadata, X, filters or [])
    X_proc = _preprocess_matrix(X, config.imputation_method, config.zscore_scope, skip_log2)

    class_map = defaultdict(list)
    for i, m in enumerate(metabolites):
        cls = str(ds.chemical_class.get(m, "")).strip()
        if cls and cls not in SKIP_CLASSES and cls.lower() != "nan":
            class_map[cls].append(i)

    n_samp = len(sample_ids)
    scores, per_class = {}, []
    for cls in sorted(class_map):
        idxs = class_map[cls]
        names_cls = [metabolites[i] for i in idxs]
        vecs_cls = [X_proc[i, :].copy() for i in idxs]
        score_vec = compute_class_score(names_cls, vecs_cls, n_samp,
                                        config.scoring_method, config.min_metabolites)
        scores[cls] = score_vec
        per_class.append((cls, score_vec, names_cls, vecs_cls, len(idxs)))

    scores_df = (pd.DataFrame(scores, index=sample_ids).T if scores
                 else pd.DataFrame(index=[], columns=sample_ids, dtype=float))

    # per-class significance test (this dataset), by the primary factor
    group_labels = np.array(metadata.get(config.primary_factor, [""] * n_samp))
    groups = sorted(set(group_labels.tolist()))
    stats_df = (class_statistics(per_class, group_labels, groups,
                                 config.stat_test, config.q_threshold)
                if per_class and len(groups) >= 2 else None)

    power_df = None
    if getattr(config, "power_diagnostics", False) and per_class and len(groups) >= 2:
        power_df = pd.DataFrame([
            _power_diagnostics(cls, names_cls, vecs_cls, score_vec, group_labels,
                               groups, n_samp, config.scoring_method,
                               config.min_metabolites, config.stat_test)
            for cls, score_vec, names_cls, vecs_cls, _ in per_class])

    return ScoredDataset(name=ds.name, samples=sample_ids, metadata=metadata,
                         scores=scores_df, stats=stats_df, power=power_df)


def run(datasets: Dict[str, Dataset], config,
        skip_log2_map: Dict[str, bool] = None) -> Dict[str, ScoredDataset]:
    """Score every dataset, returning one ScoredDataset each.

    ``skip_log2_map`` (name -> bool), when given, decides the log2 transform per
    dataset; the pipeline builds it from the explicit config plus auto-detection.
    Without it, each dataset falls back to its own ``skip_log2`` config flag.
    """
    per_dataset = {d.name: d for d in config.datasets}
    skip_log2_map = skip_log2_map or {}
    out = {}
    for name, ds in datasets.items():
        dcfg = per_dataset.get(name)
        skip = skip_log2_map.get(name, bool(getattr(dcfg, "skip_log2", False)))
        out[name] = score_dataset(
            ds, config,
            skip_log2=skip,
            filters=(getattr(dcfg, "filters", None) or []))
    return out
