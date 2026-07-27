"""
Stage 2 (ChEBI DAG) - chemical class assignment
===============================================
Builds the ChEBI ontology into a directed acyclic graph, computes node depths by
longest path from the root, and assigns each metabolite to the deepest ancestor
at the chosen depth that is shared across the datasets. Charged species are
normalised to their neutral parent first, and a multi-stage rescue reaches
metabolites that would otherwise stay unassigned.

Reads a dataset's ChEBI IDs; writes the chemical class for each metabolite.
Depth and pipeline mode come from the run config; the settings below are fixed
and documented in README.md.

References
----------
  Savage, S.R. et al. (2019) 'Graph algorithms for condensing and consolidating
    gene set analysis results', Molecular & Cellular Proteomics, 18(8 Suppl 1),
    pp. S141-S152.
"""

# --- Fixed algorithm settings (see README.md) ---------------
DEPTH_SCORE_CEILING = 12.0                 # legacy depth-score ceiling (inert at a single depth)
MAX_RESCUE_STEPS = 3                        # max levels the Stage-A/B rescue may climb
NORMALISE_CHARGE_STATES = True             # map charged species to their neutral parent first
ABSORB_INTO_CLASS_MAX_STEPS = 1            # steps a specific species may climb into its parent class
DEEP_RESCUE_ENABLED = True                 # second-chance rescue for deep-but-unshared metabolites
DEEP_RESCUE_MAX_STEPS = 2
DEPTH_PROMOTION_ENABLED = True             # promote shallow assignments to deeper shared classes
DEPTH_PROMOTION_SCOPE = 2
DEPTH_PROMOTION_MIN_CLASS_MEMBERS = 3
SOFT_DEPTH_PROMOTION = True                # soft source-class guard during depth-promotion
COMPOUND_CONSISTENCY_ENABLED = True        # post-promotion cross-dataset compound reconciliation
_REDUNDANCY_MODE = "flag"                  # flag parent-child class overlap; never reassign
_REDUNDANCY_OVERLAP_THRESHOLD = 0.3

# The canonical URL and downloader live in sscca.chem_lookup; re-exported here
# for backward compatibility.
from ..chem_lookup import CHEBI_OBO_URL  # noqa: E402,F401

# --- Set per run by run() from the run config --------------------------------
DATASET_NAMES = []
MIN_DEPTH_RANGE = range(11, 12)            # single fixed depth (run() sets it from config.chebi_depth)
MIN_CLASS_SIZE = 2
PIPELINE_MODE = "dynamic"                  # "dynamic" | integer
_MIN_DATASETS_FOR_SHARED_CLASS = len(DATASET_NAMES)


import os
import sys
import urllib.request
import warnings
import itertools
from collections import defaultdict, Counter

import numpy as np
import pandas as pd
import networkx as nx
import pronto
from pathlib import Path
from ..dataflow import Dataset

warnings.filterwarnings("ignore")


# -----------------------------------------------------------------------------
# HELPER: CONSOLE LOGGING
# -----------------------------------------------------------------------------

def log(msg, level="INFO"):
    prefix = {"INFO": "[ INFO ]", "WARN": "[ WARN ]",
               "OK":   "[  OK  ]", "ERR":  "[ ERR  ]"}.get(level, "[     ]")
    print(f"{prefix} {msg}", flush=True)


# -----------------------------------------------------------------------------
# HELPER: MODE DETECTION
# -----------------------------------------------------------------------------

def is_grouping_mode() -> bool:
    """
    Return True when PIPELINE_MODE is a plain integer (class-grouping pipeline).
    Guards against isinstance(True, int) == True by explicitly excluding bool.
    """
    return isinstance(PIPELINE_MODE, int) and not isinstance(PIPELINE_MODE, bool)


def _min_class_size() -> int:
    """
    Return the effective PIPELINE_MODE threshold.
    Only meaningful when is_grouping_mode() is True.
    """
    return int(PIPELINE_MODE) if is_grouping_mode() else 1


def _mode_description() -> str:
    """
    Short, human-readable label for the active pipeline mode, used in
    figure titles and report headers.  Designed to read cleanly without
    nested parentheses or implementation jargon.
    """
    if is_grouping_mode():
        return f"Grouping mode (k={_min_class_size()})"
    return "Dynamic mode"


# Public alias: v2's figure and report code calls ``mode_description()`` (no
# leading underscore).  Keeping both names lets ported code work unchanged.
def mode_description() -> str:
    return _mode_description()


# -----------------------------------------------------------------------------
# HELPER: BEST-DEPTH SELECTION WITH TIE-BREAK
# -----------------------------------------------------------------------------

def _best_depth_from_rows(summary_rows: list) -> int:
    """
    Select the best min_depth from a list of summary dicts, each containing
    'min_depth' and 'Score' keys.

    Tie-break rule: when multiple depths share the highest score, the HIGHEST
    min_depth (most specific) is preferred.  This is applied consistently in
    main(), build_excel_report(), and build_comparison_report().
    """
    best_score = max(r["Score"] for r in summary_rows)
    candidates = [r for r in summary_rows if r["Score"] == best_score]
    return max(c["min_depth"] for c in candidates)




# -----------------------------------------------------------------------------
# MODULE 1 - CHEBI OBO DOWNLOAD AND DAG CONSTRUCTION
# -----------------------------------------------------------------------------

def download_chebi_obo(path: str, url: str = None) -> None:
    """Backward-compatible wrapper around the shared downloader in chem_lookup.

    The ``url`` argument is ignored (the canonical mirrors live in chem_lookup);
    kept so older callers of download_chebi_obo(path, url) still work.
    """
    from ..chem_lookup import download_obo
    if not download_obo(path, log_fn=log):
        raise FileNotFoundError(
            f"ChEBI OBO could not be found or downloaded at {path}. Download it "
            "from https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/ and set "
            "obo_path to its location.")


def build_chebi_dag(obo_path: str):
    """
    Parse ChEBI OBO into a directed graph (child -> parent edges = is_a).
    Also builds charge_redirect -- a dict mapping charged/deprotonated/
    zwitterionic ChEBI IDs to their neutral parent ChEBI IDs, parsed from
    is_conjugate_base_of and has_functional_parent relationship lines.
    Returns (dag, term_names, charge_redirect).
    """
    log("Parsing ChEBI OBO with pronto (this can take 1-2 minutes) ...")
    onto = pronto.Ontology(obo_path)
    log(f"Loaded {len(onto)} terms.", "OK")
    dag = nx.DiGraph()
    term_names     = {}
    charge_redirect: dict = {}          # charged_id -> neutral_parent_id

    # Relationship type IDs we care about for charge normalisation
    CONJ_BASE_TYPES = {"is_conjugate_base_of", "has_functional_parent"}

    for term in onto.terms():
        try:
            tid = int(term.id.replace("CHEBI:", ""))
        except ValueError:
            continue
        term_names[tid] = term.name or ""
        dag.add_node(tid, name=term.name or "")

        # is_a edges (existing behaviour)
        for parent in term.superclasses(distance=1, with_self=False):
            try:
                pid = int(parent.id.replace("CHEBI:", ""))
                dag.add_edge(tid, pid)
            except ValueError:
                continue

        # Charge-state redirect edges
        if NORMALISE_CHARGE_STATES:
            try:
                for rel in term.relationships:
                    rel_type = rel.id if hasattr(rel, "id") else str(rel)
                    if rel_type in CONJ_BASE_TYPES:
                        targets = term.relationships[rel]
                        for target in targets:
                            try:
                                nid = int(target.id.replace("CHEBI:", ""))
                                # Only store if neutral parent is different from self
                                if nid != tid:
                                    # Prefer is_conjugate_base_of over has_functional_parent
                                    # (don't overwrite a conjugate-base mapping)
                                    if tid not in charge_redirect or rel_type == "is_conjugate_base_of":
                                        charge_redirect[tid] = nid
                            except (ValueError, AttributeError):
                                continue
            except (AttributeError, TypeError):
                pass

    n_redirects = len(charge_redirect)
    log(f"DAG built: {dag.number_of_nodes():,} nodes, {dag.number_of_edges():,} edges.", "OK")
    if NORMALISE_CHARGE_STATES:
        log(f"  Charge-state redirect map: {n_redirects:,} entries "
            f"(is_conjugate_base_of / has_functional_parent).", "OK")
    return dag, term_names, charge_redirect


def compute_depths(dag: nx.DiGraph) -> dict:
    """
    Compute the LONGEST-PATH depth for every node in the DAG.

    The DAG has edges child -> parent (i.e. is_a direction).
    We want depth(X) = length of the longest path from any root DOWN to X,
    where roots are nodes with no parents (dag.out_degree == 0).

    Longest-path in a DAG is computed via topological sort on the REVERSED
    graph (root -> children direction), then dynamic programming:
        depth[node] = max(depth[parent] + 1 for parent in parents)  (root = 0)

    This guarantees monotonicity:
        if B is an ancestor of A  ->  depth(B) <= depth(A)
    and therefore Steps_climbed = Original_depth - Assigned_depth >= 0 always.

    Note: shortest-path depth does NOT satisfy this guarantee -- a node can
    have a shorter alternative path to root via a different branch, producing
    a shorter depth than some of its ancestors and yielding negative
    Steps_climbed values.  Longest-path depth is required for correctness.
    """
    log("Computing longest-path node depths (topological sort) ...")

    # Work on the reversed graph: edges go root -> children
    rev = dag.reverse(copy=True)

    # Topological order on rev gives roots first
    try:
        topo = list(nx.topological_sort(rev))
    except nx.NetworkXUnfeasible:
        log("  DAG has cycles -- falling back to shortest-path depths.", "WARN")
        roots = [n for n in dag.nodes if dag.out_degree(n) == 0]
        return dict(nx.multi_source_dijkstra_path_length(rev, roots, weight=None))

    depths: dict = {}
    roots = {n for n in dag.nodes if dag.out_degree(n) == 0}

    for node in topo:
        if node in roots:
            depths[node] = 0
        else:
            # In rev, predecessors of node are its parents in the original DAG
            # (i.e. nodes one step closer to root)
            preds = list(rev.predecessors(node))
            if preds:
                depths[node] = max(depths.get(p, 0) for p in preds) + 1
            else:
                depths[node] = 0   # disconnected node

    log(f"Depth range: {min(depths.values())} - {max(depths.values())}", "OK")
    return depths




# -----------------------------------------------------------------------------
# MODULE 2 - CSV PARSING
# -----------------------------------------------------------------------------



# -----------------------------------------------------------------------------
# MODULE 3 - ANCESTOR CLIMBING AND CLASS ASSIGNMENT
# -----------------------------------------------------------------------------

def get_ancestors_with_depths(node: int, dag: nx.DiGraph, depths: dict) -> list:
    if node not in dag:
        return []
    parent_chain = nx.descendants(dag, node)
    parent_chain.add(node)
    result = [(a, depths.get(a, 0)) for a in parent_chain if a in depths]
    result.sort(key=lambda x: x[1], reverse=True)
    return result


def assign_class(chebi_id: int, upper_class_id: int,
                 dag: nx.DiGraph, depths: dict, min_depth: int,
                 charge_redirect: dict = None) -> tuple:
    """
    Assign a chemical class to a metabolite given its ChEBI ID(s).
    Applies charge_redirect (is_conjugate_base_of / has_functional_parent)
    before DAG climbing, so charged forms start from their neutral parent node.
    """
    # Redirect charged nodes to neutral parent before anything else
    if charge_redirect:
        if chebi_id is not None and chebi_id in charge_redirect:
            chebi_id = charge_redirect[chebi_id]
        if upper_class_id is not None and upper_class_id in charge_redirect:
            upper_class_id = charge_redirect[upper_class_id]

    start = None
    if chebi_id is not None and chebi_id in dag:
        start = chebi_id
    elif upper_class_id is not None and upper_class_id in dag:
        start = upper_class_id
    if start is None:
        return None, None
    ancestors = get_ancestors_with_depths(start, dag, depths)
    for anc_id, anc_depth in ancestors:
        if anc_depth >= min_depth:
            return anc_id, anc_depth
    return None, None


def _get_original_depth(chebi_id, upper_class_id, dag, depths):
    """Return the depth of the raw input ChEBI node (before any climbing)."""
    if chebi_id is not None and chebi_id in depths:
        return depths[chebi_id]
    if upper_class_id is not None and upper_class_id in depths:
        return depths[upper_class_id]
    return None


def assign_classes_for_dataset(data_df: pd.DataFrame, dag: nx.DiGraph,
                                depths: dict, term_names: dict,
                                min_depth: int, dataset_name: str,
                                charge_redirect: dict = None) -> pd.DataFrame:
    records = []
    for _, row in data_df.iterrows():
        cid = row["ChEBI_ID_int"]
        uid = row["UpperClass_ChEBI_int"]
        # Apply charge redirect for original depth tracking too
        cid_for_depth = charge_redirect.get(cid, cid) if charge_redirect and cid else cid
        uid_for_depth = charge_redirect.get(uid, uid) if charge_redirect and uid else uid
        assigned_id, assigned_depth = assign_class(
            cid, uid, dag, depths, min_depth, charge_redirect=charge_redirect)
        assigned_name = term_names.get(assigned_id, "Unknown") if assigned_id else None
        orig_depth    = _get_original_depth(cid_for_depth, uid_for_depth, dag, depths)
        if orig_depth is not None and assigned_depth is not None:
            steps_climbed = int(orig_depth) - int(assigned_depth)
        else:
            steps_climbed = None
        records.append({
            "Metabolite_name":           row["Metabolite_name"],
            "ChEBI_ID_int":              cid,
            "UpperClass_ChEBI_int":      uid,
            "Original_metabolite_depth": orig_depth,
            "Assigned_ChEBI_ID":         assigned_id,
            "Assigned_Class_Name":       assigned_name,
            "Assigned_Depth":            assigned_depth,
            "Steps_climbed":             steps_climbed,
            "Dataset":                   dataset_name,
        })
    return pd.DataFrame(records)


# -----------------------------------------------------------------------------
# MODULE 5 - SCORING AND GRID SEARCH
# -----------------------------------------------------------------------------

def compute_score(coverage: float, depth_vals,
                  max_depth_norm: float = DEPTH_SCORE_CEILING) -> float:
    """
    Score = Coverage × capped_mean / DEPTH_SCORE_CEILING

    depth_vals may be:
      - a list/sequence of individual assigned depths  (preferred)
      - a scalar mean depth (legacy path, kept for safety)

    The per-assignment cap prevents very deep outlier nodes from inflating
    the mean beyond what the normaliser represents.
    """
    if hasattr(depth_vals, "__iter__") and not isinstance(depth_vals, str):
        vals = list(depth_vals)
        if not vals:
            return 0.0
        capped_mean = sum(min(d, max_depth_norm) for d in vals) / len(vals)
    else:
        # scalar fallback
        capped_mean = min(float(depth_vals), max_depth_norm)
    return round(coverage * capped_mean / max_depth_norm, 6)


def _rescue_by_climbing(assignments: dict, all_class_ids: dict,
                        dag: nx.DiGraph, depths: dict, term_names: dict,
                        min_depth: int) -> tuple:
    """
    Two-stage rescue (Stage-A sibling-climb + Stage-B smart ancestor rescue)
    followed by a cleanup Stage-A pass.  Assignment_stage column is updated
    in-place on the assignment DataFrames.
    """
    all_sets = list(all_class_ids.values())
    if len(all_sets) < 2:
        return assignments, []

    dataset_names = list(assignments.keys())

    # -- STAGE A --------------------------------------------------------------
    shared_ids     = set.intersection(*all_sets)
    rescued_total_a = 0
    stage_a_pass    = 0

    while True:
        stage_a_pass   += 1
        rescued_this_pass = 0
        for ds_name, adf in assignments.items():
            if adf.empty:
                continue
            not_shared_mask = (
                adf["Assigned_ChEBI_ID"].notna() &
                ~adf["Assigned_ChEBI_ID"].isin(shared_ids)
            )
            not_shared   = adf[not_shared_mask].copy()
            rescued_here = 0
            for idx, row in not_shared.iterrows():
                assigned_id = row.get("Assigned_ChEBI_ID")
                start_id    = row.get("ChEBI_ID_int")
                upper_id    = row.get("UpperClass_ChEBI_int")
                node = None
                if assigned_id and not pd.isna(assigned_id) and int(assigned_id) in dag:
                    node = int(assigned_id)
                elif start_id and start_id in dag:
                    node = int(start_id)
                elif upper_id and upper_id in dag:
                    node = int(upper_id)
                if node is None:
                    continue
                ancestors = get_ancestors_with_depths(node, dag, depths)
                for anc_id, anc_depth in ancestors:
                    if anc_depth < min_depth:
                        break
                    if anc_id in shared_ids:
                        adf.at[idx, "Assigned_ChEBI_ID"]   = anc_id
                        adf.at[idx, "Assigned_Class_Name"]  = term_names.get(anc_id, "Unknown")
                        adf.at[idx, "Assigned_Depth"]       = float(anc_depth)
                        adf.at[idx, "Rescue_method"]        = "climbed_to_shared_ancestor"
                        adf.at[idx, "Assignment_stage"]     = "Stage-A"
                        orig_d = adf.at[idx, "Original_metabolite_depth"]
                        adf.at[idx, "Steps_climbed"] = (int(orig_d) - int(anc_depth)
                                                         if orig_d is not None else None)
                        rescued_here += 1
                        break
            if rescued_here:
                rescued_this_pass += rescued_here
                rescued_total_a   += rescued_here
                assignments[ds_name] = adf
                valid = adf[adf["Assigned_ChEBI_ID"].notna()]
                all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))
                shared_ids = set.intersection(*[all_class_ids[d] for d in dataset_names])
        if rescued_this_pass == 0:
            break

    if rescued_total_a:
        log(f"  Stage-A complete: {rescued_total_a} sibling-climb rescues "
            f"({stage_a_pass} pass{'es' if stage_a_pass>1 else ''})")

    # -- STAGE B --------------------------------------------------------------
    if MAX_RESCUE_STEPS <= 0:
        return assignments, []

    shared_ids = set.intersection(*[all_class_ids[ds] for ds in dataset_names])

    def _build_ancestor_pool(ds_name, adf):
        pool = {}
        for idx, row in adf[adf["Assigned_ChEBI_ID"].notna()].iterrows():
            current_id    = row.get("Assigned_ChEBI_ID")
            current_depth = row.get("Assigned_Depth", 0)
            if pd.isna(current_id) or pd.isna(current_depth):
                continue
            current_id    = int(current_id)
            current_depth = float(current_depth)
            if current_id not in dag:
                continue
            ancs = get_ancestors_with_depths(current_id, dag, depths)
            for anc_id, anc_depth in ancs:
                if anc_depth < min_depth:
                    break
                steps = current_depth - anc_depth
                if steps > MAX_RESCUE_STEPS:
                    break
                if anc_id not in pool:
                    pool[anc_id] = []
                pool[anc_id].append((str(row["Metabolite_name"]).strip(),
                                     current_depth, idx))
        return pool

    ancestor_pools = {ds: _build_ancestor_pool(ds, assignments[ds]) for ds in dataset_names}
    smart_rescue_log = []
    rescued_total_b  = 0

    for ds_name, adf in assignments.items():
        if adf.empty:
            continue
        not_shared_mask = (
            adf["Assigned_ChEBI_ID"].notna() &
            ~adf["Assigned_ChEBI_ID"].isin(shared_ids)
        )
        still_excluded = adf[not_shared_mask].copy()
        if still_excluded.empty:
            continue

        other_ds_names = [d for d in dataset_names if d != ds_name]

        for idx, row in still_excluded.iterrows():
            met_name      = str(row["Metabolite_name"]).strip()
            current_id    = row.get("Assigned_ChEBI_ID")
            current_depth = row.get("Assigned_Depth", 0)
            if pd.isna(current_id) or pd.isna(current_depth):
                continue
            current_id    = int(current_id)
            current_depth = float(current_depth)
            if current_id not in dag:
                continue

            ancs = get_ancestors_with_depths(current_id, dag, depths)
            found_rescue  = None
            ancs_with_self = [(current_id, current_depth)] + [
                (a, d) for a, d in ancs if a != current_id]

            for anc_id, anc_depth in ancs_with_self:
                if anc_depth < min_depth:
                    break
                steps_excl = current_depth - anc_depth
                if steps_excl > MAX_RESCUE_STEPS:
                    break

                all_others_reachable = True
                other_matches = {}
                for other_ds in other_ds_names:
                    hits = ancestor_pools.get(other_ds, {}).get(anc_id, [])
                    valid_hits = [(n, d, i) for (n, d, i) in hits
                                  if (d - anc_depth) <= MAX_RESCUE_STEPS]
                    if not valid_hits:
                        all_others_reachable = False
                        break
                    other_matches[other_ds] = valid_hits

                if all_others_reachable:
                    found_rescue = (anc_id, anc_depth, int(steps_excl), other_matches)
                    break

            if found_rescue is None:
                continue

            anc_id, anc_depth, steps_taken, other_matches = found_rescue
            anc_name = term_names.get(anc_id, "Unknown")

            adf.at[idx, "Assigned_ChEBI_ID"]  = anc_id
            adf.at[idx, "Assigned_Class_Name"] = anc_name
            adf.at[idx, "Assigned_Depth"]      = float(anc_depth)
            adf.at[idx, "Rescue_method"]       = f"smart_rescue_{steps_taken}steps"
            adf.at[idx, "Assignment_stage"]    = "Stage-B"
            orig_d = adf.at[idx, "Original_metabolite_depth"]
            adf.at[idx, "Steps_climbed"] = (int(orig_d) - int(anc_depth)
                                             if orig_d is not None else None)
            rescued_total_b += 1

            log(f"    Smart rescue: '{met_name}' -> '{anc_name}' (d={anc_depth}, "
                f"+{steps_taken} step{'s' if steps_taken>1 else ''})")

            smart_rescue_log.append({
                "Trigger_dataset":       ds_name,
                "Excluded_metabolite":   met_name,
                "Original_class":        term_names.get(current_id, "?"),
                "Original_depth":        current_depth,
                "Shared_ancestor":       anc_name,
                "Shared_ancestor_depth": anc_depth,
                "Steps_climbed":         steps_taken,
                "Matched_by":            "; ".join(
                    f"{other_ds}: {', '.join(n for n,d,i in hits[:3])}"
                    for other_ds, hits in other_matches.items()),
            })

            for other_ds, hits in other_matches.items():
                other_adf = assignments[other_ds]
                for match_name, match_depth, match_idx in hits:
                    orig_id   = other_adf.at[match_idx, "Assigned_ChEBI_ID"]
                    orig_name = other_adf.at[match_idx, "Assigned_Class_Name"]
                    if int(orig_id) == anc_id:
                        continue
                    other_adf.at[match_idx, "Assigned_ChEBI_ID"]  = anc_id
                    other_adf.at[match_idx, "Assigned_Class_Name"] = anc_name
                    other_adf.at[match_idx, "Assigned_Depth"]      = float(anc_depth)
                    other_adf.at[match_idx, "Rescue_method"]       = (
                        f"pulled_up_for_smart_rescue_of_{met_name[:30]}")
                    other_adf.at[match_idx, "Assignment_stage"]    = "Stage-B"
                    other_orig_d = other_adf.at[match_idx, "Original_metabolite_depth"]
                    other_adf.at[match_idx, "Steps_climbed"] = (
                        int(other_orig_d) - int(anc_depth) if other_orig_d is not None else None)
                    smart_rescue_log.append({
                        "Trigger_dataset":       ds_name,
                        "Excluded_metabolite":   f"(re-assigned to match rescue of {met_name})",
                        "Original_class":        str(orig_name),
                        "Original_depth":        match_depth,
                        "Shared_ancestor":       anc_name,
                        "Shared_ancestor_depth": anc_depth,
                        "Steps_climbed":         int(match_depth - anc_depth),
                        "Matched_by":            f"{other_ds}: {match_name}",
                    })
                assignments[other_ds] = other_adf
                valid = other_adf[other_adf["Assigned_ChEBI_ID"].notna()]
                all_class_ids[other_ds] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

        assignments[ds_name] = adf
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))
        shared_ids = set.intersection(*[all_class_ids[d] for d in dataset_names])

    if rescued_total_b:
        log(f"  Stage-B smart rescue complete: {rescued_total_b} metabolites rescued "
            f"({len(smart_rescue_log)} total re-assignments)", "OK")

    # -- STAGE A CLEANUP -------------------------------------------------------
    shared_ids    = set.intersection(*[all_class_ids[ds] for ds in dataset_names])
    cleanup_total = 0
    cleanup_pass  = 0

    while True:
        cleanup_pass += 1
        rescued_this_cleanup = 0
        for ds_name, adf in assignments.items():
            if adf.empty:
                continue
            not_shared_mask = (
                adf["Assigned_ChEBI_ID"].notna() &
                ~adf["Assigned_ChEBI_ID"].isin(shared_ids)
            )
            not_shared   = adf[not_shared_mask].copy()
            rescued_here = 0
            for idx, row in not_shared.iterrows():
                assigned_id = row.get("Assigned_ChEBI_ID")
                start_id    = row.get("ChEBI_ID_int")
                upper_id    = row.get("UpperClass_ChEBI_int")
                node = None
                if assigned_id and not pd.isna(assigned_id) and int(assigned_id) in dag:
                    node = int(assigned_id)
                elif start_id and start_id in dag:
                    node = int(start_id)
                elif upper_id and upper_id in dag:
                    node = int(upper_id)
                if node is None:
                    continue
                ancestors = get_ancestors_with_depths(node, dag, depths)
                for anc_id, anc_depth in ancestors:
                    if anc_depth < min_depth:
                        break
                    if anc_id in shared_ids:
                        adf.at[idx, "Assigned_ChEBI_ID"]  = anc_id
                        adf.at[idx, "Assigned_Class_Name"] = term_names.get(anc_id, "Unknown")
                        adf.at[idx, "Assigned_Depth"]      = float(anc_depth)
                        adf.at[idx, "Rescue_method"]       = "climbed_to_shared_ancestor"
                        adf.at[idx, "Assignment_stage"]    = "cleanup-A"
                        orig_d = adf.at[idx, "Original_metabolite_depth"]
                        adf.at[idx, "Steps_climbed"] = (int(orig_d) - int(anc_depth)
                                                         if orig_d is not None else None)
                        rescued_here += 1
                        break
            if rescued_here:
                rescued_this_cleanup += rescued_here
                cleanup_total        += rescued_here
                assignments[ds_name]  = adf
                valid = adf[adf["Assigned_ChEBI_ID"].notna()]
                all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))
                shared_ids = set.intersection(*[all_class_ids[d] for d in dataset_names])
        if rescued_this_cleanup == 0:
            break

    if cleanup_total:
        log(f"  Stage-A cleanup: {cleanup_total} metabolites rescued after Stage B "
            f"({cleanup_pass} pass{'es' if cleanup_pass>1 else ''})", "OK")

    return assignments, smart_rescue_log


def _shared_classes(all_class_ids: dict, dataset_names: list, min_datasets: int) -> set:
    """
    Return the set of class IDs present in at least min_datasets of the
    per-dataset class-ID sets.  When min_datasets == len(dataset_names) this
    is identical to set.intersection (strict all-datasets rule).
    When min_datasets == 2 any two datasets sharing a class makes it 'shared'.
    """
    from collections import Counter
    counts = Counter()
    for ds in dataset_names:
        for cid in all_class_ids.get(ds, set()):
            counts[cid] += 1
    return {cid for cid, n in counts.items() if n >= min_datasets}


def _shared_classes_strict(all_class_ids: dict, dataset_names: list, n_total: int) -> set:
    """
    Strict all-datasets rule: classes present in EXACTLY n_total (== all)
    of the per-dataset class-ID sets.  Equivalent to set.intersection.
    """
    from collections import Counter
    counts = Counter()
    for ds in dataset_names:
        for cid in all_class_ids.get(ds, set()):
            counts[cid] += 1
    return {cid for cid, n in counts.items() if n == n_total}


def run_grid_search(datasets, dag, depths, term_names, charge_redirect=None):
    summary_rows = []
    depth_results = {}
    total_metabolites_all = sum(len(d[2]) for d in datasets)

    for min_depth in MIN_DEPTH_RANGE:
        log(f"  Testing min_depth = {min_depth} ...")
        assignments   = {}
        all_class_ids = {}
        depth_vals    = []

        for ds_name, meta_df, data_df, sample_cols in datasets:
            adf = assign_classes_for_dataset(
                data_df, dag, depths, term_names,
                min_depth, ds_name, charge_redirect=charge_redirect)
            adf["Rescue_method"]    = "direct"
            adf["Assignment_stage"] = "direct"
            assignments[ds_name]   = adf
            valid = adf[adf["Assigned_ChEBI_ID"].notna()]
            all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))
            depth_vals.extend(valid["Assigned_Depth"].dropna().tolist())

        smart_log = []
        if len(datasets) > 1:
            assignments, smart_log = _rescue_by_climbing(
                assignments, all_class_ids, dag, depths, term_names, min_depth)

        all_sets      = list(all_class_ids.values())
        dataset_names = list(assignments.keys())
        n_total_ds    = len(dataset_names)
        cross_dataset_min   = _shared_classes(all_class_ids, dataset_names,
                                              _MIN_DATASETS_FOR_SHARED_CLASS)
        cross_dataset_all   = _shared_classes_strict(all_class_ids, dataset_names, n_total_ds)
        union_classes = set.union(*all_sets) if all_sets else set()

        all_adf   = pd.concat(list(assignments.values()), ignore_index=True)
        valid_all = all_adf[all_adf["Assigned_ChEBI_ID"].notna()]
        class_counts      = valid_all.groupby("Assigned_ChEBI_ID")["Metabolite_name"].count()
        valid_classes     = int((class_counts >= _min_class_size()).sum())
        singleton_classes = int((class_counts < _min_class_size()).sum())

        depth_vals = valid_all["Assigned_Depth"].dropna().tolist()
        total_assigned = len(valid_all)
        coverage       = total_assigned / total_metabolites_all if total_metabolites_all > 0 else 0.0
        mean_depth     = float(np.mean(depth_vals)) if depth_vals else 0.0
        score          = compute_score(coverage, depth_vals)

        if "Rescue_method" in all_adf.columns:
            rescued_count = int(
                all_adf["Rescue_method"].str.startswith("climbed_to_shared_ancestor").sum() +
                all_adf["Rescue_method"].str.startswith("smart_rescue_").sum()
            )
        else:
            rescued_count = 0

        summary_rows.append({
            "min_depth":                  min_depth,
            "Total_metabolites":          total_metabolites_all,
            "Total_assigned":             total_assigned,
            "Rescued_by_climbing":        rescued_count,
            "Coverage (%)":               round(coverage * 100, 2),
            "Distinct_classes":           len(union_classes),
            "Valid_classes (>=min_size)": valid_classes,
            "Singleton_classes":          singleton_classes,
            "Shared_all_datasets_n":      len(cross_dataset_all),
            "Shared_min_required_n":      len(cross_dataset_min),
            "Mean_assigned_depth":        round(mean_depth, 3),
            "Score":                      score,
        })
        depth_results[min_depth] = {
            "assignments":      assignments,
            "all_class_ids":    all_class_ids,
            "smart_rescue_log": smart_log,
        }

    return summary_rows, depth_results



# -----------------------------------------------------------------------------
# MODULE 5a - DEEP-EXCLUDED METABOLITE RESCUE
# -----------------------------------------------------------------------------

def rescue_deep_excluded(assignments: dict, all_class_ids: dict,
                         dag, depths: dict, term_names: dict,
                         min_depth: int, extra_steps: int = 2) -> tuple:
    """
    Second-chance rescue for metabolites that are excluded at best_depth but
    whose own ChEBI node sits AT OR ABOVE min_depth (i.e. they are genuinely
    specific annotations, not shallow ones that simply cannot reach min_depth).

    These "deep-excluded" metabolites failed the normal rescue because no
    shared class ancestor exists within MAX_RESCUE_STEPS.  This function
    extends the search by DEEP_RESCUE_MAX_STEPS levels above the current
    shared pool and checks all other datasets for a matching class there.

    A metabolite is rescued here only if:
      1. Its own Assigned_ChEBI_ID is NOT in the cross-dataset shared pool, AND
      2. Its Original_metabolite_depth >= min_depth (it is genuinely deep), AND
      3. An ancestor exists within extra_steps of the ASSIGNED node that is
         present (as an assigned class) in every other dataset.

    Returns
    -------
    assignments     : dict  (updated in-place)
    all_class_ids   : dict  (updated)
    deep_rescue_log : list[dict]  -- one record per rescued metabolite
    """
    dataset_names  = list(assignments.keys())
    if len(dataset_names) < 2:
        return assignments, all_class_ids, []

    # Refresh shared pool
    shared_ids = set.intersection(*[all_class_ids[ds] for ds in dataset_names])

    # Build a per-dataset lookup: class_id -> list of metabolite names that
    # landed on it (used to verify the other datasets have this class populated)
    ds_class_members: dict = {}
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        ds_class_members[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    deep_rescue_log = []
    total_rescued   = 0

    for ds_name, adf in assignments.items():
        if adf.empty:
            continue

        other_ds_names = [d for d in dataset_names if d != ds_name]

        # Identify deep-excluded rows: assigned but NOT in shared pool AND
        # original depth >= min_depth
        excl_mask = (
            adf["Assigned_ChEBI_ID"].notna() &
            ~adf["Assigned_ChEBI_ID"].isin(shared_ids)
        )
        excl_rows = adf[excl_mask].copy()

        for idx, row in excl_rows.iterrows():
            orig_depth = row.get("Original_metabolite_depth")
            if orig_depth is None or pd.isna(orig_depth):
                continue
            if int(orig_depth) < min_depth:
                continue  # genuinely shallow -- not eligible for deep rescue

            assigned_id = row.get("Assigned_ChEBI_ID")
            if assigned_id is None or pd.isna(assigned_id):
                continue
            assigned_id    = int(assigned_id)
            assigned_depth = float(row.get("Assigned_Depth", 0))
            met_name       = str(row["Metabolite_name"]).strip()

            # Walk ancestors up to extra_steps above the assigned node
            if assigned_id not in dag:
                continue
            ancs = get_ancestors_with_depths(assigned_id, dag, depths)

            found = None
            for anc_id, anc_depth in ancs:
                steps = assigned_depth - anc_depth
                if steps > extra_steps:
                    break
                if steps < 0:
                    continue
                # Check: is anc_id present as an assigned class in ALL other datasets?
                if all(anc_id in ds_class_members.get(od, set()) for od in other_ds_names):
                    found = (anc_id, anc_depth, int(steps))
                    break

            if found is None:
                continue

            anc_id, anc_depth, steps_taken = found
            anc_name = term_names.get(anc_id, "Unknown")

            adf.at[idx, "Assigned_ChEBI_ID"]  = anc_id
            adf.at[idx, "Assigned_Class_Name"] = anc_name
            adf.at[idx, "Assigned_Depth"]      = float(anc_depth)
            adf.at[idx, "Rescue_method"]       = f"deep_rescue_{steps_taken}steps"
            adf.at[idx, "Assignment_stage"]    = "post-deep-rescue"
            adf.at[idx, "Steps_climbed"]       = (int(orig_depth) - int(anc_depth)
                                                   if orig_depth is not None else None)
            total_rescued += 1

            deep_rescue_log.append({
                "Dataset":               ds_name,
                "Metabolite_name":       met_name,
                "Original_ChEBI_ID":     row.get("ChEBI_ID_int"),
                "Original_depth":        orig_depth,
                "Previous_assigned_class": term_names.get(assigned_id, str(assigned_id)),
                "Previous_assigned_depth": assigned_depth,
                "Deep_rescue_class":     anc_name,
                "Deep_rescue_ChEBI_ID":  anc_id,
                "Deep_rescue_depth":     anc_depth,
                "Steps_climbed_in_rescue": steps_taken,
                "Found_in_datasets":     "; ".join(other_ds_names),
            })

        assignments[ds_name] = adf
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    if total_rescued:
        log(f"  Deep rescue: {total_rescued} deep-excluded metabolites rescued "
            f"(up to {extra_steps} extra steps above shared pool).", "OK")
    else:
        log("  Deep rescue: no additional metabolites could be rescued.")

    return assignments, all_class_ids, deep_rescue_log

# -----------------------------------------------------------------------------
# MODULE 5b - REDUNDANCY REDUCTION (Savage et al.)
# -----------------------------------------------------------------------------

def reduce_redundancy(assignments: dict, all_class_ids: dict,
                      dag: nx.DiGraph, depths: dict, term_names: dict,
                      mode: str = "child",
                      overlap_threshold: float = 0.5) -> tuple:
    """
    Detect parent-child redundancy among assigned class nodes and resolve it.

    Algorithm (inspired by Savage et al. 2019 graph condensing):
    1.  Collect the union of all assigned class node IDs across all datasets.
    2.  For every pair (A, B) where A is an ancestor of B (A is parent/general,
        B is child/specific), compute the member overlap:
            overlap = |mets_in_B ? mets_in_A| / |mets_in_B|
        (i.e. what fraction of B's metabolites are also attributed to A)
    3.  If overlap >= overlap_threshold, treat A as redundant with B.
    4.  According to mode:
         "child"  -> reassign A's metabolites to B (remove A from results)
         "parent" -> reassign B's metabolites to A (remove B from results)
         "flag"   -> keep both; add Redundancy_note column
    5.  Return updated assignments, updated all_class_ids, and a redundancy log
        (list of dicts) for reporting.

    Returns
    -------
    assignments    : dict (updated in-place)
    all_class_ids  : dict (updated)
    redundancy_log : list[dict]  - one record per resolved pair
    """
    log("Running redundancy reduction ...")
    dataset_names = list(assignments.keys())

    # -- Step 1: collect metabolite membership per class (across all datasets) -
    # class_id -> set of (dataset_name, metabolite_name) tuples
    class_members: dict = defaultdict(set)
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()].copy()
        for _, row in valid.iterrows():
            cid  = int(row["Assigned_ChEBI_ID"])
            mname = str(row["Metabolite_name"]).strip()
            class_members[cid].add((ds_name, mname))

    all_class_node_ids = set(class_members.keys())

    # Initialise Redundancy_note column if not present
    for ds_name in dataset_names:
        if "Redundancy_note" not in assignments[ds_name].columns:
            assignments[ds_name]["Redundancy_note"] = ""

    # -- Step 2: find all ancestor-descendant pairs within result set ----------
    # For each class node, check if any OTHER class node in the result set is
    # an ancestor of it (using nx.descendants on child->parent DAG).
    redundancy_pairs = []   # (parent_id, child_id, overlap_fraction)

    all_class_list = list(all_class_node_ids)
    for child_id in all_class_list:
        if child_id not in dag:
            continue
        # All ancestors of child_id that are also in the result set
        child_ancestors = nx.descendants(dag, child_id)  # follows child->parent edges
        redundant_parents = child_ancestors & all_class_node_ids
        for parent_id in redundant_parents:
            # Compute overlap: fraction of child's members that also appear in parent
            child_mets  = class_members.get(child_id,  set())
            parent_mets = class_members.get(parent_id, set())
            if not child_mets:
                continue
            overlap = len(child_mets & parent_mets) / len(child_mets)
            if overlap >= overlap_threshold:
                redundancy_pairs.append((parent_id, child_id, overlap))

    if not redundancy_pairs:
        log("  No redundant class pairs found at the given overlap threshold.", "OK")
        return assignments, all_class_ids, []

    log(f"  Found {len(redundancy_pairs)} redundant parent-child pairs (mode='{mode}').")

    # -- Step 3: resolve pairs -------------------------------------------------
    redundancy_log = []
    # Track which class IDs are being removed (so we don't double-process)
    removed_ids: set = set()

    for parent_id, child_id, overlap in sorted(redundancy_pairs,
                                                key=lambda x: x[2], reverse=True):
        parent_name = term_names.get(parent_id, str(parent_id))
        child_name  = term_names.get(child_id,  str(child_id))
        parent_d    = depths.get(parent_id, "?")
        child_d     = depths.get(child_id,  "?")

        affected_mets = []   # list of (ds_name, met_name)

        if mode == "child":
            # Remove the parent (more general) class; reassign its metabolites to child
            if parent_id in removed_ids:
                continue
            for ds_name, adf in assignments.items():
                mask = (adf["Assigned_ChEBI_ID"].notna() &
                        (adf["Assigned_ChEBI_ID"].astype(int) == parent_id))
                for idx in adf[mask].index:
                    mname = str(adf.at[idx, "Metabolite_name"]).strip()
                    affected_mets.append((ds_name, mname))
                    adf.at[idx, "Assigned_ChEBI_ID"]  = child_id
                    adf.at[idx, "Assigned_Class_Name"] = child_name
                    adf.at[idx, "Assigned_Depth"]      = float(child_d) if child_d != "?" else adf.at[idx, "Assigned_Depth"]
                    adf.at[idx, "Redundancy_note"]     = (
                        f"Parent '{parent_name}' (d={parent_d}) collapsed -> '{child_name}' (d={child_d})")
                assignments[ds_name] = adf
            removed_ids.add(parent_id)

        elif mode == "parent":
            # Remove the child (more specific) class; reassign its metabolites to parent
            if child_id in removed_ids:
                continue
            for ds_name, adf in assignments.items():
                mask = (adf["Assigned_ChEBI_ID"].notna() &
                        (adf["Assigned_ChEBI_ID"].astype(int) == child_id))
                for idx in adf[mask].index:
                    mname = str(adf.at[idx, "Metabolite_name"]).strip()
                    affected_mets.append((ds_name, mname))
                    adf.at[idx, "Assigned_ChEBI_ID"]  = parent_id
                    adf.at[idx, "Assigned_Class_Name"] = parent_name
                    adf.at[idx, "Assigned_Depth"]      = float(parent_d) if parent_d != "?" else adf.at[idx, "Assigned_Depth"]
                    adf.at[idx, "Redundancy_note"]     = (
                        f"Child '{child_name}' (d={child_d}) collapsed -> '{parent_name}' (d={parent_d})")
                assignments[ds_name] = adf
            removed_ids.add(child_id)

        else:  # "flag"
            # Keep both; add a note
            for ds_name, adf in assignments.items():
                for cid_target in [parent_id, child_id]:
                    mask = (adf["Assigned_ChEBI_ID"].notna() &
                            (adf["Assigned_ChEBI_ID"].astype(int) == cid_target))
                    for idx in adf[mask].index:
                        mname = str(adf.at[idx, "Metabolite_name"]).strip()
                        affected_mets.append((ds_name, mname))
                        existing = adf.at[idx, "Redundancy_note"]
                        note = (f"Overlaps with '{child_name if cid_target==parent_id else parent_name}'"
                                f" (overlap={overlap:.1%})")
                        adf.at[idx, "Redundancy_note"] = (note if not existing
                                                           else existing + " | " + note)
                assignments[ds_name] = adf

        redundancy_log.append({
            "Parent_class":       parent_name,
            "Parent_ChEBI_ID":    parent_id,
            "Parent_depth":       parent_d,
            "Child_class":        child_name,
            "Child_ChEBI_ID":     child_id,
            "Child_depth":        child_d,
            "Overlap_fraction":   round(overlap, 4),
            "Action":             ("parent_removed" if mode == "child" else
                                   "child_removed"  if mode == "parent" else "flagged"),
            "Metabolites_affected": "; ".join(f"{ds}:{mn}" for ds, mn in affected_mets[:10]) +
                                    ("..." if len(affected_mets) > 10 else ""),
            "N_metabolites_affected": len(affected_mets),
        })

    # Rebuild all_class_ids after reassignment
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    log(f"  Redundancy reduction complete: {len(redundancy_log)} pairs processed, "
        f"{len(removed_ids)} class(es) removed.", "OK")
    return assignments, all_class_ids, redundancy_log



# -----------------------------------------------------------------------------
# MODULE 5c - CROSS-DATASET CLASS CONSISTENCY FIX
# -----------------------------------------------------------------------------

def enforce_cross_dataset_class_consistency(
        assignments: dict, all_class_ids: dict,
        dag: nx.DiGraph, depths: dict, term_names: dict,
        min_depth: int = 0) -> tuple:
    """
    Detect metabolites assigned to different class nodes across datasets and
    resolve the conflict by climbing to the Lowest Common Ancestor (LCA).

    Root cause: the ChEBI DAG has multiple valid upward paths from a compound
    node, so the rescue stages can climb different paths in different datasets,
    landing on sibling nodes (same depth, different IDs) that are both marked
    Cross_dataset = True yet disagree on the class ID.

    Algorithm
    ---------
    1.  Merge all per-dataset assignment tables.
    2.  Group by Metabolite_name.
    3.  For any metabolite with >=2 distinct Assigned_ChEBI_IDs across
        datasets, find the LCA of those class nodes in the DAG.
    4.  Re-assign ALL instances of that metabolite to the LCA node.
    5.  Mark Assignment_stage = 'cross-consistency-fix'.
    6.  Return updated assignments, updated all_class_ids, and a fix log.

    LCA depth guard: if the LCA is shallower than min_depth, the conflict
    is logged but NOT re-assigned.  The original (inconsistent but meaningful)
    assignments are preserved.  This prevents collapsing to broad root-level
    nodes (e.g. 'organic acid') when two branches diverge early in the DAG.

    Steps_climbed is recalculated after re-assignment as
    Original_metabolite_depth - lca_depth.
    """
    log("Running cross-dataset class consistency check ...")
    dataset_names = list(assignments.keys())
    consistency_log = []
    n_fixed_total   = 0

    # Collect: met_name -> {ds: assigned_chebi_id}
    met_to_assignments: dict = {}
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        for _, row in valid.iterrows():
            mname = str(row["Metabolite_name"]).strip()
            cid   = int(row["Assigned_ChEBI_ID"])
            if mname not in met_to_assignments:
                met_to_assignments[mname] = {}
            met_to_assignments[mname][ds_name] = cid

    # Find conflicts: same metabolite, >=2 distinct class IDs
    for mname, ds_cid_map in met_to_assignments.items():
        unique_cids = set(ds_cid_map.values())
        if len(unique_cids) <= 1:
            continue          # all datasets agree -- no conflict

        conflicting_datasets = list(ds_cid_map.keys())
        conflicting_classes  = {cid: term_names.get(cid, str(cid)) for cid in unique_cids}

        # Find LCA of all conflicting class nodes in the DAG.
        # DAG edges go child->parent, so nx.descendants(dag, node) returns
        # ontological ancestors (superclasses).
        ancestor_sets = []
        for cid in unique_cids:
            if cid in dag:
                ancs = nx.descendants(dag, cid)   # ontological ancestors
                ancs.add(cid)                      # include self
                ancestor_sets.append(ancs)
            else:
                ancestor_sets.append(set())

        if not all(s for s in ancestor_sets):
            continue

        common_ancestors = set.intersection(*ancestor_sets)
        if not common_ancestors:
            continue

        # Pick deepest (most specific) common ancestor
        lca_id    = max(common_ancestors, key=lambda n: depths.get(n, 0))
        lca_name  = term_names.get(lca_id, str(lca_id))
        lca_depth = depths.get(lca_id, 0)

        original_classes_str = "; ".join(
            f"{term_names.get(c, str(c))} (ChEBI:{c})" for c in unique_cids)

        # LCA depth guard: if the LCA is shallower than min_depth, the two class nodes
        # are in genuinely different branches and collapsing them would produce
        # an uninformative assignment (e.g. 'organic acid' at depth 6).
        # Log the conflict but preserve original assignments.
        if lca_depth < min_depth:
            consistency_log.append({
                "Metabolite_name":       mname,
                "Conflicting_datasets":  "; ".join(conflicting_datasets),
                "N_conflicting_classes": len(unique_cids),
                "Original_classes":      original_classes_str,
                "LCA_class":             lca_name,
                "LCA_ChEBI_ID":          lca_id,
                "LCA_depth":             lca_depth,
                "N_instances_fixed":     0,
                "Action":                f"SKIPPED -- LCA depth {lca_depth} < min_depth {min_depth}; original assignments preserved",
            })
            continue

        # Re-assign all instances, and correctly recalculate Steps_climbed
        n_fixed_this = 0
        for ds_name in conflicting_datasets:
            adf  = assignments[ds_name]
            mask = adf["Metabolite_name"].str.strip() == mname
            if not mask.any():
                continue
            # Recalculate Steps_climbed = Original_metabolite_depth - lca_depth
            if "Original_metabolite_depth" in adf.columns:
                orig_depths = adf.loc[mask, "Original_metabolite_depth"]
                new_steps = orig_depths.apply(
                    lambda od: (int(od) - int(lca_depth)) if pd.notna(od) else None)
                adf.loc[mask, "Steps_climbed"] = new_steps
            adf.loc[mask, "Assigned_ChEBI_ID"]   = lca_id
            adf.loc[mask, "Assigned_Class_Name"]  = lca_name
            adf.loc[mask, "Assigned_Depth"]       = float(lca_depth)
            adf.loc[mask, "Assignment_stage"]     = "post-consistency-fix"
            assignments[ds_name] = adf
            n_fixed_this += int(mask.sum())

        n_fixed_total += n_fixed_this
        consistency_log.append({
            "Metabolite_name":       mname,
            "Conflicting_datasets":  "; ".join(conflicting_datasets),
            "N_conflicting_classes": len(unique_cids),
            "Original_classes":      original_classes_str,
            "LCA_class":             lca_name,
            "LCA_ChEBI_ID":          lca_id,
            "LCA_depth":             lca_depth,
            "N_instances_fixed":     n_fixed_this,
            "Action":                "Re-assigned to LCA",
        })

    # Rebuild all_class_ids after re-assignment
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    n_skipped = sum(1 for r in consistency_log if r.get("N_instances_fixed", 0) == 0)
    n_fixed   = len(consistency_log) - n_skipped
    if consistency_log:
        log(f"  Consistency fix: {n_fixed} metabolite(s) resolved, "
            f"{n_skipped} skipped (LCA shallower than min_depth={min_depth}), "
            f"{n_fixed_total} row(s) updated.", "OK")
    else:
        log("  No cross-dataset class conflicts detected.", "OK")

    return assignments, all_class_ids, consistency_log


def reconcile_compound_consistency(assignments, all_class_ids, datasets, dag,
                                   depths, term_names, best_depth,
                                   charge_redirect=None):
    """
    Post-promotion reconciliation of cross-dataset COMPOUND consistency.

    Runs AFTER the depth-promotion pass and keys on the input ChEBI ID (not
    Metabolite_name), so it sees conflicts the earlier LCA fix cannot:
      1. Guard-induced splits -- the per-dataset collateral-damage guard in
         consolidate_dynamic_assignments promotes a compound to a deep shared
         class in a metabolite-rich dataset but leaves it at a shallow ancestor
         in a sparse one (e.g. a compound placed at "imidazoles" in one
         dataset but only "azole" in another).
      2. Name-mismatch splits -- the same compound named differently across
         repositories (histidine vs L_Histidine) is invisible to a name-keyed
         check.

    Resolution policy (conservative -- ancestor-descendant chains only)
    ------------------------------------------------------------------
    For each input ChEBI ID assigned in >= 2 datasets with >= 2 distinct class
    IDs, the distinct classes are examined:
      * If they lie on a single ancestor-descendant chain (the deepest is a
        descendant of all the others in the ChEBI DAG), the conflict is a
        depth split.  Every instance is re-assigned to the DEEPEST class on
        that chain that still qualifies as shared (reachable at depth >=
        best_depth in every required dataset).  This deliberately overrides
        the collateral-damage guard: compound consistency takes precedence
        over keeping a broad ancestor class populated.
      * If the classes are on different branches (multiple inheritance, e.g.
        alpha-amino acid vs indoles), no single deepest class exists.  The
        conflict is logged with Action = "SKIPPED -- branch split" and left
        unchanged for manual/LCA handling.

    Returns (assignments, all_class_ids, reconcile_log).  reconcile_log reuses
    the Cross_consistency_report schema so it can be appended to consistency_log
    with no change to build_excel_report.
    """
    log("Reconciling cross-dataset compound consistency (post-promotion) ...")
    dataset_names = list(assignments.keys())
    reconcile_log = []

    # ----- per-dataset reachability (mirror consolidate_dynamic_assignments) -----
    reach = {ds: {} for ds in dataset_names}
    for ds_name, meta_df, data_df, sample_cols in datasets:
        if ds_name not in reach:
            continue
        for _, row in data_df.iterrows():
            cid = row.get("ChEBI_ID_int")
            if charge_redirect and cid is not None and cid in charge_redirect:
                cid = charge_redirect[cid]
            if cid is None or cid not in dag:
                continue
            ancs = nx.descendants(dag, cid)   # ontological ancestors
            ancs.add(cid)
            for anc_id in ancs:
                if depths.get(anc_id, 0) < best_depth:
                    continue
                reach[ds_name].setdefault(anc_id, set()).add(cid)

    all_class_nodes = set()
    for ds in dataset_names:
        all_class_nodes.update(reach[ds].keys())
    reach_global_total = {c: sum(len(reach[ds].get(c, set())) for ds in dataset_names)
                          for c in all_class_nodes}
    reach_ds_count = {c: sum(1 for ds in dataset_names if c in reach[ds])
                      for c in all_class_nodes}

    input_chebi_ids = set()
    for ds_name, meta_df, data_df, sample_cols in datasets:
        input_chebi_ids.update(
            int(v) for v in data_df["ChEBI_ID_int"].dropna()
            if pd.notna(v) and str(v).strip().lstrip("-").isdigit())

    # Qualifying shared classes -- same criteria as the promotion pass, so the
    # two passes agree on what counts as a valid shared target.
    MIN_REACH_ANCHOR, MIN_REACH_RESCUE = 2, 1
    qualifying = set()
    for cid in all_class_nodes:
        if cid in input_chebi_ids:
            continue
        if sum(1 for ds in dataset_names
               if len(reach[ds].get(cid, set())) >= MIN_REACH_ANCHOR) < 1:
            continue
        if sum(1 for ds in dataset_names
               if len(reach[ds].get(cid, set())) >= MIN_REACH_RESCUE) < _MIN_DATASETS_FOR_SHARED_CLASS:
            continue
        qualifying.add(cid)

    # ----- input ChEBI ID -> {ds: [(row_index, assigned_id)]}, plus a name -----
    id_to_rows, id_name = {}, {}
    for ds_name, adf in assignments.items():
        if adf.empty or "Assigned_ChEBI_ID" not in adf.columns:
            continue
        for idx, row in adf.iterrows():
            a_id = row.get("Assigned_ChEBI_ID")
            cid  = row.get("ChEBI_ID_int")
            if pd.isna(a_id) or cid is None or pd.isna(cid):
                continue
            cid = int(cid)
            if charge_redirect and cid in charge_redirect:
                cid = charge_redirect[cid]
            id_to_rows.setdefault(cid, {}).setdefault(ds_name, []).append((idx, int(a_id)))
            id_name.setdefault(cid, str(row.get("Metabolite_name", f"ChEBI:{cid}")))

    # ----- Live per-dataset, per-class member counts (shared-preserving guard) -----
    # Used only for BRANCH conflicts (see below): unlike a chain conflict, where
    # letting a redundant ancestor drop out of the shared set when its deeper
    # descendant is chosen is intended behaviour, a branch conflict has no
    # ancestor-descendant relationship between the candidates. Evicting one
    # branch's class to gain the other is a pure loss of vocabulary, not a
    # simplification, so it is avoided whenever a non-evicting choice exists.
    class_member_counts: dict = {ds: {} for ds in dataset_names}
    for ds_name, adf in assignments.items():
        if adf.empty or "Assigned_ChEBI_ID" not in adf.columns:
            continue
        for a_id in adf["Assigned_ChEBI_ID"].dropna():
            c = int(a_id)
            class_member_counts[ds_name][c] = class_member_counts[ds_name].get(c, 0) + 1

    def _is_currently_shared(c):
        return all(class_member_counts[ds].get(c, 0) >= 1 for ds in dataset_names)

    def _would_evict(candidate_target, other_class, ds_map):
        """True if resolving this compound to candidate_target would drop
        other_class out of the shared-all-datasets set: other_class is
        currently shared, and every one of its remaining members in some
        dataset is this compound's own instance(s) there."""
        if other_class == candidate_target or not _is_currently_shared(other_class):
            return False
        for ds_name, rows_ in ds_map.items():
            n_this_compound_at_other = sum(1 for (_, a) in rows_ if a == other_class)
            if n_this_compound_at_other == 0:
                continue
            if class_member_counts[ds_name].get(other_class, 0) - n_this_compound_at_other < 1:
                return True
        return False

    def _entry(cid, ds_map, target, action):
        classes = sorted({a for rows in ds_map.values() for (_, a) in rows})
        orig_str = "; ".join(f"{term_names.get(c, str(c))} (ChEBI:{c})" for c in classes)
        if target is None:
            tname, tid, tdepth, nfix = "-", "-", "-", 0
        else:
            tid, tname, tdepth = target
            nfix = sum(1 for rows in ds_map.values() for (_, a) in rows if a != tid)
        return {
            "Metabolite_name":       f"{id_name.get(cid, '')} (ChEBI:{cid})",
            "Conflicting_datasets":  "; ".join(ds_map.keys()),
            "N_conflicting_classes": len(classes),
            "Original_classes":      orig_str,
            "LCA_class":             tname,
            "LCA_ChEBI_ID":          tid,
            "LCA_depth":             tdepth,
            "N_instances_fixed":     nfix,
            "Action":                action,
        }

    n_reconciled = 0
    _ndesc_cache: dict[int, int] = {}
    def _n_descendants(c):
        """Number of ontological descendants of c in ChEBI (more-specific
        subtypes). Fewer descendants = structurally more specific class."""
        if c not in _ndesc_cache:
            _ndesc_cache[c] = len(nx.ancestors(dag, c))
        return _ndesc_cache[c]

    for cid, ds_map in id_to_rows.items():
        if len(ds_map) < 2:
            continue
        classes = {a for rows in ds_map.values() for (_, a) in rows}
        if len(classes) <= 1 or cid not in dag:
            continue

        # Classify the conflict: do the assigned classes form a single
        # ancestor-descendant chain, or are they on different branches
        # (ChEBI multiple inheritance)?
        deepest = max(classes, key=lambda c: depths.get(c, 0))
        anc_of_deepest = nx.descendants(dag, deepest) | {deepest}
        is_chain = all(c in anc_of_deepest for c in classes)

        shared = [c for c in classes if c in qualifying]
        if not shared:
            reconcile_log.append(_entry(cid, ds_map, None,
                "SKIPPED -- no shared class among the conflicting classes at depth >= best_depth"))
            continue

        if is_chain:
            # Chain: unify to the DEEPEST shared class on the chain. Depth is a
            # valid subsumption measure here because the classes are nested, so
            # a shallower ancestor dropping out of the shared set when its
            # deeper descendant is chosen is intended (e.g. azole retiring in
            # favour of imidazoles), not a loss.
            target = max(shared, key=lambda c: (depths.get(c, 0),
                                                -reach_global_total.get(c, 10**9),
                                                reach_ds_count.get(c, 0)))
            action = "Reconciled to deepest shared class on chain"
        else:
            # Branch: the candidates are NOT nested, so depth is not a subsumption
            # measure and evicting one to gain the other is a pure loss of
            # vocabulary, not a simplification. Prefer whichever candidate does
            # NOT evict any other conflicting class from the shared-all set;
            # only among equally safe (or equally unsafe) candidates does
            # specificity (fewest ChEBI descendants) break the tie.
            non_evicting = [c for c in shared
                           if not any(_would_evict(c, other, ds_map) for other in classes)]
            pool = non_evicting if non_evicting else shared
            target = min(pool, key=lambda c: (_n_descendants(c), -depths.get(c, 0), c))
            action = ("Reconciled to most specific shared class (branch split, "
                     "no shared class evicted)" if non_evicting else
                     "Reconciled to most specific shared class (branch split, "
                     "eviction unavoidable given available candidates)")

        target_depth = depths.get(target, 0)
        target_name  = term_names.get(target, "Unknown")

        if all(a == target for rows in ds_map.values() for (_, a) in rows):
            continue

        for ds_name, rows in ds_map.items():
            adf = assignments[ds_name]
            for (idx, a_id) in rows:
                if a_id == target:
                    continue
                # Keep the live counts in sync so later compounds in this loop
                # see the true current state of each class.
                class_member_counts[ds_name][a_id] = class_member_counts[ds_name].get(a_id, 0) - 1
                class_member_counts[ds_name][target] = class_member_counts[ds_name].get(target, 0) + 1
                if "Original_metabolite_depth" in adf.columns:
                    od = adf.at[idx, "Original_metabolite_depth"]
                    if pd.notna(od):
                        adf.at[idx, "Steps_climbed"] = int(od) - int(target_depth)
                adf.at[idx, "Assigned_ChEBI_ID"]   = int(target)
                adf.at[idx, "Assigned_Class_Name"] = target_name
                adf.at[idx, "Assigned_Depth"]      = float(target_depth)
                if "Assignment_stage" in adf.columns:
                    adf.at[idx, "Assignment_stage"] = "post-consistency-reconcile"
        n_reconciled += 1
        reconcile_log.append(_entry(cid, ds_map,
                                    (target, target_name, target_depth), action))

    # Rebuild all_class_ids after reconciliation
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    n_branch = sum(1 for r in reconcile_log if r["N_instances_fixed"] == 0)
    log(f"  Compound consistency: {n_reconciled} compound(s) reconciled to a "
        f"shared class; {n_branch} left unresolved (no shared class).", "OK")
    return assignments, all_class_ids, reconcile_log


# -----------------------------------------------------------------------------
# MODULE 5d - ABSORB SPECIFIC MOLECULAR SPECIES INTO PARENT CLASS
# -----------------------------------------------------------------------------

def absorb_specific_into_class(
        assignments: dict, all_class_ids: dict,
        dag: nx.DiGraph, depths: dict, term_names: dict,
        best_depth: int, max_steps: int) -> tuple:
    """
    For every metabolite with a direct assignment at depth > best_depth
    (i.e. assigned to a specific molecular species node rather than a class
    node at min_depth level), try climbing up to max_steps steps via the
    is_a DAG.  If any ancestor within that budget is already a shared class
    in the result set, re-assign the metabolite there.

    Example:
      sphingomyelin 16:1   (depth 13, direct) -> sphingomyelin (depth 12, shared)
      cholesteryl myristate (depth 14, direct) -> cholesteryl ester (depth 12, shared)

    If no shared ancestor is found within max_steps, the original direct
    assignment is preserved (keeps the direct merge as-is).

    Assignment_stage updated to "post-absorbed-into-class".
    Returns (assignments, all_class_ids, absorb_log).
    """
    if max_steps <= 0:
        return assignments, all_class_ids, []

    log(f"Running absorb-into-class (max_steps={max_steps}) ...")

    dataset_names = list(assignments.keys())
    shared_cls = _shared_classes(
        {ds: all_class_ids.get(ds, set()) for ds in dataset_names},
        dataset_names, _MIN_DATASETS_FOR_SHARED_CLASS)

    absorb_log = []
    n_absorbed = 0

    for ds_name, adf in assignments.items():
        if adf.empty:
            continue
        updated_rows = []
        for idx, row in adf.iterrows():
            assigned_id    = row.get("Assigned_ChEBI_ID")
            assigned_depth = row.get("Assigned_Depth")
            stage          = row.get("Assignment_stage", "")

            # Only act on direct assignments at depth > best_depth
            # (these are specific molecular species, not class-level nodes)
            if (stage != "direct"
                    or pd.isna(assigned_id)
                    or assigned_id is None
                    or pd.isna(assigned_depth)
                    or int(assigned_depth) <= best_depth):
                updated_rows.append(row)
                continue

            assigned_id = int(assigned_id)

            # Walk up the is_a DAG step by step (edges go child->parent,
            # so dag.successors(node) gives is_a parents)
            current     = assigned_id
            found_parent = None
            for step in range(1, max_steps + 1):
                parents = list(dag.successors(current))
                if not parents:
                    break
                # Prefer the deepest (most specific) parent at each step
                best_p = max(parents, key=lambda p: depths.get(p, 0))
                if best_p in shared_cls:
                    found_parent = (best_p, step)
                    break
                current = best_p

            if found_parent is not None:
                new_id, steps_taken = found_parent
                new_name  = term_names.get(new_id, str(new_id))
                new_depth = depths.get(new_id, assigned_depth)
                # Recalculate Steps_climbed = Original_metabolite_depth - new_depth
                orig_met_depth = row.get("Original_metabolite_depth")
                new_steps_climbed = (
                    int(orig_met_depth) - int(new_depth)
                    if pd.notna(orig_met_depth) else steps_taken)
                absorb_log.append({
                    "Dataset":           ds_name,
                    "Metabolite_name":   row["Metabolite_name"],
                    "Original_class":    term_names.get(assigned_id, str(assigned_id)),
                    "Original_ChEBI_ID": assigned_id,
                    "Original_depth":    int(assigned_depth),
                    "Absorbed_into":     new_name,
                    "Absorbed_ChEBI_ID": new_id,
                    "Absorbed_depth":    int(new_depth),
                    "Steps_climbed":     new_steps_climbed,
                })
                row = row.copy()
                row["Assigned_ChEBI_ID"]   = new_id
                row["Assigned_Class_Name"] = new_name
                row["Assigned_Depth"]      = float(new_depth)
                row["Steps_climbed"]       = new_steps_climbed
                row["Assignment_stage"]    = "post-absorbed-into-class"
                n_absorbed += 1

            updated_rows.append(row)

        assignments[ds_name] = pd.DataFrame(updated_rows).reset_index(drop=True)

    # Rebuild all_class_ids after re-assignments
    for ds_name, adf in assignments.items():
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        all_class_ids[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    if absorb_log:
        log(f"  Absorbed {n_absorbed} metabolite(s) into parent class nodes.", "OK")
    else:
        log("  No specific-species assignments needed absorption.", "OK")

    return assignments, all_class_ids, absorb_log
def _get_all_ancestors_sorted(chebi_id: int, dag, depths: dict,
                               min_depth: int) -> list:
    """
    Return all ancestors of chebi_id (including self) at depth >= min_depth.

    Returned as a list of (anc_id, anc_depth) tuples sorted DEPTH-DESCENDING.
    The final tie-break among equal-depth ancestors is applied later by
    _sort_ancestor_chain_with_tiebreak(), once per-dataset reach information
    is available.  This split is intentional: the proper tie-break needs
    reachability information that isn't known until reach is computed.
    """
    if chebi_id not in dag:
        return []
    ancs = nx.descendants(dag, chebi_id)
    ancs.add(chebi_id)
    result = [(a, depths.get(a, 0)) for a in ancs if depths.get(a, 0) >= min_depth]
    # Depth-descending only; deterministic stable secondary on raw ID for
    # reproducibility before the real tie-break is applied.
    result.sort(key=lambda x: (-x[1], x[0]))
    return result


def _sort_ancestor_chain_with_tiebreak(ancs, reach_global_total, reach_ds_count):
    """
    Re-sort an ancestor chain with the biologically-motivated tie-break.

    Sort key (descending priority):
      1. Highest depth                        (most specific possible)
      2. Smallest total reach across datasets (most specific / tightest class)
      3. Highest dataset coverage             (broader cross-dataset support)
      4. Lowest ChEBI ID                      (stable deterministic fallback)

    reach_global_total: dict class_id -> total distinct ChEBI IDs across all
                       datasets that can reach this class.
    reach_ds_count:    dict class_id -> number of datasets that have any
                       member reaching this class.

    Classes not in reach_* dicts get a permissive default (large reach,
    zero coverage) so they sort to the bottom of any tie.
    """
    def _key(item):
        aid, adepth = item
        total_reach = reach_global_total.get(aid, 10**9)
        ds_cover    = reach_ds_count.get(aid, 0)
        return (-adepth, total_reach, -ds_cover, aid)
    return sorted(ancs, key=_key)


def run_class_only_grid_search(datasets, dag, depths, term_names,
                               charge_redirect=None):
    """
    Int-mode (class-only) grid search with TWO-TIER class formation.

    Returns (summary_rows, depth_results) in the same structure as
    run_grid_search so all downstream Excel/Venn/histogram machinery is
    reused unchanged.

    -------------------------------------------------------------------------
    TWO TIERS
    -------------------------------------------------------------------------
    Tier 1 -- SHARED classes (primary; maximise cross-dataset coverage):
        >= _min_class_size() distinct ChEBI IDs ACTUALLY ASSIGNED in EACH dataset
        that contains the class, AND the class is present (actually-assigned)
        in >= _MIN_DATASETS_FOR_SHARED_CLASS datasets.

    Tier 2 -- PRIVATE (per-dataset) classes:
        >= _min_class_size() distinct ChEBI IDs ACTUALLY ASSIGNED in a single
        dataset, not shared.  Lives in the private/pairwise regions of the Venn.

    Unclassified:
        n = 1 residual at every level down to the min_depth floor.

    -------------------------------------------------------------------------
    ANCESTOR SELECTION TIE-BREAK (v6, biologically-motivated)
    -------------------------------------------------------------------------
    When a metabolite has multiple ancestors at the same depth, the chain is
    sorted with key:
        1. Highest depth        (deepest qualifying class)
        2. Smallest total reach (most specific / tightest class -- avoids
                                 picking an overly broad class like
                                 "saturated fatty acid" over "short-chain
                                 fatty acid" when both are at the same depth)
        3. Highest dataset cov  (broader cross-dataset support)
        4. Lowest ChEBI ID      (deterministic stability)

    -------------------------------------------------------------------------
    UNIFIED FIXPOINT (v6)
    -------------------------------------------------------------------------
    Both shared and private classes are validated by their ACTUAL
    post-assignment distinct-ID counts in every fixpoint iteration.  A class
    is dropped if:
      - actual distinct-ID count < _min_class_size() in any dataset it claims, OR
      - (for shared classes) actual dataset coverage drops below
        _MIN_DATASETS_FOR_SHARED_CLASS.
    Demoted classes' members re-route deepest-first (shared first, then
    private, else unclassified).  After convergence, Class_tier labels exactly
    match Venn placement: 'Shared' iff the class has actually-assigned members
    in >= _MIN_DATASETS_FOR_SHARED_CLASS datasets.

    Post-processing skipped in int mode: redundancy reduction, cross-consistency
    fix, absorb-into-class, deep rescue (the fixpoint already produces a
    consistent validated result).
    """
    summary_rows  = []
    depth_results = {}
    total_metabolites_all = sum(len(d[2]) for d in datasets)
    dataset_names = [d[0] for d in datasets]
    n_total_ds    = len(dataset_names)

    for min_depth in MIN_DEPTH_RANGE:
        log(f"  [int mode] Testing min_depth = {min_depth} ...")

        # ------------------------------------------------------------------
        # Step 1: Build per-dataset ancestor chains (depth-sorted only).
        # ------------------------------------------------------------------
        ds_entries = {}
        for ds_name, meta_df, data_df, sample_cols in datasets:
            entries = []
            for _, row in data_df.iterrows():
                mname = str(row["Metabolite_name"]).strip()
                cid   = row.get("ChEBI_ID_int")
                if charge_redirect and cid is not None and cid in charge_redirect:
                    cid = charge_redirect[cid]
                if cid is None or cid not in dag:
                    entries.append((mname, None, []))
                    continue
                ancs = _get_all_ancestors_sorted(cid, dag, depths, min_depth)
                entries.append((mname, cid, ancs))
            ds_entries[ds_name] = entries

        # ------------------------------------------------------------------
        # Step 2: Per-dataset reachability (distinct ChEBI IDs).
        #   reach[ds][class_id] = set(distinct chebi_ids reaching the class)
        # ------------------------------------------------------------------
        reach = {ds: {} for ds in dataset_names}
        for ds_name, entries in ds_entries.items():
            for mname, cid, ancs in entries:
                if cid is None:
                    continue
                for anc_id, anc_depth in ancs:
                    reach[ds_name].setdefault(anc_id, set()).add(cid)

        # Aggregated reach metrics used by the tie-break sort
        all_class_ids_seen = set()
        for ds in dataset_names:
            all_class_ids_seen.update(reach[ds].keys())
        reach_global_total = {
            cid: sum(len(reach[ds].get(cid, set())) for ds in dataset_names)
            for cid in all_class_ids_seen
        }
        reach_ds_count = {
            cid: sum(1 for ds in dataset_names if cid in reach[ds])
            for cid in all_class_ids_seen
        }

        # Re-sort each metabolite's ancestor chain with the v6 tie-break
        for ds_name in dataset_names:
            new_entries = []
            for mname, cid, ancs in ds_entries[ds_name]:
                if not ancs:
                    new_entries.append((mname, cid, ancs))
                    continue
                new_ancs = _sort_ancestor_chain_with_tiebreak(
                    ancs, reach_global_total, reach_ds_count)
                new_entries.append((mname, cid, new_ancs))
            ds_entries[ds_name] = new_entries

        # ------------------------------------------------------------------
        # Step 3: Build initial candidate pools.
        #   per_ds_candidates[ds]: classes with reach[ds] >= _min_class_size()
        #   shared_pool:           classes that are candidates in
        #                          >= _MIN_DATASETS_FOR_SHARED_CLASS datasets
        # ------------------------------------------------------------------
        per_ds_candidates = {
            ds: {cid for cid, ids in reach[ds].items() if len(ids) >= _min_class_size()}
            for ds in dataset_names
        }
        from collections import Counter as _Counter
        sh_counter = _Counter()
        for ds in dataset_names:
            for cid in per_ds_candidates[ds]:
                sh_counter[cid] += 1
        shared_pool = {cid for cid, n in sh_counter.items()
                       if n >= _MIN_DATASETS_FOR_SHARED_CLASS}

        # ------------------------------------------------------------------
        # Step 4: Initial assignment per dataset (deepest-first, shared first,
        # then private fallback).
        # ------------------------------------------------------------------
        valid_private = {ds: set(per_ds_candidates[ds]) for ds in dataset_names}
        assignments_raw = {ds: [] for ds in dataset_names}

        def _assign_one(r, sh_pool, pv_pool):
            for anc_id, anc_depth in r["ancs"]:
                if anc_id in sh_pool:
                    return anc_id, anc_depth, "shared"
            for anc_id, anc_depth in r["ancs"]:
                if anc_id in pv_pool:
                    return anc_id, anc_depth, "private"
            return None, None, None

        for ds_name in dataset_names:
            rows = []
            for mname, cid, ancs in ds_entries[ds_name]:
                r = {"met_name": mname, "chebi_id": cid, "ancs": ancs,
                     "assigned_id": None, "assigned_depth": None, "tier": None}
                if cid is not None:
                    a_id, a_depth, tier = _assign_one(r, shared_pool, valid_private[ds_name])
                    r["assigned_id"], r["assigned_depth"], r["tier"] = a_id, a_depth, tier
                rows.append(r)
            assignments_raw[ds_name] = rows

        # ------------------------------------------------------------------
        # Step 5: UNIFIED FIXPOINT.
        # Validates BOTH shared and private classes by ACTUAL
        # post-assignment distinct-ID counts.  Demoted classes' members
        # re-route deepest-first.  Iterates until stable.
        # ------------------------------------------------------------------
        for _iter in range(500):  # safety cap
            # Recount actual membership: class_id -> {ds: set(distinct chebi_ids)}
            actual = {}
            for ds_name, rows in assignments_raw.items():
                for r in rows:
                    if r["assigned_id"] is None or r["chebi_id"] is None:
                        continue
                    cid_assigned = r["assigned_id"]
                    actual.setdefault(cid_assigned, {})
                    actual[cid_assigned].setdefault(ds_name, set()).add(r["chebi_id"])

            changed = False

            # Validate SHARED classes
            new_shared_pool = set(shared_pool)
            for cid in list(shared_pool):
                ds_map = actual.get(cid, {})
                # Must have actual members in >= _MIN_DATASETS_FOR_SHARED_CLASS datasets
                valid_ds = [ds for ds, ids in ds_map.items()
                            if len(ids) >= _min_class_size()]
                if len(valid_ds) < _MIN_DATASETS_FOR_SHARED_CLASS:
                    new_shared_pool.discard(cid)
                    changed = True
            shared_pool = new_shared_pool

            # Validate PRIVATE classes
            for ds_name in dataset_names:
                new_priv = set(valid_private[ds_name])
                for cid in list(valid_private[ds_name]):
                    ids_here = actual.get(cid, {}).get(ds_name, set())
                    if len(ids_here) < _min_class_size():
                        new_priv.discard(cid)
                        changed = True
                valid_private[ds_name] = new_priv

            if not changed:
                break

            # Reassign orphans: any row whose current class is no longer valid
            for ds_name in dataset_names:
                for r in assignments_raw[ds_name]:
                    cur = r["assigned_id"]
                    if cur is None:
                        # Try to assign now -- pools may have changed since init
                        if r["chebi_id"] is None:
                            continue
                        a_id, a_depth, tier = _assign_one(r, shared_pool, valid_private[ds_name])
                        r["assigned_id"], r["assigned_depth"], r["tier"] = a_id, a_depth, tier
                        continue
                    # If the current class is still valid for THIS tier, keep it
                    if r["tier"] == "shared" and cur in shared_pool:
                        continue
                    if r["tier"] == "private" and cur in valid_private[ds_name]:
                        continue
                    # Otherwise reassign
                    a_id, a_depth, tier = _assign_one(r, shared_pool, valid_private[ds_name])
                    r["assigned_id"], r["assigned_depth"], r["tier"] = a_id, a_depth, tier

        # ------------------------------------------------------------------
        # Step 6: One final pass over the still-unclassified rows in case
        # late re-routing left them unassigned but a valid class is available.
        # ------------------------------------------------------------------
        for ds_name in dataset_names:
            for r in assignments_raw[ds_name]:
                if r["assigned_id"] is not None or r["chebi_id"] is None:
                    continue
                a_id, a_depth, tier = _assign_one(r, shared_pool, valid_private[ds_name])
                r["assigned_id"], r["assigned_depth"], r["tier"] = a_id, a_depth, tier

        # ------------------------------------------------------------------
        # Step 6b: SHARED-RESCUE PASS (single pass, no iteration).
        #
        # A class qualifies for shared-rescue promotion if:
        #
        #   (a) ANCHOR: >= _min_class_size() distinct ChEBI IDs can REACH it
        #       (via their ancestor chains) in >= 1 dataset.  Uses REACHABILITY,
        #       not actual post-fixpoint assignments.  This is the key fix: classes
        #       that ended up with 0 actual assignments (because all their members
        #       were sent to deeper classes by the deepest-first pass) can still
        #       serve as rescue targets if enough compounds CAN reach them.
        #
        #   (b) RESCUE: every other required dataset has >= 1 compound whose
        #       ancestor chain passes through this class AND that compound is:
        #         - currently Unclassified (tier None), OR
        #         - currently assigned at a LESS SPECIFIC depth (assigned_depth
        #           < class depth -- moving to this class is more specific), OR
        #         - currently assigned to a SHARED class at a less specific depth
        #           (e.g. assigned to monocarboxylic acid d11 via shared pool,
        #            but this rescue target is d13 -- more specific)
        #
        #   (c) SPAN: anchor + rescue datasets span >= _MIN_DATASETS_FOR_SHARED_CLASS.
        #
        # Processing order: deeper (more specific) classes first.
        # ------------------------------------------------------------------
        MCS = _min_class_size()

        # Candidate class nodes: ALL ancestor-level nodes in the DAG that are
        # at depth >= min_depth (not leaf compound nodes).  This is wider than
        # "private classes only" because some rescue targets (like short-chain FA)
        # may have 0 actual assignments after the fixpoint and thus never entered
        # valid_private at all -- yet they should be rescuable.
        all_candidate_classes = set()
        for ds_name in dataset_names:
            all_candidate_classes.update(reach[ds_name].keys())
        # Remove leaf compound nodes (only keep class nodes that are not
        # themselves compound inputs -- a heuristic: if a node ID appears
        # as a ChEBI_ID_int input in ANY dataset, treat it as a leaf).
        input_chebi_ids = set()
        for ds_name, meta_df, data_df, sample_cols in datasets:
            input_chebi_ids.update(
                int(v) for v in data_df["ChEBI_ID_int"].dropna()
                if str(v).strip().lstrip("-").isdigit()
            )
        all_candidate_classes -= input_chebi_ids
        # Also exclude classes already in shared_pool (already properly shared)
        all_candidate_classes -= shared_pool

        def _class_sort_key(cid):
            d  = depths.get(cid, 0)
            tr = reach_global_total.get(cid, 10**9)
            dc = reach_ds_count.get(cid, 0)
            return (-d, tr, -dc, cid)

        rescue_order    = sorted(all_candidate_classes, key=_class_sort_key)
        shared_rescue_pool = set()
        rescued_rows    = set()   # id(row dict) of already-rescued rows

        for cls_id in rescue_order:
            cls_depth = depths.get(cls_id, 0)

            # (a) ANCHOR: use REACHABILITY, not actual post-fixpoint assignments
            anchor_ds = {ds for ds in dataset_names
                         if len(reach[ds].get(cls_id, set())) >= MCS}
            if not anchor_ds:
                continue   # no dataset has enough reachable compounds

            # Deficit datasets: required datasets not covered by anchors
            deficit_ds = set(dataset_names) - anchor_ds

            # (c) Span check
            if len(anchor_ds) + len(deficit_ds) < _MIN_DATASETS_FOR_SHARED_CLASS:
                continue

            # (b) For each deficit dataset, find at least one eligible rescue candidate
            rescue_candidates = {}
            feasible = True
            for ds_name in deficit_ds:
                # Must have >= 1 compound that CAN reach this class
                if len(reach[ds_name].get(cls_id, set())) < 1:
                    feasible = False
                    break
                eligible = []
                for r in assignments_raw[ds_name]:
                    if id(r) in rescued_rows:
                        continue
                    if r["chebi_id"] is None:
                        continue
                    # Class must be reachable from this compound's ancestor chain
                    if not any(anc_id == cls_id for anc_id, _ in r["ancs"]):
                        continue
                    # Eligible if: unclassified, OR currently at a less specific
                    # depth regardless of tier (private or shared).
                    # "Less specific" = shallower = smaller depth number.
                    cur_depth = r["assigned_depth"] if r["assigned_depth"] is not None else -1
                    if r["tier"] is None:
                        eligible.append(r)          # unclassified
                    elif cls_depth > cur_depth:     # rescue target is more specific
                        eligible.append(r)
                if not eligible:
                    feasible = False
                    break
                rescue_candidates[ds_name] = eligible

            if not feasible:
                continue

            # Apply rescue: assign best candidate per deficit dataset
            for ds_name in deficit_ds:
                best = rescue_candidates[ds_name][0]
                best["assigned_id"]    = cls_id
                best["assigned_depth"] = cls_depth
                best["tier"]           = "shared-rescue"
                rescued_rows.add(id(best))

            # Promote anchor-dataset compounds that CAN reach this class and are
            # currently at a less specific depth (regardless of tier).
            for ds_name in anchor_ds:
                for r in assignments_raw[ds_name]:
                    if id(r) in rescued_rows:
                        continue
                    if not any(anc_id == cls_id for anc_id, _ in r["ancs"]):
                        continue
                    cur_depth = r["assigned_depth"] if r["assigned_depth"] is not None else -1
                    # Promote if currently at less specific depth OR already at this class
                    if r["assigned_id"] == cls_id:
                        r["tier"] = "shared-rescue"
                    elif cls_depth > cur_depth:
                        r["assigned_id"]    = cls_id
                        r["assigned_depth"] = cls_depth
                        r["tier"]           = "shared-rescue"
                        rescued_rows.add(id(r))

            shared_rescue_pool.add(cls_id)

        # ------------------------------------------------------------------
        # Step 6c: Single re-validation pass after rescue.
        # If a compound was moved OUT of a private class (Option B upgrade),
        # that class may now be below threshold in its dataset.  Reassign
        # newly-orphaned compounds once (not iteratively).
        # Priority order: shared → shared-rescue → private → unclassified.
        # ------------------------------------------------------------------
        def _assign_one_full(r, sh_pool, sr_pool, pv_pool):
            for anc_id, anc_depth in r["ancs"]:
                if anc_id in sh_pool:
                    return anc_id, anc_depth, "shared"
            for anc_id, anc_depth in r["ancs"]:
                if anc_id in sr_pool:
                    return anc_id, anc_depth, "shared-rescue"
            for anc_id, anc_depth in r["ancs"]:
                if anc_id in pv_pool:
                    return anc_id, anc_depth, "private"
            return None, None, None

        for ds_name in dataset_names:
            # Recount private-class membership after rescue moves
            actual_priv = {}
            for r in assignments_raw[ds_name]:
                if r["tier"] != "private" or r["chebi_id"] is None:
                    continue
                actual_priv.setdefault(r["assigned_id"], set()).add(r["chebi_id"])
            failing_priv = {cid for cid, ids in actual_priv.items()
                            if len(ids) < MCS}
            valid_private[ds_name] -= failing_priv
            for r in assignments_raw[ds_name]:
                if r["tier"] == "private" and r["assigned_id"] in failing_priv:
                    a_id, a_depth, tier = _assign_one_full(
                        r, shared_pool, shared_rescue_pool, valid_private[ds_name])
                    r["assigned_id"], r["assigned_depth"], r["tier"] = a_id, a_depth, tier

        # ------------------------------------------------------------------
        # Step 7: Convert to DataFrames (schema identical to True mode).
        # ------------------------------------------------------------------
        all_class_ids   = {}
        assignments_df  = {}
        shared_class_ids_per_ds  = {}
        private_class_ids_per_ds = {}

        for ds_name, meta_df, data_df, sample_cols in datasets:
            rows = assignments_raw[ds_name]
            records = []
            sh_ids, pv_ids = set(), set()
            for r, (_, drow) in zip(rows, data_df.iterrows()):
                a_id    = r["assigned_id"]
                a_depth = r["assigned_depth"]
                tier    = r["tier"]
                a_name  = term_names.get(a_id, "Unknown") if a_id else None
                cid_raw = drow.get("ChEBI_ID_int")
                uid_raw = drow.get("UpperClass_ChEBI_int")
                orig_d  = depths.get(r["chebi_id"], None) if r["chebi_id"] else None
                steps   = (int(orig_d) - int(a_depth)
                           if (orig_d is not None and a_depth is not None) else None)
                if tier == "shared" and a_id is not None:
                    sh_ids.add(int(a_id))
                elif tier == "private" and a_id is not None:
                    pv_ids.add(int(a_id))
                # Assignment_stage labels
                stage = ("shared-class"  if tier == "shared"
                    else "shared-rescue" if tier == "shared-rescue"
                    else "private-class" if tier == "private"
                    else None)
                # Class_tier labels  (Shared-rescue counts with shared for Venn centre)
                class_tier = ("Shared"         if tier == "shared"
                         else "Shared-rescue"  if tier == "shared-rescue"
                         else "Private"        if tier == "private"
                         else "Unclassified")
                records.append({
                    "Metabolite_name":           r["met_name"],
                    "ChEBI_ID_int":              cid_raw,
                    "UpperClass_ChEBI_int":      uid_raw,
                    "Original_metabolite_depth": orig_d,
                    "Assigned_ChEBI_ID":         a_id,
                    "Assigned_Class_Name":       a_name,
                    "Assigned_Depth":            float(a_depth) if a_depth is not None else None,
                    "Steps_climbed":             steps,
                    "Dataset":                   ds_name,
                    "Class_tier":                class_tier,
                    "Rescue_method":             stage,
                    "Assignment_stage":          stage,
                    "Redundancy_note":           "",
                })
            adf = pd.DataFrame(records)
            assignments_df[ds_name] = adf
            valid_rows = adf[adf["Assigned_ChEBI_ID"].notna()]
            all_class_ids[ds_name] = set(valid_rows["Assigned_ChEBI_ID"].dropna().astype(int))
            shared_class_ids_per_ds[ds_name]  = sh_ids
            private_class_ids_per_ds[ds_name] = pv_ids

        # ------------------------------------------------------------------
        # Step 8: Score (same formula as True mode).
        # ------------------------------------------------------------------
        all_adf   = pd.concat(list(assignments_df.values()), ignore_index=True)
        valid_all = all_adf[all_adf["Assigned_ChEBI_ID"].notna()]
        depth_vals     = valid_all["Assigned_Depth"].dropna().tolist()
        total_assigned = len(valid_all)
        coverage       = total_assigned / total_metabolites_all if total_metabolites_all else 0.0
        mean_depth     = float(np.mean(depth_vals)) if depth_vals else 0.0
        score          = compute_score(coverage, depth_vals)

        union_classes  = set.union(*list(all_class_ids.values())) if all_class_ids else set()
        # Shared_all_datasets_n = Tier 1 (shared) + Tier 3 (shared-rescue) together
        # because both span all required datasets in the Venn centre.
        shared_classes_all = _shared_classes_strict(all_class_ids, dataset_names, n_total_ds)
        shared_classes_min = _shared_classes(all_class_ids, dataset_names,
                                             _MIN_DATASETS_FOR_SHARED_CLASS)

        n_shared_mets        = int((all_adf["Class_tier"] == "Shared").sum())
        n_shared_rescue_mets = int((all_adf["Class_tier"] == "Shared-rescue").sum())
        n_private_mets       = int((all_adf["Class_tier"] == "Private").sum())
        n_unclassified       = int((all_adf["Class_tier"] == "Unclassified").sum())
        n_rescue_classes     = len(shared_rescue_pool)

        summary_rows.append({
            "min_depth":                   min_depth,
            "Total_metabolites":           total_metabolites_all,
            "Total_assigned":              total_assigned,
            "Shared_class_metabolites":    n_shared_mets,
            "Shared_rescue_metabolites":   n_shared_rescue_mets,
            "Shared_rescue_classes_n":     n_rescue_classes,
            "Private_class_metabolites":   n_private_mets,
            "Unclassified_metabolites":    n_unclassified,
            "Coverage (%)":                round(coverage * 100, 2),
            "Distinct_classes":            len(union_classes),
            "Shared_all_datasets_n":       len(shared_classes_all),
            "Shared_min_required_n":       len(shared_classes_min),
            "Valid_classes (>=min_size)":  len(union_classes),
            "Mean_assigned_depth":         round(mean_depth, 3),
            "Score":                       score,
        })
        depth_results[min_depth] = {
            "assignments":              assignments_df,
            "all_class_ids":            all_class_ids,
            "shared_class_ids_per_ds":  shared_class_ids_per_ds,
            "private_class_ids_per_ds": private_class_ids_per_ds,
            "shared_rescue_pool":       shared_rescue_pool,
            "smart_rescue_log":         [],
        }

    return summary_rows, depth_results


# -----------------------------------------------------------------------------
# DYNAMIC-MODE CONSOLIDATION PASS (borrowed from grouping mode's Step 6b)
# -----------------------------------------------------------------------------

def consolidate_dynamic_assignments(assignments, datasets, dag, depths, term_names,
                                     best_depth, scope_extra=0, charge_redirect=None,
                                     min_source_members=0,
                                     soft_promotion=False):
    """
    Final consolidation pass for dynamic mode.

    Purpose
    -------
    After Stage-A/B rescue, cross-consistency fix, absorb-into-class, and deep
    rescue have all run, some metabolites are still stuck at a shallow class
    (e.g. "monocarboxylic acid" d11) even though a deeper class is reachable
    on their ancestor chain.  For example, one dataset may place a compound at
    "monocarboxylic acid" while the same compound in another dataset is already
    at "short-chain fatty acid", because Stage-B's path-matching heuristic
    missed it.

    This pass runs in two stages:

      Pass A (compound-first).
        For every compound currently assigned at depth d_current <= best_depth
        + scope_extra, walk its ancestor chain and promote it to the DEEPEST
        ancestor class C such that:
          (a) C has >= MIN_REACH_ANCHOR (=2) distinct reachable ChEBI IDs in
              at least 1 dataset; AND
          (b) C has >= MIN_REACH_RESCUE (=1) reachable ChEBI ID in every
              required dataset (_MIN_DATASETS_FOR_SHARED_CLASS datasets total).

      Pass B (class-first rescue).
        Pass A's tie-break can pick different sibling targets for different
        compounds across datasets, leaving a qualifying class with assignments
        in 2 of 3 datasets ("2-of-3 gap").  Pass B mirrors grouping mode's
        Step 6b rescue: it iterates qualifying targets deepest-first and, for
        any target sitting at exactly one deficit dataset, promotes one
        compound in that deficit dataset whose ancestor walk reaches the
        target (and whose source class would not be hollowed by the move).
        Pass B never demotes, never overrides Pass A, and only fills gaps.

    Reachability is built across the merged metabolite set at the given best
    depth -- the same way grouping mode's `reach` dict is built.

    Notes
    -----
    - Scope: only metabolites at depth <= best_depth + scope_extra are eligible
      for Pass A.  Pass B is not depth-restricted by scope_extra (it only acts
      on targets that already qualify, so any compound reaching such a target
      is eligible).
      scope_extra=0 (conservative): only floor-stuck cases (best_depth only).
      scope_extra=2: also promotes compounds at d+1 and d+2 (wider but may
      displace deliberate Stage-B placements at d12/d13).
    - PROMOTION ONLY: a compound is never moved to a shallower class.
    - Both Pass A and Pass B write `Assignment_stage = "post-depth-promotion"`
      so the post-processing column in Stage_tracking_summary picks them up.
    - min_source_members: collateral-damage guard.  Before promoting compound X
      out of source class Y in dataset D, checks that D's running count for Y
      minus 1 is still >= min_source_members.  If not, the promotion is skipped.
      Check is per-dataset and independent (only D is checked for each promotion).
      Applied to both Pass A and Pass B.  Set to 0 to disable (original behaviour).
    - Each promotion log entry carries a `Pass` field: "A_compound_first" or
      "B_class_first_rescue" for auditability.
    """
    MIN_REACH_ANCHOR  = 2   # >= this many distinct IDs in >= 1 dataset (anchor)
    MIN_REACH_RESCUE  = 1   # >= this many distinct IDs in every required dataset
    SCOPE_DEPTH_LIMIT = best_depth + scope_extra

    dataset_names = list(assignments.keys())

    # ----- Build per-dataset reachability (distinct ChEBI IDs reaching each class) -----
    reach = {ds: {} for ds in dataset_names}
    for ds_name, meta_df, data_df, sample_cols in datasets:
        if ds_name not in reach:
            continue
        for _, row in data_df.iterrows():
            cid = row.get("ChEBI_ID_int")
            if charge_redirect and cid is not None and cid in charge_redirect:
                cid = charge_redirect[cid]
            if cid is None or cid not in dag:
                continue
            ancs = nx.descendants(dag, cid)
            ancs.add(cid)
            for anc_id in ancs:
                anc_depth = depths.get(anc_id, 0)
                if anc_depth < best_depth:
                    continue
                reach[ds_name].setdefault(anc_id, set()).add(cid)

    # Aggregated reach metrics for tie-break
    all_class_nodes = set()
    for ds in dataset_names:
        all_class_nodes.update(reach[ds].keys())
    reach_global_total = {
        cid: sum(len(reach[ds].get(cid, set())) for ds in dataset_names)
        for cid in all_class_nodes
    }
    reach_ds_count = {
        cid: sum(1 for ds in dataset_names if cid in reach[ds])
        for cid in all_class_nodes
    }

    # ----- Exclude leaf compound IDs (only consider class nodes) -----
    input_chebi_ids = set()
    for ds_name, meta_df, data_df, sample_cols in datasets:
        input_chebi_ids.update(
            int(v) for v in data_df["ChEBI_ID_int"].dropna()
            if pd.notna(v) and str(v).strip().lstrip("-").isdigit()
        )

    # ----- Pre-compute, for each class node, whether it qualifies as a target -----
    qualifying = set()
    for cid in all_class_nodes:
        if cid in input_chebi_ids:
            continue
        # (a) anchor condition
        anchor_count = sum(1 for ds in dataset_names
                            if len(reach[ds].get(cid, set())) >= MIN_REACH_ANCHOR)
        if anchor_count < 1:
            continue
        # (b) rescue-presence condition: every required dataset has >= MIN_REACH_RESCUE
        # (here we require ALL of _MIN_DATASETS_FOR_SHARED_CLASS datasets to have presence)
        # Actually: any subset of _MIN_DATASETS_FOR_SHARED_CLASS datasets must have presence.
        # The simpler check: count datasets with >=1 reach, must be >= _MIN_DATASETS_FOR_SHARED_CLASS
        ds_with_presence = sum(1 for ds in dataset_names
                                if len(reach[ds].get(cid, set())) >= MIN_REACH_RESCUE)
        if ds_with_presence < _MIN_DATASETS_FOR_SHARED_CLASS:
            continue
        qualifying.add(cid)

    log(f"  Consolidation pass: {len(qualifying)} qualifying target classes")

    # ----- Build per-dataset source-class running counts (collateral-damage guard) -----
    # source_class_counts[ds_name][class_id] = current number of metabolites
    # assigned to that class in that dataset.  Decremented each time a promotion
    # is applied, so the guard reflects the live state as the loop progresses.
    source_class_counts: dict[str, dict[int, int]] = {ds: {} for ds in dataset_names}
    if min_source_members > 0 or soft_promotion:
        for ds_name, adf in assignments.items():
            for _, row in adf.iterrows():
                a_id = row.get("Assigned_ChEBI_ID")
                if pd.notna(a_id):
                    cls_int = int(a_id)
                    source_class_counts[ds_name][cls_int] = (
                        source_class_counts[ds_name].get(cls_int, 0) + 1
                    )

    # Soft-promotion helpers.
    def _drops_source_out_of_shared(class_id, ds_name):
        """True if removing one member of class_id from ds_name would drop it
        out of the shared-all-datasets set: it is currently present in every
        dataset but would become empty in ds_name."""
        if class_id is None:
            return False
        if not all(source_class_counts[d].get(class_id, 0) >= 1 for d in dataset_names):
            return False   # not currently shared -> nothing to protect
        return source_class_counts[ds_name].get(class_id, 0) - 1 < 1

    _anc_cache: dict[int, set] = {}
    def _is_subtype(target_id, parent_id):
        """True if target_id is a more-specific subtype of parent_id (same
        branch): parent_id is an ontological ancestor of target_id."""
        if target_id not in _anc_cache:
            _anc_cache[target_id] = nx.descendants(dag, target_id)
        return parent_id in _anc_cache[target_id]

    # ----- Live per-dataset class assignment sets -----
    # Tracks which classes are currently assigned in which datasets.  Used by
    # Pass B (class-first rescue) to identify qualifying targets that have
    # assignments in some datasets but are missing from others ("deficit"
    # datasets).  Pass A keeps this in sync with each promotion it applies
    # so that Pass B sees the up-to-date state.
    live_assigned: dict[str, set] = {ds: set() for ds in dataset_names}
    for ds_name, adf in assignments.items():
        if adf.empty or "Assigned_ChEBI_ID" not in adf.columns:
            continue
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        live_assigned[ds_name] = set(valid["Assigned_ChEBI_ID"].dropna().astype(int))

    # ----- Walk through each compound's assignment, try to promote -----
    promotions = []
    for ds_name, adf in assignments.items():
        if adf.empty:
            continue
        if "Assigned_ChEBI_ID" not in adf.columns:
            continue
        for idx, row in adf.iterrows():
            a_id = row.get("Assigned_ChEBI_ID")
            if pd.isna(a_id):
                continue
            a_depth = row.get("Assigned_Depth")
            if pd.isna(a_depth):
                continue
            a_depth = float(a_depth)
            # Restricted scope: only target shallow assignments
            if a_depth > SCOPE_DEPTH_LIMIT:
                continue

            cid = row.get("ChEBI_ID_int")
            if charge_redirect and cid is not None and cid in charge_redirect:
                cid = charge_redirect[cid]
            if cid is None or cid not in dag:
                continue

            # Walk ancestor chain, deepest-first
            ancs = nx.descendants(dag, cid)
            ancs.add(cid)
            cur_class = int(a_id)
            candidates = [(a, depths.get(a, 0)) for a in ancs
                          if depths.get(a, 0) > a_depth   # strictly deeper than current
                          and a in qualifying
                          # soft promotion: only descend within the same branch,
                          # i.e. to a more-specific subtype of the current class.
                          and (not soft_promotion or _is_subtype(a, cur_class))]
            if not candidates:
                continue

            # Pick deepest qualifying ancestor.  Tie-break order (v8):
            #   1. highest depth (most specific)
            #   2. smallest total reach (more specific / less generic class)
            #   3. highest dataset coverage in the reach map (more shared structure)
            #   4. lowest ChEBI ID (stable, deterministic tie-break)
            #
            # This rule is intentionally STATELESS: a given (compound, candidate-set)
            # always produces the same choice regardless of processing order, so all
            # datasets converge on the same target class when siblings tie at the
            # same depth.  A previous attempt at a "consensus" tie-break (preferring
            # targets already chosen in other datasets) introduced path-dependent
            # selection that, paradoxically, reduced cross-dataset alignment.
            candidates.sort(key=lambda x: (
                -x[1],
                reach_global_total.get(x[0], 10**9),
                -reach_ds_count.get(x[0], 0),
                x[0]
            ))
            new_cid, new_depth = candidates[0]

            # ----- Source-class guard -----
            old_class_id_int = int(a_id) if pd.notna(a_id) else None
            if soft_promotion:
                # Soft guard: never drop the source class out of the shared set.
                if _drops_source_out_of_shared(old_class_id_int, ds_name):
                    continue
            elif min_source_members > 0 and old_class_id_int is not None:
                current_count = source_class_counts[ds_name].get(old_class_id_int, 0)
                if current_count - 1 < min_source_members:
                    continue   # skip -- would hollow the source class in this dataset

            old_class_name = row.get("Assigned_Class_Name")
            promotions.append({
                "Dataset":            ds_name,
                "Metabolite":         row.get("Metabolite_name"),
                "Input_ChEBI_ID":     row.get("ChEBI_ID_int"),
                "Old_Class_ID":       int(a_id) if pd.notna(a_id) else None,
                "Old_Class_Name":     old_class_name,
                "Old_Depth":          int(a_depth),
                "New_Class_ID":       int(new_cid),
                "New_Class_Name":     term_names.get(new_cid, "Unknown"),
                "New_Depth":          int(new_depth),
                "Steps_promoted":     int(new_depth - a_depth),
                "Pass":               "A_compound_first",
            })
            adf.at[idx, "Assigned_ChEBI_ID"]    = int(new_cid)
            adf.at[idx, "Assigned_Class_Name"]  = term_names.get(new_cid, "Unknown")
            adf.at[idx, "Assigned_Depth"]       = float(new_depth)
            if "Assignment_stage" in adf.columns:
                adf.at[idx, "Assignment_stage"] = "post-depth-promotion"
            if "Rescue_method" in adf.columns:
                old_rm = adf.at[idx, "Rescue_method"]
                adf.at[idx, "Rescue_method"] = (
                    f"consolidate_promoted_from_{old_class_name}"
                    if pd.isna(old_rm) or old_rm in (None, "", "direct")
                    else f"{old_rm};consolidate_promoted")

            # Decrement the source class count for this dataset now that the
            # promotion has been applied, so subsequent candidates for the same
            # source class see the updated (live) count.
            if (min_source_members > 0 or soft_promotion) and old_class_id_int is not None:
                source_class_counts[ds_name][old_class_id_int] = max(
                    0, source_class_counts[ds_name].get(old_class_id_int, 0) - 1
                )

            # Update the live consensus tracker: this dataset now has the
            # target class assigned, which steers later compounds (in this and
            # other datasets) toward the same target when tie-breaks arise.
            live_assigned[ds_name].add(int(new_cid))

    n_pass_a = len(promotions)
    log(f"  Depth-promotion Pass A (compound-first): {n_pass_a} promotions")

    # ------------------------------------------------------------------
    # Pass B -- class-first rescue.
    # ------------------------------------------------------------------
    # Pass A walks compounds and picks each compound's deepest qualifying
    # ancestor independently.  When two sibling classes share the same depth
    # (e.g. 'N-acetyl-L-amino acid' and 'N-acyl-L-alpha-amino acid' both at
    # d=13), the tie-break can pick different siblings for different compounds
    # in different datasets.  The result: a qualifying target ends up with
    # assignments in only 2 of 3 datasets, so it is not counted as shared.
    #
    # Pass B mirrors grouping-mode's Step 6b rescue logic.  It iterates over
    # qualifying target classes (deepest first) and, for any class with
    # assignments in (>= _MIN_DATASETS_FOR_SHARED_CLASS - 1) datasets but
    # missing from at least one "deficit" dataset, looks for a compound in
    # the deficit dataset whose ancestor walk reaches the target.  If one
    # exists, is currently at a less-specific class, and the per-dataset
    # collateral-damage guard still permits the move, the compound is promoted.
    #
    # Pass B never demotes; it never overrides Pass A; it only fills 2-of-3
    # gaps left by Pass A.  Coverage is unaffected (no compound is moved out
    # of an assignment, only to a deeper one).
    # ------------------------------------------------------------------

    # Live per-dataset class assignments after Pass A.  Pass A already kept
    # `live_assigned` in sync with each promotion it applied, so we reuse it
    # directly (no rebuild needed).
    live_class_ids = live_assigned

    # For each qualifying target, find deficit datasets
    # (those without any live assignment to it) -- iterate deepest first so
    # specific classes are filled before broader ones.
    qualifying_sorted = sorted(qualifying,
                                key=lambda c: (-depths.get(c, 0),
                                               reach_global_total.get(c, 10**9),
                                               -reach_ds_count.get(c, 0),
                                               c))

    pass_b_count = 0
    for tgt_id in qualifying_sorted:
        tgt_depth = depths.get(tgt_id, 0)
        # Datasets currently assigning at least one compound to this class
        ds_with_assignment = {ds for ds in dataset_names
                              if tgt_id in live_class_ids[ds]}
        # Skip if already shared (no deficit) or too far from shared
        # (would need >1 rescue, which is risky -- leave to be flagged).
        n_with = len(ds_with_assignment)
        if n_with == 0:
            continue
        if n_with >= _MIN_DATASETS_FOR_SHARED_CLASS:
            continue
        deficit = [ds for ds in dataset_names if ds not in ds_with_assignment]
        # Only act when the target is exactly one rescue short of shared.
        # In the canonical 3-dataset / require-all setup that means
        # n_with == 2 and len(deficit) == 1.  Multi-deficit targets would
        # need more than one rescue, which carries higher collateral risk
        # for the source-class guard and is left to a future Pass A re-run.
        if n_with < _MIN_DATASETS_FOR_SHARED_CLASS - 1:
            continue

        # For each deficit dataset, attempt to find one rescue candidate.
        # Loops across deficit list to be robust if the user reduces
        # _MIN_DATASETS_FOR_SHARED_CLASS to 2 or fewer (rare, but supported).
        for ds_name in deficit:
            adf = assignments[ds_name]
            if adf.empty or "Assigned_ChEBI_ID" not in adf.columns:
                continue

            # Find rescue candidates: compounds in this deficit dataset whose
            # ancestor walk includes tgt_id AND whose current assignment is at
            # strictly shallower depth (so the move is a true promotion, not
            # a lateral sibling swap that would steal from another class).
            best_candidate = None    # (idx, current_depth, current_class_id_int, cid_in)
            best_key = None          # tuple used to choose between candidates
            for idx, row in adf.iterrows():
                cid_in = row.get("ChEBI_ID_int")
                if charge_redirect and cid_in is not None and cid_in in charge_redirect:
                    cid_in = charge_redirect[cid_in]
                if cid_in is None or cid_in not in dag:
                    continue
                # Does this compound reach the target?
                ancs = nx.descendants(dag, cid_in)
                ancs.add(cid_in)
                if tgt_id not in ancs:
                    continue

                cur_id = row.get("Assigned_ChEBI_ID")
                cur_depth_val = row.get("Assigned_Depth")
                if pd.isna(cur_id) or pd.isna(cur_depth_val):
                    continue
                cur_depth = float(cur_depth_val)
                # Strictly deeper move only (no lateral sibling swaps).
                if tgt_depth <= cur_depth:
                    continue

                cur_id_int = int(cur_id)
                # Same-branch restriction: only rescue toward a subtype of the
                # compound's current class.
                if soft_promotion and not _is_subtype(tgt_id, cur_id_int):
                    continue
                # Guard: would removing this compound hollow its current source
                # class in this dataset?
                if soft_promotion:
                    if _drops_source_out_of_shared(cur_id_int, ds_name):
                        continue
                elif min_source_members > 0:
                    current_count = source_class_counts[ds_name].get(cur_id_int, 0)
                    if current_count - 1 < min_source_members:
                        continue   # this candidate would damage its source class

                # Prefer candidates whose current source class has the MOST
                # remaining headroom (safest to promote out of), then deepest
                # source depth (most committed compound), then lowest input ID.
                current_count = source_class_counts[ds_name].get(cur_id_int, 0)
                headroom = current_count - 1 - min_source_members
                key = (-headroom, -cur_depth, int(cid_in))
                if best_key is None or key < best_key:
                    best_key = key
                    best_candidate = (idx, cur_depth, cur_id_int, cid_in)

            if best_candidate is None:
                continue

            idx, cur_depth, cur_id_int, cid_in = best_candidate
            row = adf.loc[idx]
            old_class_name = row.get("Assigned_Class_Name")

            # Apply the promotion
            adf.at[idx, "Assigned_ChEBI_ID"]    = int(tgt_id)
            adf.at[idx, "Assigned_Class_Name"]  = term_names.get(tgt_id, "Unknown")
            adf.at[idx, "Assigned_Depth"]       = float(tgt_depth)
            if "Assignment_stage" in adf.columns:
                adf.at[idx, "Assignment_stage"] = "post-depth-promotion"
            if "Rescue_method" in adf.columns:
                old_rm = adf.at[idx, "Rescue_method"]
                adf.at[idx, "Rescue_method"] = (
                    f"consolidate_class_rescued_from_{old_class_name}"
                    if pd.isna(old_rm) or old_rm in (None, "", "direct")
                    else f"{old_rm};consolidate_class_rescued")

            # Update live state for subsequent Pass-B iterations
            live_class_ids[ds_name].add(int(tgt_id))
            if min_source_members > 0 or soft_promotion:
                source_class_counts[ds_name][cur_id_int] = max(
                    0, source_class_counts[ds_name].get(cur_id_int, 0) - 1
                )
                source_class_counts[ds_name][int(tgt_id)] = (
                    source_class_counts[ds_name].get(int(tgt_id), 0) + 1
                )

            promotions.append({
                "Dataset":            ds_name,
                "Metabolite":         row.get("Metabolite_name"),
                "Input_ChEBI_ID":     row.get("ChEBI_ID_int"),
                "Old_Class_ID":       cur_id_int,
                "Old_Class_Name":     old_class_name,
                "Old_Depth":          int(cur_depth),
                "New_Class_ID":       int(tgt_id),
                "New_Class_Name":     term_names.get(tgt_id, "Unknown"),
                "New_Depth":          int(tgt_depth),
                "Steps_promoted":     int(tgt_depth - cur_depth),
                "Pass":               "B_class_first_rescue",
            })
            pass_b_count += 1

    if pass_b_count:
        log(f"  Depth-promotion Pass B (class-first rescue): "
            f"{pass_b_count} additional promotions to lift 2-of-3 targets to shared")
    else:
        log(f"  Depth-promotion Pass B (class-first rescue): no additional rescues needed")

    # Refresh all_class_ids from promoted assignments
    new_all_class_ids = {}
    for ds_name, adf in assignments.items():
        if adf.empty or "Assigned_ChEBI_ID" not in adf.columns:
            new_all_class_ids[ds_name] = set()
            continue
        valid = adf[adf["Assigned_ChEBI_ID"].notna()]
        new_all_class_ids[ds_name] = set(
            valid["Assigned_ChEBI_ID"].dropna().astype(int))

    log(f"  Consolidation pass: promoted {len(promotions)} metabolites to deeper classes",
        "OK")
    return assignments, new_all_class_ids, promotions


# -----------------------------------------------------------------------------
# MAIN
# -----------------------------------------------------------------------------



# =============================================================================
# ssCCA integration: in-memory Dataset <-> assignment frames, and run()
# =============================================================================

def _dataset_to_frames(ds):
    """Build the (meta_df, data_df, sample_cols) frames the assignment core
    expects from an in-memory Dataset. UpperClass_ChEBI is unused (None); the
    DAG climbs from the ChEBI ID."""
    sample_cols = list(ds.samples)
    names = list(ds.intensities.index)
    mat = ds.intensities.values

    def _safe_int(x):
        try:
            return int(float(x))
        except (TypeError, ValueError):
            return None

    recs = []
    for i, m in enumerate(names):
        chebi = str(ds.chebi_id.get(m, "")).strip()
        chebi = chebi if chebi and chebi.lower() not in ("nan", "-", "") else None
        rec = {"Metabolite_name": m, "ChEBI_ID": chebi, "UpperClass_ChEBI": None}
        for j, sc in enumerate(sample_cols):
            rec[sc] = mat[i, j]
        recs.append(rec)
    data_df = pd.DataFrame(recs, columns=["Metabolite_name", "ChEBI_ID", "UpperClass_ChEBI"] + sample_cols)
    for sc in sample_cols:
        data_df[sc] = pd.to_numeric(data_df[sc], errors="coerce")
    data_df["ChEBI_ID_int"] = data_df["ChEBI_ID"].apply(_safe_int)
    data_df["UpperClass_ChEBI_int"] = None

    mrecs = []
    for factor, vals in ds.metadata.items():
        rec = {"Metabolite_name": factor, "ChEBI_ID": "-", "UpperClass_ChEBI": "-"}
        for j, sc in enumerate(sample_cols):
            rec[sc] = vals[j] if j < len(vals) else ""
        mrecs.append(rec)
    meta_df = pd.DataFrame(mrecs, columns=["Metabolite_name", "ChEBI_ID", "UpperClass_ChEBI"] + sample_cols)
    return meta_df, data_df, sample_cols


def _assignments_to_classes(ds_frames, depth_results, best_depth):
    """Map metabolite -> assigned class name per dataset from the best-depth
    assignments (same mapping the CSV writer used)."""
    assignments = depth_results[best_depth]["assignments"]
    out = {}
    for ds_name, meta_df, data_df, sample_cols in ds_frames:
        adf = assignments.get(ds_name, pd.DataFrame())
        lookup = {}
        if not adf.empty and "Assigned_Class_Name" in adf.columns:
            valid = adf[adf["Assigned_ChEBI_ID"].notna()]
            for _, row in valid.iterrows():
                lookup[str(row["Metabolite_name"]).strip()] = str(row["Assigned_Class_Name"])
        out[ds_name] = lookup
    return out


def _assignments_to_depths(ds_frames, depth_results, best_depth):
    """Map metabolite -> assigned ChEBI DAG depth per dataset (the real depth the
    dynamic pipeline settled on, not the config's nominal depth)."""
    assignments = depth_results[best_depth]["assignments"]
    out = {}
    for ds_name, meta_df, data_df, sample_cols in ds_frames:
        adf = assignments.get(ds_name, pd.DataFrame())
        lookup = {}
        if not adf.empty and "Assigned_Depth" in adf.columns:
            valid = adf[adf["Assigned_ChEBI_ID"].notna()]
            for _, row in valid.iterrows():
                d = row.get("Assigned_Depth")
                lookup[str(row["Metabolite_name"]).strip()] = (
                    float(d) if d is not None and str(d) != "nan" else None)
        out[ds_name] = lookup
    return out


def run(datasets, config):
    """Assign a ChEBI-DAG chemical class to every metabolite of every dataset.

    Reproduces the original orchestration at a single fixed depth
    (config.chebi_depth): build DAG -> parse -> grid search (one depth) ->
    dynamic-mode post-processing -> class extraction.
    """
    global MIN_DEPTH_RANGE, PIPELINE_MODE, MIN_CLASS_SIZE
    global DATASET_NAMES, _MIN_DATASETS_FOR_SHARED_CLASS

    depth = int(config.chebi_depth)
    MIN_DEPTH_RANGE = range(depth, depth + 1)      # single fixed depth: no grid / no scoring choice
    PIPELINE_MODE = config.effective_chebi_pipeline_mode()   # "dynamic" | integer (single dataset -> 2)
    MIN_CLASS_SIZE = int(getattr(config, "min_class_size", 2))
    names = list(datasets.keys())
    DATASET_NAMES = names
    _MIN_DATASETS_FOR_SHARED_CLASS = len(names)

    ds_frames = []
    for name in names:
        meta_df, data_df, sample_cols = _dataset_to_frames(datasets[name])
        ds_frames.append((name, meta_df, data_df, sample_cols))

    ontology_source = getattr(config, "chebi_ontology_source", "obo")
    if ontology_source == "api":
        # Build only the sub-graph the data touches, by querying the EBI API and
        # walking parents. No 400 MB download, but slower first run (cached).
        from .chebi_online import build_chebi_dag_online
        seed_ids = set()
        for _, _, data_df, _ in ds_frames:
            for cid in data_df["ChEBI_ID_int"].dropna().tolist():
                try:
                    seed_ids.add(int(cid))
                except (ValueError, TypeError):
                    continue
        dag, term_names, charge_redirect = build_chebi_dag_online(
            seed_ids, config.cache_dir, log=log)
    else:
        # One shared resolver + downloader decides where the OBO lives (obo_path
        # or cache_dir/chebi.obo) and fetches it if missing, so every stage agrees.
        from ..chem_lookup import ensure_obo
        obo_path = ensure_obo(config, log_fn=log)
        dag, term_names, charge_redirect = build_chebi_dag(obo_path)
    depths = compute_depths(dag)

    if is_grouping_mode():
        summary_rows, depth_results = run_class_only_grid_search(
            ds_frames, dag, depths, term_names, charge_redirect=charge_redirect)
    else:
        summary_rows, depth_results = run_grid_search(
            ds_frames, dag, depths, term_names, charge_redirect=charge_redirect)

    best_depth = _best_depth_from_rows(summary_rows)
    best_assigns = depth_results[best_depth]["assignments"]
    best_cls_ids = depth_results[best_depth]["all_class_ids"]

    if not is_grouping_mode():
        best_assigns, best_cls_ids, _ = reduce_redundancy(
            best_assigns, best_cls_ids, dag, depths, term_names,
            mode=_REDUNDANCY_MODE, overlap_threshold=_REDUNDANCY_OVERLAP_THRESHOLD)
        depth_results[best_depth]["assignments"] = best_assigns
        depth_results[best_depth]["all_class_ids"] = best_cls_ids

        best_assigns, best_cls_ids, _ = enforce_cross_dataset_class_consistency(
            best_assigns, best_cls_ids, dag, depths, term_names, min_depth=best_depth)
        depth_results[best_depth]["assignments"] = best_assigns
        depth_results[best_depth]["all_class_ids"] = best_cls_ids

        if ABSORB_INTO_CLASS_MAX_STEPS > 0:
            best_assigns, best_cls_ids, _ = absorb_specific_into_class(
                best_assigns, best_cls_ids, dag, depths, term_names,
                best_depth=best_depth, max_steps=ABSORB_INTO_CLASS_MAX_STEPS)
            depth_results[best_depth]["assignments"] = best_assigns
            depth_results[best_depth]["all_class_ids"] = best_cls_ids

        if DEEP_RESCUE_ENABLED:
            best_assigns, best_cls_ids, _ = rescue_deep_excluded(
                best_assigns, best_cls_ids, dag, depths, term_names,
                min_depth=best_depth, extra_steps=DEEP_RESCUE_MAX_STEPS)
            depth_results[best_depth]["assignments"] = best_assigns
            depth_results[best_depth]["all_class_ids"] = best_cls_ids

        if DEPTH_PROMOTION_ENABLED:
            best_assigns, best_cls_ids, _ = consolidate_dynamic_assignments(
                best_assigns, ds_frames, dag, depths, term_names,
                best_depth=best_depth, scope_extra=DEPTH_PROMOTION_SCOPE,
                charge_redirect=charge_redirect,
                min_source_members=DEPTH_PROMOTION_MIN_CLASS_MEMBERS,
                soft_promotion=SOFT_DEPTH_PROMOTION)
            depth_results[best_depth]["assignments"] = best_assigns
            depth_results[best_depth]["all_class_ids"] = best_cls_ids

        if COMPOUND_CONSISTENCY_ENABLED:
            best_assigns, best_cls_ids, _ = reconcile_compound_consistency(
                best_assigns, best_cls_ids, ds_frames, dag, depths, term_names,
                best_depth=best_depth, charge_redirect=charge_redirect)
            depth_results[best_depth]["assignments"] = best_assigns
            depth_results[best_depth]["all_class_ids"] = best_cls_ids

    class_maps = _assignments_to_classes(ds_frames, depth_results, best_depth)
    depth_maps = _assignments_to_depths(ds_frames, depth_results, best_depth)
    for name in names:
        lookup = class_maps[name]
        dmap = depth_maps[name]
        datasets[name].chemical_class = {
            m: lookup.get(str(m).strip(), "Unclassified") for m in datasets[name].metabolites}
        datasets[name].assigned_depth = {
            m: dmap.get(str(m).strip()) for m in datasets[name].metabolites}
    return datasets
