"""
Online ChEBI DAG construction.

Builds the same ``(dag, term_names, charge_redirect)`` triple as the OBO parser,
but without downloading the ~400 MB OBO file. Instead it queries the EBI ChEBI
REST API for the ``is a`` parents of each ChEBI ID that appears in the data, then
walks parent-of-parent up to the ontology roots, assembling only the sub-graph
the datasets actually touch.

This mirrors the approach used by SPCCA (kuutti-vaa/SPCCA), with one important
addition: every parent lookup is cached to disk in ``cache_dir`` so a second run
is fast and reproducible, rather than re-querying the live service each time.

Trade-off, stated plainly: the first run makes one HTTP request per distinct
ChEBI ID encountered (metabolites plus all their ancestors), so it is slow and
depends on the EBI service being reachable and stable. For a fast, fully
reproducible run, download the OBO once (``chebi_ontology_source="obo"``); the
result of both paths is the same ontology structure.
"""
from __future__ import annotations

import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import networkx as nx
import requests

# The EBI ChEBI backend endpoint that returns ontology relations for one term.
_PARENTS_URL = "https://www.ebi.ac.uk/chebi/backend/api/public/ontology/parents/{cid}/"
_REQUEST_TIMEOUT = 30
_MAX_RETRIES = 3
_RETRY_BACKOFF = 0.5
_MAX_WORKERS = 8


_TAG_RE = re.compile(r"<[^>]+>")


def strip_html(name: str) -> str:
    """Remove HTML markup ChEBI returns in names (<em>, <small>, <i>, ...).

    ChEBI's API returns display names with markup around italicised stereo- and
    locant descriptors (e.g. '<em>N</em>-acetyl-<small>L</small>-amino acid'),
    whereas the OBO carries them as plain text. Stripping the tags makes API
    class names match the OBO ones, so the two ontology sources agree.
    """
    if not name:
        return ""
    return _TAG_RE.sub("", str(name)).strip()


def _cache_path(cache_dir: str) -> Path:
    return Path(cache_dir) / "chebi_online_parents.json"


def _load_cache(cache_dir: str) -> Dict[str, list]:
    p = _cache_path(cache_dir)
    if p.exists():
        try:
            with open(p, "r", encoding="utf-8") as fh:
                return json.load(fh)
        except (ValueError, OSError):
            return {}
    return {}


def _save_cache(cache_dir: str, cache: Dict[str, list]) -> None:
    p = _cache_path(cache_dir)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(cache, fh)
    os.replace(tmp, p)


def _fetch_parents(cid: int, session: requests.Session) -> List[Tuple[int, str]]:
    """Return the ``is a`` parents of one ChEBI id as (parent_id, parent_name).

    Returns an empty list for roots or on a persistent failure (the walk simply
    stops there, exactly as it does at an ontology root).
    """
    url = _PARENTS_URL.format(cid=cid)
    for attempt in range(_MAX_RETRIES):
        try:
            resp = session.get(url, timeout=_REQUEST_TIMEOUT)
            resp.raise_for_status()
            data = resp.json()
            relations = (data.get("ontology_relations", {})
                             .get("outgoing_relations", []))
            parents = []
            for rel in relations:
                if rel.get("relation_type") == "is a":
                    try:
                        pid = int(str(rel["final_id"]).replace("CHEBI:", ""))
                    except (ValueError, KeyError):
                        continue
                    parents.append((pid, strip_html(rel.get("final_name", ""))))
            return parents
        except Exception:
            if attempt < _MAX_RETRIES - 1:
                time.sleep(_RETRY_BACKOFF * (attempt + 1))
    return []


def build_chebi_dag_online(seed_ids: Set[int], cache_dir: str,
                           log=None) -> Tuple[nx.DiGraph, Dict[int, str], dict]:
    """Build the ChEBI ``is a`` DAG for ``seed_ids`` and all their ancestors.

    Returns ``(dag, term_names, charge_redirect)`` with the same shape the OBO
    parser produces: integer node ids, child -> parent edges, a ``name`` attribute
    per node, and ``term_names`` mapping id -> name. ``charge_redirect`` is empty
    for the online path (charge normalisation is an OBO-only enhancement).
    """
    def _log(msg, level="INFO"):
        if log is not None:
            log(msg, level)

    cache = _load_cache(cache_dir)          # {str(cid): [[pid, name], ...]}
    session = requests.Session()
    session.headers.update({"Accept": "application/json"})

    dag = nx.DiGraph()
    term_names: Dict[int, str] = {}

    seeds = {int(s) for s in seed_ids if s is not None}
    _log(f"Online ChEBI: resolving {len(seeds)} seed IDs and their ancestors "
         f"via the EBI API (cached in {cache_dir}) ...")

    frontier: Set[int] = set(seeds)
    visited: Set[int] = set()
    n_fetched = 0

    while frontier:
        # Split the frontier into cached and to-fetch.
        to_fetch = [cid for cid in frontier if str(cid) not in cache]
        if to_fetch:
            with ThreadPoolExecutor(max_workers=_MAX_WORKERS) as ex:
                results = list(ex.map(lambda c: _fetch_parents(c, session), to_fetch))
            for cid, parents in zip(to_fetch, results):
                cache[str(cid)] = [[pid, name] for pid, name in parents]
            n_fetched += len(to_fetch)
            if n_fetched and n_fetched % 200 < len(to_fetch):
                _save_cache(cache_dir, cache)      # periodic checkpoint
                _log(f"  ... {n_fetched} ChEBI terms fetched so far.")

        next_frontier: Set[int] = set()
        for cid in frontier:
            visited.add(cid)
            dag.add_node(cid)
            for pid, pname in cache.get(str(cid), []):
                dag.add_edge(cid, pid)          # child -> parent (is_a)
                pname = strip_html(pname)       # clean names from older caches too
                if pname:
                    term_names[pid] = pname
                if pid not in visited:
                    next_frontier.add(pid)
        frontier = next_frontier - visited

    # Fill any names still missing (seed nodes carry no name from the parent walk).
    for node in dag.nodes():
        dag.nodes[node].setdefault("name", term_names.get(node, ""))
        term_names.setdefault(node, dag.nodes[node]["name"])

    _save_cache(cache_dir, cache)
    _log(f"Online DAG built: {dag.number_of_nodes():,} nodes, "
         f"{dag.number_of_edges():,} edges ({n_fetched} fetched, "
         f"{len(seeds) - n_fetched if len(seeds) > n_fetched else 0} from cache).",
         "OK")
    return dag, term_names, {}
