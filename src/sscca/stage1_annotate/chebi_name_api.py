"""
Online name -> ChEBI ID resolution.

An alternative to the ChemEquivMapper cascade that needs neither ChemEquivMapper
nor a local ChEBI OBO. It resolves each metabolite name to a ChEBI ID by querying
EBI's ChEBI search service, so a ChEBI-DAG run can be done fully online.

Two endpoints are tried, in order, so a change or outage at one does not break
the path:
  1. the ChEBI backend search  (ebi.ac.uk/chebi/backend/api/public/es_search)
  2. the OLS4 search           (ebi.ac.uk/ols4/api/search?ontology=chebi)

Every lookup is cached to disk in ``cache_dir`` so reruns are fast and stable.
This is simpler than the ChemEquivMapper cascade (no RefMet standardisation, no
KEGG/Reactome enrichment, no is_a rescue): it takes the best-scoring exact-ish
name or synonym match. For the most complete resolution, use ChemEquivMapper with
a local OBO instead.
"""
from __future__ import annotations

import json
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional

import requests

_CHEBI_BACKEND = "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/"
_OLS4_SEARCH = "https://www.ebi.ac.uk/ols4/api/search"
_TIMEOUT = 30
_MAX_RETRIES = 3
_RETRY_BACKOFF = 0.5
_MAX_WORKERS = 6


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(s or "").strip().lower())


def _cache_path(cache_dir: str) -> Path:
    return Path(cache_dir) / "chebi_name_api.json"


def _load_cache(cache_dir: str) -> Dict[str, str]:
    p = _cache_path(cache_dir)
    if p.exists():
        try:
            with open(p, "r", encoding="utf-8") as fh:
                return json.load(fh)
        except (ValueError, OSError):
            return {}
    return {}


def _save_cache(cache_dir: str, cache: Dict[str, str]) -> None:
    p = _cache_path(cache_dir)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(cache, fh)
    os.replace(tmp, p)


def _bare(chebi: str) -> str:
    """'CHEBI:16797' or 'http://purl.obolibrary.org/obo/CHEBI_16797' -> '16797'."""
    if not chebi:
        return ""
    m = re.search(r"CHEBI[:_](\d+)", str(chebi))
    return m.group(1) if m else ""


def _query_backend(name: str, session: requests.Session) -> Optional[str]:
    """Best ChEBI id for a name from the ChEBI backend search, or None."""
    try:
        r = session.get(_CHEBI_BACKEND, params={"term": name, "size": 5}, timeout=_TIMEOUT)
        r.raise_for_status()
        data = r.json()
    except Exception:
        return None
    items = None
    if isinstance(data, dict):
        for key in ("results", "hits", "data", "items"):
            if isinstance(data.get(key), list):
                items = data[key]
                break
    elif isinstance(data, list):
        items = data
    if not items:
        return None
    q = _norm(name)
    best_exact, best_any = None, None
    for it in items:
        if not isinstance(it, dict):
            continue
        cid = _bare(it.get("chebi_accession") or it.get("chebiId") or it.get("id")
                    or it.get("chebi_id") or "")
        if not cid:
            continue
        nm = it.get("name") or it.get("ascii_name") or it.get("chebiAsciiName") or ""
        if best_any is None:
            best_any = cid
        if _norm(nm) == q and best_exact is None:
            best_exact = cid
    return best_exact or best_any


def _query_ols4(name: str, session: requests.Session) -> Optional[str]:
    """Best ChEBI id for a name from the OLS4 search, or None."""
    try:
        r = session.get(_OLS4_SEARCH,
                        params={"q": name, "ontology": "chebi", "rows": 5,
                                "exact": "false"}, timeout=_TIMEOUT)
        r.raise_for_status()
        docs = (r.json().get("response", {}) or {}).get("docs", [])
    except Exception:
        return None
    q = _norm(name)
    best_exact, best_any = None, None
    for d in docs:
        cid = _bare(d.get("obo_id") or d.get("short_form") or d.get("iri") or "")
        if not cid:
            continue
        if best_any is None:
            best_any = cid
        if _norm(d.get("label", "")) == q and best_exact is None:
            best_exact = cid
    return best_exact or best_any


def _resolve_one(name: str, session: requests.Session) -> str:
    for attempt in range(_MAX_RETRIES):
        cid = _query_backend(name, session) or _query_ols4(name, session)
        if cid:
            return cid
        if attempt < _MAX_RETRIES - 1:
            time.sleep(_RETRY_BACKOFF * (attempt + 1))
    return ""


def resolve_names(names: List[str], cache_dir: str, log=None) -> Dict[str, str]:
    """Return {name: bare ChEBI id} ('' when nothing matches), querying the EBI
    ChEBI search API and caching results to ``cache_dir``."""
    def _log(msg, level="INFO"):
        if log is not None:
            log(msg, level)

    cache = _load_cache(cache_dir)
    todo = [n for n in dict.fromkeys(names) if n and n not in cache]
    if todo:
        _log(f"Online ChEBI name lookup: querying {len(todo)} names via the EBI "
             f"ChEBI search API (cached in {cache_dir}) ...")
        session = requests.Session()
        session.headers.update({"Accept": "application/json"})
        with ThreadPoolExecutor(max_workers=_MAX_WORKERS) as ex:
            results = list(ex.map(lambda n: _resolve_one(n, session), todo))
        for n, cid in zip(todo, results):
            cache[n] = cid
        _save_cache(cache_dir, cache)
        hits = sum(1 for n in todo if cache.get(n))
        _log(f"Resolved {hits}/{len(todo)} new names to a ChEBI ID.", "OK")
    return {n: cache.get(n, "") for n in names}
