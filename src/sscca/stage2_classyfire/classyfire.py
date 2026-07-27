"""
Stage 2 (ClassyFire) - chemical class assignment
================================================
Assigns a ClassyFire class to each metabolite by resolving it to a structure and
querying the ClassyFire API. Structure resolution walks a chain, first success
winning: a pre-computed InChIKey entity lookup, a SMILES batch, an IUPAC-name
batch, then a PubChem fallback that supplies an InChIKey/SMILES. The requested
class level is then read from the result; ``smart`` compares direct_parent vs
subclass across the datasets and picks whichever keeps coverage while adding
granularity.

Reads : a dataset's metabolite names (and RefMet names / ChEBI IDs when present).
Writes: the chemical class for each metabolite.

See README.md for the fixed settings.
"""
from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests

from .. import chem_lookup
from ..chem_lookup import (UNCLASSIFIED, is_wildcard_smiles, load_cache, load_obo,
                          pubchem_fetch, pubchem_search_terms,
                          resolve_chebi_from_name, save_cache)
from ..dataflow import Dataset
from ..stage2_refmet import fetch_refmet

log = logging.getLogger(__name__)

# Fixed settings (see README.md)
_CF_QUERY_URL = "http://classyfire.wishartlab.com/queries.json"
_CF_ENTITY_URL = "http://classyfire.wishartlab.com/entities/{inchikey}.json"
_CF_RESULT_URL = "http://classyfire.wishartlab.com/queries/{qid}.json"
REQUEST_TIMEOUT = 30
MAX_RETRIES = 2
REQUEST_DELAY_SECONDS = 0.3
CLASSYFIRE_BATCH_SIZE = 25
CLASSYFIRE_POLL_INTERVAL = 10
CLASSYFIRE_MAX_POLLS = 40
PUBCHEM_FALLBACK = True
PUBCHEM_USE_COLB_NAME_FOR_CHEBI = True
_PUBCHEM_DELAY = 0.25
_CLASSYFIRE_LEVEL_ORDER = ["subclass", "class", "superclass", "kingdom"]
_SMART_CANDIDATE_LEVELS = ["direct_parent", "subclass"]
_EMPTY = {"", "nan", "NaN", "-"}

# Cache path for the current run, set by run(); the batch helpers persist progress.
_CACHE_PATH: Optional[str] = None


def _save(cache: dict) -> None:
    if _CACHE_PATH:
        save_cache(cache, _CACHE_PATH)


# ---------------------------------------------------------------------------
# Cache maintenance + connectivity
# ---------------------------------------------------------------------------
def purge_wildcard_cache_entries(cache: dict) -> int:
    """Drop classyfire2 misses whose OBO SMILES is a wildcard placeholder so
    they are re-routed correctly."""
    obo_smiles = chem_lookup.obo_smiles()
    if not obo_smiles:
        return 0
    purge = []
    for k, v in cache.items():
        if not k.startswith("classyfire2::") or v is not None:
            continue
        ck = k.replace("classyfire2::", "")
        smi = obo_smiles.get(ck, "") if ck.isdigit() else ""
        if smi and is_wildcard_smiles(smi):
            purge.append(k)
    for k in purge:
        del cache[k]
    return len(purge)


def check_classyfire_connectivity() -> bool:
    """True if the ClassyFire API is reachable (429/403/unknown -> attempt)."""
    url = "http://classyfire.wishartlab.com/entities/BSYNRYMUTXBXSQ-UHFFFAOYSA-N.json"
    try:
        r = requests.get(url, timeout=8, headers={"Accept": "application/json",
                                                  "User-Agent": "metabolomics-research/1.0"})
        if r.status_code in {200, 404}:
            return True
        if r.status_code == 429:
            time.sleep(60)
            return True
        return True
    except requests.exceptions.ConnectionError as e:
        if "61" in str(e) or "refused" in str(e).lower():
            return False
        return True
    except Exception:
        return True


# ---------------------------------------------------------------------------
# ClassyFire API
# ---------------------------------------------------------------------------
def _parse_cf_entity(data: dict) -> Optional[dict]:
    """Extract kingdom/superclass/class/subclass/direct_parent from an entity dict."""
    result = {}
    for level in ["kingdom", "superclass", "class", "subclass"]:
        node = data.get(level)
        result[level] = node.get("name") if isinstance(node, dict) else None
    dp_node = data.get("direct_parent")
    result["direct_parent"] = dp_node.get("name") if isinstance(dp_node, dict) else None
    return result if any(v for v in result.values()) else None


def _entity_lookup(inchikey: str) -> Optional[dict]:
    """GET /entities/{inchikey}.json - fast pre-computed lookup."""
    try:
        r = requests.get(_CF_ENTITY_URL.format(inchikey=inchikey), timeout=REQUEST_TIMEOUT,
                         headers={"Accept": "application/json",
                                  "User-Agent": "metabolomics-research/1.0"})
        if r.status_code == 200:
            return _parse_cf_entity(r.json())
    except requests.exceptions.RequestException:
        pass
    return None


def _submit_batch(batch: List[Tuple[str, str]]) -> Optional[int]:
    """POST a batch of (id, smiles) to the ClassyFire STRUCTURE endpoint."""
    def _fmt_id(cid):
        return f"CHEBI:{cid}" if cid.isdigit() else cid

    query_input = "\n".join(f"{_fmt_id(cid)}\t{smi}" for cid, smi in batch)
    payload = {"label": f"batch_{batch[0][0]}", "query_input": query_input,
               "query_type": "STRUCTURE"}
    for attempt in range(1 + MAX_RETRIES):
        try:
            r = requests.post(_CF_QUERY_URL, json=payload, timeout=REQUEST_TIMEOUT,
                             headers={"Content-Type": "application/json",
                                      "Accept": "application/json",
                                      "User-Agent": "metabolomics-research/1.0"})
            if r.status_code in {200, 201}:
                qid = r.json().get("id")
                return int(qid) if qid else None
            if r.status_code == 429:
                time.sleep(60 * (attempt + 1))
                continue
            return None
        except requests.exceptions.RequestException:
            if attempt < MAX_RETRIES:
                time.sleep(REQUEST_DELAY_SECONDS * 3)
            else:
                return None
    return None


def _poll_batch(qid: int) -> Optional[dict]:
    """Poll a query until done, fetch all pages, return {id -> classification}."""
    base_url = _CF_RESULT_URL.format(qid=qid)
    for _poll in range(1, CLASSYFIRE_MAX_POLLS + 1):
        time.sleep(CLASSYFIRE_POLL_INTERVAL)
        try:
            r = requests.get(f"{base_url}?page=1", timeout=REQUEST_TIMEOUT,
                             headers={"Accept": "application/json",
                                      "User-Agent": "metabolomics-research/1.0"})
            if r.status_code != 200:
                continue
            data = r.json()
            status = data.get("classification_status", "").lower().strip()
            n_pages = data.get("number_of_pages", 1)
            n_ready = len(data.get("entities", []))
            is_done = (status in {"done", "finished", "complete", "done - saved"}
                       or (n_ready > 0 and status not in
                           {"in_queue", "processing", "in progress", ""}))
            if is_done:
                results = {}

                def _collect(entities):
                    for entity in entities:
                        label = entity.get("identifier", "") or entity.get("label", "")
                        raw_id = label.replace("CHEBI:", "").strip()
                        parsed = _parse_cf_entity(entity)
                        if raw_id and parsed:
                            results[raw_id] = parsed

                _collect(data.get("entities", []))
                if n_pages > 1:
                    for pg in range(2, n_pages + 1):
                        try:
                            pr = requests.get(f"{base_url}?page={pg}", timeout=REQUEST_TIMEOUT,
                                             headers={"Accept": "application/json",
                                                      "User-Agent": "metabolomics-research/1.0"})
                            if pr.status_code == 200:
                                _collect(pr.json().get("entities", []))
                            time.sleep(0.5)
                        except requests.exceptions.RequestException:
                            pass
                return results
        except requests.exceptions.RequestException:
            pass
    return None


def _run_smiles_batch(items: List[Tuple[str, str]], cache: dict) -> None:
    """Submit (id, smiles) items in batches, writing results into the cache."""
    valid = [(cid, smi) for cid, smi in items if smi]
    if not valid:
        return
    for start in range(0, len(valid), CLASSYFIRE_BATCH_SIZE):
        batch = valid[start:start + CLASSYFIRE_BATCH_SIZE]
        if start > 0:
            time.sleep(15)
        qid = _submit_batch(batch)
        if qid is None:
            for cid, _ in batch:
                cache[f"classyfire2::{cid}"] = None
            _save(cache)
            continue
        results = _poll_batch(qid)
        if results is None:
            time.sleep(60)
            results = _poll_batch(qid)
        if results:
            for cid, _ in batch:
                cache[f"classyfire2::{cid}"] = results.get(cid)
        else:
            for cid, _ in batch:
                cache[f"classyfire2::{cid}"] = None
        _save(cache)


def _run_name_batch(items: List[Tuple[str, str]], cache: dict) -> None:
    """Submit (id, name) items to the ClassyFire IUPAC_NAME endpoint."""
    valid = [(ck, nm) for ck, nm in items if nm]
    if not valid:
        return
    for start in range(0, len(valid), CLASSYFIRE_BATCH_SIZE):
        batch = valid[start:start + CLASSYFIRE_BATCH_SIZE]
        if start > 0:
            time.sleep(15)
        query_input = "\n".join(f"{ck}\t{nm}" for ck, nm in batch)
        payload = {"label": f"name_batch_{start}", "query_input": query_input,
                   "query_type": "IUPAC_NAME"}
        qid = None
        for attempt in range(1 + MAX_RETRIES):
            try:
                r = requests.post(_CF_QUERY_URL, json=payload, timeout=REQUEST_TIMEOUT,
                                 headers={"Content-Type": "application/json",
                                          "Accept": "application/json",
                                          "User-Agent": "metabolomics-research/1.0"})
                if r.status_code in {200, 201}:
                    qid = r.json().get("id")
                    qid = int(qid) if qid else None
                    break
                if r.status_code == 429:
                    time.sleep(60 * (attempt + 1))
                    continue
                break
            except requests.exceptions.RequestException:
                if attempt < MAX_RETRIES:
                    time.sleep(REQUEST_DELAY_SECONDS * 3)
        if not qid:
            for ck, _ in batch:
                cache[f"classyfire2::{ck}"] = None
            _save(cache)
            continue
        results = _poll_batch(qid)
        if results is None:
            time.sleep(60)
            results = _poll_batch(qid)
        if results:
            for ck, nm in batch:
                cache[f"classyfire2::{ck}"] = (results.get(ck) or results.get(nm)
                                               or results.get(nm.lower()))
        else:
            for ck, _ in batch:
                cache[f"classyfire2::{ck}"] = None
        _save(cache)


# ---------------------------------------------------------------------------
# Structure-resolution + classification orchestrator
# ---------------------------------------------------------------------------
def fetch_classyfire(pairs: List[Tuple[str, str, str, str]], cache: dict,
                     col_b_type: str = "RefMet_name") -> dict:
    """Classify metabolites via ClassyFire. ``pairs`` items are
    (cache_key, lookup_key, metabolite_name, raw_col_b)."""
    load_obo(getattr(fetch_classyfire, "_obo_path", "chebi.obo"))
    purge_wildcard_cache_entries(cache)
    obo_smiles = chem_lookup.obo_smiles()
    obo_inchikeys = chem_lookup.obo_inchikeys()

    if not check_classyfire_connectivity():
        for ck, _, _, _ in pairs:
            if ck:
                cache[f"classyfire2::{ck}"] = None
        _save(cache)
        return cache

    truly_cached = {ck for ck, _, _, _ in pairs
                    if isinstance(cache.get(f"classyfire2::{ck}"), dict)}
    to_fetch = [(ck, lk, nm, rb) for ck, lk, nm, rb in pairs
                if ck and ck not in truly_cached]
    if not to_fetch:
        return cache

    def _get_smiles(ck: str, lk: str) -> str:
        smi = cache.get(f"refmet2_smi::{lk}") or ""
        if smi and not is_wildcard_smiles(smi):
            return smi
        if ck.isdigit():
            obo = obo_smiles.get(ck, "")
            if obo and not is_wildcard_smiles(obo):
                return obo
        chebi_from_refmet = cache.get(f"refmet2_chebi::{lk}") or ""
        if chebi_from_refmet and chebi_from_refmet.isdigit():
            obo = obo_smiles.get(chebi_from_refmet, "")
            if obo and not is_wildcard_smiles(obo):
                return obo
        if not ck.isdigit():
            chebi_from_obo = resolve_chebi_from_name(lk)
            if chebi_from_obo:
                obo = obo_smiles.get(chebi_from_obo, "")
                if obo and not is_wildcard_smiles(obo):
                    return obo
        return ""

    def _try_entity(inchikeys, labels):
        for ik, _lbl in zip(inchikeys, labels):
            if not ik:
                continue
            result = _entity_lookup(ik)
            if result:
                return result
            time.sleep(1.0)
        return None

    stage1_miss_with_smiles: List[Tuple[str, str]] = []
    stage1_miss_no_smiles: List[Tuple[str, str]] = []

    # Stage 1: InChIKey entity lookup
    for ck, lk, nm, rb in to_fetch:
        key = f"classyfire2::{ck}"
        ik_refmet = cache.get(f"refmet2_ik::{lk}") or ""
        ik_obo = obo_inchikeys.get(ck, "") if ck.isdigit() else ""
        ik_obo_via_name = ""
        if not ck.isdigit():
            chebi_from_obo = resolve_chebi_from_name(lk)
            if chebi_from_obo:
                ik_obo_via_name = obo_inchikeys.get(chebi_from_obo, "")

        result = _try_entity([ik_refmet, ik_obo, ik_obo_via_name],
                             ["RefMet", "OBO", "OBO-via-name"])
        if result:
            cache[key] = result
            _save(cache)
            continue

        smiles = _get_smiles(ck, lk)
        if smiles and not ck.isdigit():
            chebi_via_smiles = resolve_chebi_from_name(lk)
            if chebi_via_smiles:
                ik_via_smiles = obo_inchikeys.get(chebi_via_smiles, "")
                if ik_via_smiles and ik_via_smiles not in [ik_refmet, ik_obo, ik_obo_via_name]:
                    result2 = _entity_lookup(ik_via_smiles)
                    if result2:
                        cache[key] = result2
                        _save(cache)
                        time.sleep(1.0)
                        continue
                    time.sleep(1.0)

        if smiles:
            stage1_miss_with_smiles.append((ck, smiles))
        else:
            stage1_miss_no_smiles.append((ck, nm))
        time.sleep(1.0)

    # Stage 2: SMILES batch
    if stage1_miss_with_smiles:
        _run_smiles_batch(stage1_miss_with_smiles, cache)

    # Stage 3: IUPAC-name batch
    if stage1_miss_no_smiles:
        if stage1_miss_with_smiles:
            time.sleep(30)
        _run_name_batch(stage1_miss_no_smiles, cache)

    # Stage 4: PubChem fallback
    def _needs_pubchem(ck: str) -> bool:
        if cache.get(f"classyfire2::{ck}") is not None:
            return False
        if f"pubchem_ik::{ck}" not in cache:
            return True
        if (col_b_type == "ChEBI_ID" and ck.isdigit() and PUBCHEM_USE_COLB_NAME_FOR_CHEBI
                and f"pubchem_name_ik::{ck}" not in cache
                and cache.get(f"pubchem_ik::{ck}") is None):
            return True
        return False

    still_none = [(ck, lk, nm, rb) for ck, lk, nm, rb in to_fetch if _needs_pubchem(ck)]
    if still_none and PUBCHEM_FALLBACK:
        smiles_for_batch: List[Tuple[str, str]] = []
        for ck, lk, nm, rb in still_none:
            primary_done = f"pubchem_ik::{ck}" in cache
            if primary_done:
                search_terms = [(nm, "name")] if nm else []
            else:
                search_terms = pubchem_search_terms(ck, lk, nm, col_b_type,
                                                    PUBCHEM_USE_COLB_NAME_FOR_CHEBI)
            if not search_terms:
                continue

            pc = {"cid": "", "inchikey": "", "smiles": ""}
            used_is_name_fallback = False
            for term, ttype in search_terms:
                pc = pubchem_fetch(term, ttype)
                time.sleep(_PUBCHEM_DELAY)
                if pc["cid"]:
                    used_is_name_fallback = (ttype == "name" and term == nm
                                             and col_b_type == "ChEBI_ID")
                    break

            if not pc["cid"]:
                if primary_done:
                    cache[f"pubchem_name_ik::{ck}"] = None
                else:
                    cache[f"pubchem_ik::{ck}"] = None
                    cache[f"pubchem_smi::{ck}"] = None
                continue

            ik, smi = pc["inchikey"], pc["smiles"]
            if used_is_name_fallback:
                cache[f"pubchem_name_ik::{ck}"] = ik or None
                cache[f"pubchem_name_smi::{ck}"] = smi or None
            else:
                cache[f"pubchem_ik::{ck}"] = ik or None
                cache[f"pubchem_smi::{ck}"] = smi or None

            if ik:
                result = _entity_lookup(ik)
                time.sleep(1.0)
                if result:
                    cache[f"classyfire2::{ck}"] = result
                    _save(cache)
                    continue
            if smi and not is_wildcard_smiles(smi):
                smiles_for_batch.append((ck, smi))

        if smiles_for_batch:
            time.sleep(15)
            _run_smiles_batch(smiles_for_batch, cache)
        _save(cache)

    return cache


def resolve_classyfire(entry: Optional[dict], level: str) -> str:
    """Return the requested ClassyFire level from a result dict."""
    if not entry:
        return UNCLASSIFIED

    def _ok(v):
        return bool(v) and str(v).strip() not in {"", "None", "none", "null"}

    if level == "deepest":
        for lvl in _CLASSYFIRE_LEVEL_ORDER:
            val = entry.get(lvl)
            if _ok(val):
                return str(val).strip()
        return UNCLASSIFIED
    val = entry.get(level)
    return str(val).strip() if _ok(val) else UNCLASSIFIED


# ---------------------------------------------------------------------------
# Smart level selection
# ---------------------------------------------------------------------------
def backfill_direct_parent(cache: dict) -> dict:
    """Re-hit the entity endpoint to add direct_parent to older cache entries."""
    needs = [k for k, v in cache.items()
             if k.startswith("classyfire2::") and isinstance(v, dict) and "direct_parent" not in v]
    if not needs:
        return cache
    obo_inchikeys = chem_lookup.obo_inchikeys()

    def _best_ik(ck: str) -> str:
        for prefix in (f"refmet2_ik::{ck}", f"refmet2_ik::CHEBI:{ck}"):
            ik = cache.get(prefix)
            if ik:
                return ik
        ik = cache.get(f"pubchem_ik::{ck}")
        if ik:
            return ik
        if ck.isdigit():
            ik = obo_inchikeys.get(ck, "")
            if ik:
                return ik
        return ""

    for cache_key in needs:
        ck = cache_key.replace("classyfire2::", "")
        ik = _best_ik(ck)
        if not ik:
            cache[cache_key]["direct_parent"] = None
            continue
        result = _entity_lookup(ik)
        time.sleep(1.0)
        cache[cache_key]["direct_parent"] = result.get("direct_parent") if result else None
    _save(cache)
    return cache


def select_smart_level(cache: dict, pairs_per_dataset: List[List[Tuple]]) -> str:
    """Pick direct_parent vs subclass across datasets: direct_parent wins when it
    keeps coverage and yields more distinct classes."""
    stats = {}
    for level in _SMART_CANDIDATE_LEVELS:
        coverage = 0
        classes = set()
        for pairs in pairs_per_dataset:
            for ck, lk, nm, rb in pairs:
                label = resolve_classyfire(cache.get(f"classyfire2::{ck}"), level)
                if label != UNCLASSIFIED:
                    coverage += 1
                    classes.add(label)
        stats[level] = {"coverage": coverage, "unique_classes": len(classes)}
    dp, sb = stats["direct_parent"], stats["subclass"]
    if dp["coverage"] >= sb["coverage"] and dp["unique_classes"] > sb["unique_classes"]:
        return "direct_parent"
    return "subclass"


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def _input_kind(ds: Dataset) -> str:
    if ds.refmet_name and any(str(v).strip() for v in ds.refmet_name.values()):
        return "refmet"
    if ds.chebi_id and any(str(v).strip() for v in ds.chebi_id.values()):
        return "chebi"
    return "name"


def _raw_value(ds: Dataset, kind: str, metabolite: str) -> str:
    if kind == "refmet":
        return str(ds.refmet_name.get(metabolite, "")).strip()
    if kind == "chebi":
        return str(ds.chebi_id.get(metabolite, "")).strip()
    return str(metabolite).strip()


def _pairs(ds: Dataset, kind: str, col_b_type: str) -> List[Tuple[str, str, str, str]]:
    seen, pairs = set(), []
    for m in ds.metabolites:
        raw = _raw_value(ds, kind, m)
        if not raw or raw in _EMPTY:
            continue
        cache_key = raw
        lk = f"CHEBI:{raw}" if col_b_type == "ChEBI_ID" else raw
        if cache_key not in seen:
            seen.add(cache_key)
            pairs.append((cache_key, lk, m, raw))
    return pairs


def run(datasets: Dict[str, Dataset], config) -> Dict[str, Dataset]:
    """Assign ClassyFire classes to every dataset (shared cache + smart level)."""
    global _CACHE_PATH
    cache_path = Path(config.cache_dir) / "classification_cache.json"
    _CACHE_PATH = str(cache_path)
    # Use the one shared OBO resolver so ClassyFire reads the same file as the
    # ChEBI DAG and ChemEquivMapper (honours config.obo_path, else cache_dir).
    from ..chem_lookup import resolve_obo_path
    fetch_classyfire._obo_path = resolve_obo_path(config)
    cache = load_cache(cache_path)

    configured = config.classyfire_class_level
    working = configured if configured != "smart" else "subclass"

    kinds, pairs_all, colb = {}, {}, {}
    for name, ds in datasets.items():
        kind = _input_kind(ds)
        col_b_type = "ChEBI_ID" if kind == "chebi" else "RefMet_name"
        kinds[name], colb[name] = kind, col_b_type
        keys = list(dict.fromkeys(
            (f"CHEBI:{_raw_value(ds, kind, m)}" if kind == "chebi" else _raw_value(ds, kind, m))
            for m in ds.metabolites if _raw_value(ds, kind, m) and _raw_value(ds, kind, m) not in _EMPTY))
        cache = fetch_refmet(keys, cache)
        pairs = _pairs(ds, kind, col_b_type)
        pairs_all[name] = pairs
        cache = fetch_classyfire(pairs, cache, col_b_type)

    if configured == "smart":
        cache = backfill_direct_parent(cache)
        effective = select_smart_level(cache, list(pairs_all.values()))
    else:
        effective = configured

    out = {}
    for name, ds in datasets.items():
        kind, col_b_type = kinds[name], colb[name]
        ds.chemical_class = {}
        for m in ds.metabolites:
            raw = _raw_value(ds, kind, m)
            if not raw or raw in _EMPTY:
                ds.chemical_class[m] = UNCLASSIFIED
                continue
            ds.chemical_class[m] = resolve_classyfire(cache.get(f"classyfire2::{raw}"), effective)
        out[name] = ds

    save_cache(cache, cache_path)
    return out
