"""
Stage 2 (RefMet) - chemical class assignment
============================================
Assigns a RefMet chemical class to each metabolite via one batch POST to
Metabolomics Workbench, then picks the requested class level.

The lookup key is the RefMet name when present, a "CHEBI:<id>" string when the
input carries ChEBI IDs, or the metabolite name otherwise. Results are cached on
disk so re-runs do not re-query the API.

Reads : a dataset's metabolite names (and RefMet names / ChEBI IDs when present).
Writes: the chemical class for each metabolite.

See README.md for the fixed settings.
"""
from __future__ import annotations

import logging
import time
from io import StringIO
from pathlib import Path
from typing import Dict, List

import pandas as pd
import requests

from ..chem_lookup import UNCLASSIFIED, load_cache, save_cache
from ..dataflow import Dataset

log = logging.getLogger(__name__)

# Fixed settings (see README.md)
_REFMET_POST_URL = "https://www.metabolomicsworkbench.org/databases/refmet/name_to_refmet_new_minIDS.php"
REFMET_CHUNK_SIZE = 500
MAX_RETRIES = 2
REQUEST_DELAY_SECONDS = 0.3
_EMPTY = {"", "nan", "NaN", "-"}


# ---------------------------------------------------------------------------
# Metabolomics Workbench batch POST
# ---------------------------------------------------------------------------
def _refmet_post_chunk(keys: List[str]) -> List[dict]:
    """POST one chunk of lookup keys; return the response rows as dicts."""
    payload = {"metabolite_name": "\n".join(keys)}
    for attempt in range(1 + MAX_RETRIES):
        try:
            r = requests.post(_REFMET_POST_URL, data=payload, timeout=60,
                              headers={"User-Agent": "metabolomics-research/1.0"})
            if r.status_code == 200:
                text = r.text.strip()
                if not text:
                    return []
                return pd.read_csv(StringIO(text), sep="\t", dtype=str).to_dict("records")
            if r.status_code in {500, 502, 503, 504} and attempt < MAX_RETRIES:
                time.sleep(REQUEST_DELAY_SECONDS * 3)
            else:
                return []
        except requests.exceptions.RequestException:
            if attempt < MAX_RETRIES:
                time.sleep(REQUEST_DELAY_SECONDS * 3)
            else:
                return []
    return []


def _parse_refmet_row(row: dict) -> dict:
    """Extract the class fields and structure identifiers from one response row."""
    def _get(*keys):
        for k in keys:
            v = row.get(k, "")
            if v and str(v).strip().lower() not in ("nan", "", "none", "-"):
                return str(v).strip()
        return None
    chebi_raw = _get("ChEBI_ID", "chebi_id", "CHEBI_ID") or ""
    chebi_bare = chebi_raw.replace("CHEBI:", "").strip() if chebi_raw else None
    return {
        "super_class": _get("Super class", "super_class", "SuperClass"),
        "main_class":  _get("Main class",  "main_class",  "MainClass"),
        "sub_class":   _get("Sub class",   "sub_class",   "SubClass"),
        "inchi_key":   _get("InChIKey",    "inchi_key",   "InChI_Key", "INCHI_KEY"),
        "pubchem_cid": _get("PubChem CID", "pubchem_cid", "PubChem"),
        "chebi_id":    chebi_bare,
        "smiles":      _get("SMILES",      "smiles",      "Smiles"),
    }


def _find_input_col(row: dict):
    for k in row:
        if k.lower().replace(" ", "_") in ("input_name", "inputname"):
            return k
    return None


def fetch_refmet(keys: List[str], cache: dict) -> dict:
    """Fetch RefMet classifications for every lookup key, storing them in the
    cache under 'refmet2::<key>' (None marks a miss)."""
    to_fetch = [k for k in keys if f"refmet2::{k}" not in cache]
    if not to_fetch:
        return cache

    all_rows: List[dict] = []
    for i in range(0, len(to_fetch), REFMET_CHUNK_SIZE):
        all_rows.extend(_refmet_post_chunk(to_fetch[i:i + REFMET_CHUNK_SIZE]))

    input_col = _find_input_col(all_rows[0]) if all_rows else None
    if not input_col and all_rows:
        input_col = list(all_rows[0].keys())[0]

    result_map: Dict[str, dict] = {k: None for k in to_fetch}
    for row in all_rows:
        input_key = str(row.get(input_col, "")).strip() if input_col else ""
        if input_key in result_map:
            parsed = _parse_refmet_row(row)
            if any(parsed.get(k) for k in ("super_class", "main_class", "sub_class")):
                result_map[input_key] = parsed

    for key, result in result_map.items():
        cache[f"refmet2::{key}"] = result
        cache[f"refmet2_ik::{key}"] = result.get("inchi_key") if result else None
        cache[f"refmet2_chebi::{key}"] = result.get("chebi_id") if result else None
        cache[f"refmet2_smi::{key}"] = result.get("smiles") if result else None

    hits = sum(1 for v in result_map.values() if v)
    log.info("RefMet: %d/%d keys classified.", hits, len(to_fetch))
    return cache


def resolve_refmet(entry, level: str) -> str:
    """Return the requested class level from a RefMet cache entry."""
    if not entry:
        return UNCLASSIFIED
    val = entry.get(level)
    ok = bool(val) and str(val).strip().lower() not in ("none", "", "nan")
    return str(val).strip() if ok else UNCLASSIFIED


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def _input_kind(ds: Dataset) -> str:
    if ds.refmet_name and any(str(v).strip() for v in ds.refmet_name.values()):
        return "refmet"
    if ds.chebi_id and any(str(v).strip() for v in ds.chebi_id.values()):
        return "chebi"
    return "name"


def _lookup_key(ds: Dataset, kind: str, metabolite: str) -> str:
    if kind == "refmet":
        raw = str(ds.refmet_name.get(metabolite, "")).strip()
    elif kind == "chebi":
        raw = str(ds.chebi_id.get(metabolite, "")).strip()
    else:
        raw = str(metabolite).strip()
    if not raw or raw in _EMPTY:
        return ""
    return f"CHEBI:{raw}" if kind == "chebi" else raw


def assign(ds: Dataset, config, cache: dict) -> tuple:
    """Fill ``ds.chemical_class`` from RefMet; return (ds, cache)."""
    level = config.refmet_class_level
    kind = _input_kind(ds)

    keys, seen = [], set()
    for m in ds.metabolites:
        lk = _lookup_key(ds, kind, m)
        if lk and lk not in seen:
            seen.add(lk)
            keys.append(lk)

    cache = fetch_refmet(keys, cache)

    ds.chemical_class = {}
    for m in ds.metabolites:
        lk = _lookup_key(ds, kind, m)
        ds.chemical_class[m] = resolve_refmet(cache.get(f"refmet2::{lk}"), level) if lk else UNCLASSIFIED
    return ds, cache


def run(datasets: Dict[str, Dataset], config) -> Dict[str, Dataset]:
    """Assign RefMet classes to every dataset."""
    cache_path = Path(config.cache_dir) / "classification_cache.json"
    cache = load_cache(cache_path)
    out = {}
    for name, ds in datasets.items():
        out[name], cache = assign(ds, config, cache)
    save_cache(cache, cache_path)
    return out
