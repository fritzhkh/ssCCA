"""
Shared helpers for the class-assignment engines: the on-disk response cache, the
ChEBI OBO structure index (SMILES / InChIKey / name -> ChEBI), and the PubChem
fallback. RefMet uses only the cache; the ClassyFire and ChEBI DAG engines use
the OBO index; ClassyFire also uses the PubChem fallback.
"""
from __future__ import annotations

import json
import logging
import re
import warnings
from pathlib import Path
from typing import Dict, List, Tuple

import requests

log = logging.getLogger(__name__)

UNCLASSIFIED = "Unclassified"
METADATA_MARK = "-"

CHEBI_OBO_URL = "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi.obo"
_PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"

# OBO indices, populated once by load_obo()
_obo_smiles: Dict[str, str] = {}
_obo_inchikeys: Dict[str, str] = {}
_obo_name_to_chebi: Dict[str, str] = {}
_obo_loaded = False


# ---------------------------------------------------------------------------
# Response cache
# ---------------------------------------------------------------------------
def load_cache(path) -> dict:
    p = Path(path)
    if p.exists():
        with open(p, "r", encoding="utf-8") as fh:
            return json.load(fh)
    return {}


def save_cache(cache: dict, path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(cache, fh, indent=2, ensure_ascii=False)


# ---------------------------------------------------------------------------
# ChEBI OBO location + download (single source of truth for every stage)
# ---------------------------------------------------------------------------
# Fallback download mirrors, tried in order.
CHEBI_OBO_URLS = (
    CHEBI_OBO_URL,
    "https://github.com/ebi-chebi/ChEBI/raw/master/chebi.obo",
)


def resolve_obo_path(config) -> str:
    """The single place that decides where the ChEBI OBO lives.

    Order: an explicit ``config.obo_path`` if set; otherwise a visible
    ``chebi.obo`` in the current working directory (deliberately not hidden
    inside cache_dir, so the large file is easy to find and reuse). Every stage
    that needs the OBO (ChEBI DAG, ClassyFire, ChemEquivMapper) calls this, so
    they always agree on one file.
    """
    explicit = getattr(config, "obo_path", None)
    if explicit:
        return str(Path(explicit))
    return str(Path("chebi.obo"))


def download_obo(path: str, *, log_fn=None) -> bool:
    """Download chebi.obo to ``path`` if not already present (non-interactive).

    Tries each mirror in ``CHEBI_OBO_URLS``. Returns True if the file ends up on
    disk. ``log_fn(msg, level)`` is an optional stage logger; falls back to this
    module's logger.
    """
    def _say(msg, level="INFO"):
        if log_fn is not None:
            log_fn(msg, level)
        else:
            getattr(log, {"OK": "info", "ERR": "error",
                          "WARN": "warning"}.get(level, "info"))(msg)

    if Path(path).exists():
        _say(f"ChEBI OBO found at {path} - skipping download.")
        return True
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    import urllib.request
    for url in CHEBI_OBO_URLS:
        try:
            _say(f"Downloading ChEBI OBO from {url} (this can take several minutes, ~400 MB) ...")
            urllib.request.urlretrieve(url, path)
            _say(f"Download complete -> {path}", "OK")
            return True
        except Exception as e:
            _say(f"Download failed from {url}: {e}", "WARN")
    _say("Could not download chebi.obo. Download it manually from "
         "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/ and set obo_path to "
         f"its location (or place it at {path}).", "ERR")
    return Path(path).exists()


def ensure_obo(config, *, log_fn=None) -> str:
    """Resolve the OBO path from config and download it there if missing.

    Returns the path. This is the one call every stage uses to get a ready OBO.
    """
    path = resolve_obo_path(config)
    download_obo(path, log_fn=log_fn)
    return path


def load_obo(obo_path: str) -> None:
    """Parse chebi.obo into SMILES / InChIKey / name+synonym -> ChEBI indices.

    Synonyms are indexed too, which lets shorthand lipid names (e.g. 'TG 42:0')
    resolve to a ChEBI ID. Loads once per process.
    """
    global _obo_loaded
    if _obo_loaded:
        return
    _obo_loaded = True

    if not obo_path or not Path(obo_path).exists():
        if not download_obo(obo_path):
            log.warning("ChEBI OBO unavailable - structure fallbacks disabled.")
            return
    try:
        import pronto
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ont = pronto.Ontology(obo_path, import_depth=0, encoding="utf-8")

        for term in ont.terms():
            raw_id = term.id.replace("CHEBI:", "").strip()

            for ann in term.annotations:
                prop = str(ann.property).lower()
                val = ann.literal.strip() if ann.literal else ""
                if not val:
                    continue
                if "smiles_string" in prop or prop.endswith("smiles"):
                    if raw_id not in _obo_smiles:
                        _obo_smiles[raw_id] = val
                elif ("inchi_key_string" in prop or prop.endswith("inchikey")
                      or prop.endswith("inchi_key")):
                    if raw_id not in _obo_inchikeys:
                        _obo_inchikeys[raw_id] = val

            if term.name:
                key = term.name.strip().lower()
                if key and key not in _obo_name_to_chebi:
                    _obo_name_to_chebi[key] = raw_id

            for syn in term.synonyms:
                try:
                    syn_text = (syn.description or "").strip()
                except AttributeError:
                    syn_text = ""
                if not syn_text:
                    continue
                key = syn_text.lower()
                if key not in _obo_name_to_chebi:
                    _obo_name_to_chebi[key] = raw_id
        log.info("ChEBI OBO: %d SMILES, %d InChIKeys, %d names+synonyms.",
                 len(_obo_smiles), len(_obo_inchikeys), len(_obo_name_to_chebi))
    except ImportError:
        log.warning("pronto not installed (pip install pronto) - structure fallbacks disabled.")
    except Exception as e:
        log.warning("ChEBI OBO parse error: %s - structure fallbacks disabled.", e)


def obo_smiles() -> Dict[str, str]:
    return _obo_smiles


def obo_inchikeys() -> Dict[str, str]:
    return _obo_inchikeys


def resolve_chebi_from_name(name: str) -> str:
    """Resolve a metabolite name to a bare ChEBI integer via the OBO name/synonym
    index, trying whitespace and space<->parenthesis variants. '' if not found."""
    if not name or not _obo_name_to_chebi:
        return ""

    def _try(k):
        return _obo_name_to_chebi.get(k.lower(), "")

    base = name.strip()
    chebi = _try(base)
    if chebi:
        return chebi

    base2 = " ".join(base.split())
    if base2 != base:
        chebi = _try(base2)
        if chebi:
            return chebi
    base = base2

    paren = re.sub(r'^([A-Za-z0-9;:/]+) +(.+)$', r'\1(\2)', base)
    if paren != base:
        chebi = _try(paren)
        if chebi:
            return chebi

    space = re.sub(r'^([A-Za-z0-9;:/]+)\((.+)\)$', r'\1 \2', base)
    if space != base:
        chebi = _try(space)
        if chebi:
            return chebi
    return ""


def is_wildcard_smiles(smiles: str) -> bool:
    """True if a SMILES contains R-group wildcards (generic class structures);
    these make ClassyFire return no result, so they are filtered before batching."""
    if not smiles:
        return False
    if re.search(r"\[\d*\*\]", smiles):
        return True
    if re.search(r"(?:^|[\-=#\.(/\\])\*", smiles):
        return True
    return False


# ---------------------------------------------------------------------------
# PubChem fallback
# ---------------------------------------------------------------------------
def pubchem_fetch(search_term: str, search_type: str = "name") -> dict:
    """Query PubChem for structure identifiers. search_type: 'name' or
    'xref/RegistryID'. Returns {cid, inchikey, smiles} (values may be '')."""
    try:
        encoded = requests.utils.quote(search_term, safe="")
        url = (f"{_PUBCHEM_URL}/{search_type}/{encoded}"
               f"/property/IsomericSMILES,InChIKey/JSON")
        r = requests.get(url, timeout=20, headers={"User-Agent": "metabolomics-research/1.0"})
        if r.status_code == 200:
            props = r.json()["PropertyTable"]["Properties"][0]
            return {"cid": str(props.get("CID", "")),
                    "inchikey": props.get("InChIKey", ""),
                    "smiles": props.get("IsomericSMILES", "")}
    except Exception:
        pass
    return {"cid": "", "inchikey": "", "smiles": ""}


def pubchem_search_terms(ck: str, lk: str, nm: str, col_b_type: str,
                         use_colb_name_for_chebi: bool = True) -> List[Tuple[str, str]]:
    """Ordered (search_term, search_type) pairs for the PubChem fallback."""
    if col_b_type == "ChEBI_ID":
        if ck.isdigit():
            terms = [(f"CHEBI:{ck}", "xref/RegistryID")]
            if use_colb_name_for_chebi and nm:
                terms.append((nm, "name"))
            return terms
        return [(nm, "name")] if nm else []
    return [(lk, "name")]
