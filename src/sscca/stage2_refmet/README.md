# Stage 2 (RefMet): chemical class assignment

Assigns a RefMet class to each metabolite via one batch POST to Metabolomics
Workbench, then picks the requested level. Metabolites are looked up by RefMet
name, by `CHEBI:<id>` when the input carries ChEBI IDs, or by metabolite name.
Responses are cached on disk so re-runs do not re-query the API.

Reads metabolite names (and RefMet names / ChEBI IDs when present). Produces the
chemical class for each metabolite.

## How it works

1. **Lookup key** - one key is built per metabolite: the RefMet name if the input
   carries one, `CHEBI:<id>` if it carries ChEBI IDs, otherwise the metabolite
   name. Duplicate keys are queried once.
2. **Batch query** - the unique keys are POSTed to Metabolomics Workbench in
   chunks of `REFMET_CHUNK_SIZE`, with retries on transient errors.
3. **Parse** - each response row yields the super / main / sub class plus the
   structure identifiers (InChIKey, ChEBI ID, SMILES). A row counts only if it
   carries at least one class field.
4. **Cache** - results are stored under `refmet2::<key>`; the structure
   identifiers are cached alongside (`refmet2_ik::`, `refmet2_chebi::`,
   `refmet2_smi::`) so the ClassyFire engine can reuse them.
5. **Resolve** - each metabolite takes the requested class level from its cache
   entry; a miss or an empty level becomes `Unclassified`.

## Config

- `refmet_class_level` - `super_class`, `main_class`, or `sub_class`.

## Fixed settings (edit `stage2_refmet.py` to change)

- `_REFMET_POST_URL` - the Metabolomics Workbench endpoint that is queried.
- `REFMET_CHUNK_SIZE` = `500` - lookup keys sent per POST request.
- `MAX_RETRIES` = `2` - retry attempts when the server returns a transient
  (5xx) status.
- `REQUEST_DELAY_SECONDS` = `0.3` - base pause used for back-off between retries.

Needs internet on the first run; results are cached in `cache_dir` afterwards.
