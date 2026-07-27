# Stage 2 (ClassyFire): chemical class assignment

Assigns a ClassyFire class to each metabolite by resolving it to a structure and
querying the ClassyFire API. Resolution tries, in order: a pre-computed InChIKey
entity lookup, a SMILES batch, an IUPAC-name batch, then a PubChem fallback that
supplies an InChIKey or SMILES. Results are cached on disk so re-runs do not
re-query the APIs.

Reads metabolite names (and RefMet names / ChEBI IDs when present). Produces the
chemical class for each metabolite.

## How it works

Each metabolite is classified through a chain, first success winning:

1. **Structure resolution** - the best InChIKey / SMILES is gathered from the
   RefMet response (reused from the RefMet cache), from the ChEBI OBO when the
   ID is known, or by resolving the name → ChEBI → OBO. R-group (wildcard)
   SMILES are discarded because ClassyFire cannot classify them.
2. **Stage 1 - entity endpoint** - every available InChIKey is tried against the
   ClassyFire entity endpoint, a fast pre-computed lookup.
3. **Stage 2 - SMILES batch** - metabolites still unclassified but with a valid
   SMILES are submitted to the ClassyFire structure endpoint in batches, then
   polled until the query completes and all result pages are collected.
4. **Stage 3 - IUPAC-name batch** - metabolites with neither an InChIKey nor a
   SMILES are submitted by name.
5. **Stage 4 - PubChem fallback** - anything still unclassified is looked up in
   PubChem (by name, or by ChEBI cross-reference) to obtain an InChIKey/SMILES,
   which is then retried against the entity endpoint and SMILES batch.
6. **Level resolution** - the requested level is read from the result;
   `deepest` walks subclass → class → superclass → kingdom.
7. **Smart level** - `backfill_direct_parent` fills the `direct_parent` field on
   older cache entries via the entity endpoint, then the datasets are scored at
   both `direct_parent` and `subclass`; `direct_parent` is chosen only if it
   preserves coverage and yields more distinct classes, otherwise `subclass`.

All API responses are cached, so a re-run only queries what is new.

## Config

- `classyfire_class_level` - `kingdom`, `superclass`, `class`, `subclass`,
  `deepest`, or `smart`. `smart` compares direct-parent against subclass across
  the datasets and keeps whichever preserves coverage while adding distinct
  classes.

## Fixed settings (edit `stage2_classyfire.py` to change)

- `_CF_QUERY_URL`, `_CF_ENTITY_URL`, `_CF_RESULT_URL` - the ClassyFire submit,
  entity-lookup, and result endpoints.
- `REQUEST_TIMEOUT` = `30` - per-request HTTP timeout in seconds.
- `MAX_RETRIES` = `2` - retry attempts on a failed submission.
- `REQUEST_DELAY_SECONDS` = `0.3` - base pause for back-off between retries.
- `CLASSYFIRE_BATCH_SIZE` = `25` - structures or names submitted per batch.
- `CLASSYFIRE_POLL_INTERVAL` = `10` - seconds waited between result polls.
- `CLASSYFIRE_MAX_POLLS` = `40` - maximum polls before a batch is abandoned.
- `PUBCHEM_FALLBACK` = `True` - whether to use PubChem as a last-resort structure
  source.
- `PUBCHEM_USE_COLB_NAME_FOR_CHEBI` = `True` - for ChEBI-ID input, also try the
  metabolite name in PubChem when the ChEBI cross-reference misses.
- `_PUBCHEM_DELAY` = `0.25` - pause between PubChem requests (its rate limit).
- `_CLASSYFIRE_LEVEL_ORDER` = `["subclass", "class", "superclass", "kingdom"]` -
  the order searched when the level is `deepest`.
- `_SMART_CANDIDATE_LEVELS` = `["direct_parent", "subclass"]` - the two levels
  `smart` compares.
- R-group (wildcard) SMILES are skipped - ClassyFire cannot classify them.
- The ChEBI OBO download URL and PubChem base URL live in `chem_lookup.py`
  (`CHEBI_OBO_URL`, `_PUBCHEM_URL`).

Needs internet on the first run (ClassyFire, PubChem, and the ChEBI OBO
download); everything is cached in `cache_dir` afterwards.
