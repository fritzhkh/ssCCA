# Stage 1: ChEBI ID annotation

Assigns a ChEBI ID to each metabolite from its name, running the ChemEquivMapper
pipeline. `chebi_max_step` (2–5) sets how far the cascade runs.

Reads the metabolite names, and the RefMet names when present (used as the
lookup key). Produces one ChEBI ID per metabolite.

## How it works

The ChemEquivMapper cascade runs Step 1 through `chebi_max_step`, each step
adding candidate ChEBI IDs:

1. **Step 1 - RefMet standardisation** (`Step1RefMet`) - standardises each name
   against RefMet via the Metabolomics Workbench API.
2. **Step 2 - ChEBI name lookup** (`Step2ChebiLookup`) - exact/fuzzy name and
   synonym lookup in the ChEBI ontology → `CHEBI_ID_Step2`.
3. **Step 3 - RO equivalence** (`Step3RO`) - RO-based ChEBI equivalence with
   KEGG/Reactome enrichment → `CHEBI_ID_Step3`.
4. **Step 4 - is_a specialisation** (`Step4IsASpecialization`) - expands to more
   specific children → `CHEBI_ID_Step4`.
5. **Step 5 - is_a generalisation** (`Step5IsAGeneralisation`) - a rescue for
   rows still unmapped after Step 4, using the closest mapped ancestor.

The final ID for a metabolite is the deepest populated step (Step 4 → Step 3 →
Step 2); if Steps 2–4 produced nothing, the Step 5 generalisation is used as a
last resort. The pooled candidates are then resolved to one canonical ID
(exact primary-name match, then exact synonym, then lowest numeric ID).

`chebi_max_step = 2` runs steps 1–2 only (fast, no Reactome/KEGG, most specific
direct IDs); `chebi_max_step = 5` (default) additionally rescues unmapped
metabolites via their nearest ancestor, raising coverage at some cost to
specificity. Steps 3–5 need the Reactome and KEGG resources.

## Config

- `chebi_max_step` - how far the cascade runs, `2`–`5` (default `5`).
- `chemequiv_src_path` - path to `ChemEquivMapper/src` if the package is not
  pip-installed. Default: use the installed package.
- `chemequiv_repo_root` - working directory the bundled resources resolve
  against.

## Fixed settings (edit `stage1_annotate.py` to change)

- `CHEBI_SOURCE` = `"bundled"` - ChEBI resource: `bundled`, `local`, or
  `download`.
- `REACTOME_SOURCE` = `"download"`, `KEGG_SOURCE` = `"bundled"` - the KEGG/
  Reactome resources used by steps 3–5.
- `SPECIES` = `"Homo sapiens"` - species for the KEGG/Reactome resources; change
  this for non-human data.
- `_REFMET_COLS` = `("RefMet_name", "refmet_name")` - headers accepted as the
  RefMet lookup key.
- `_CHEBI_STEP_COLUMNS` / `_CHEBI_RESCUE_COLUMN` - the step columns and the
  Step 5 rescue column that define the deepest-populated preference order.
- Candidate ranking in `_best_chebi` - exact primary-name match, then exact
  synonym, then lowest numeric ChEBI ID; keeps the chosen ID stable as the
  ontology snapshot changes.

Requires `pip install git+https://github.com/tiganouri/ChemEquivMapper`.

## Reference

Tiganouri, A. (no date) *ChemEquivMapper* [software]. Available at:
https://github.com/tiganouri/ChemEquivMapper (Accessed: 2025).
