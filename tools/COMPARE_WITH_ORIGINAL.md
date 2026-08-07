# Comparing the package DAG against your original script

This is how to check that the packaged ChEBI DAG produces the same per-metabolite
assignments as your original standalone script. I cannot verify this for you (the
package no longer bundles your original), so this gives you the artifact to diff.

## 1. Export the package's assignments

From the repository root, with `chebi.obo` present in `examples/ibd/`:

```bash
python tools/export_dag_assignments.py --obo examples/ibd/chebi.obo
```

This runs Stage 2 (ChEBI DAG) in **true multi-dataset dynamic mode** on all three
IBD datasets and writes, into `examples/ibd/dag_assignments/`:

```
ST000923.csv   ST001000.csv   MTBLS8713.csv
```

each with columns: `Metabolite_name, ChEBI_ID, Assigned_Chemical_Class,
Assigned_Depth`.

By default it uses the pre-annotated `*_ChEBI.csv` inputs (ChEBI IDs already
present, so Stage 1 is skipped). To instead resolve names via ChemEquivMapper
(Stage 1), add `--from-names`.

## 2. Get the same columns from your original script

Run your original standalone DAG on the same inputs and save its per-metabolite
result with the same two key columns, e.g. `ST000923_orig.csv` with at least
`Metabolite_name` and its assigned class (and depth, if it records one).

## 3. Diff them

```python
import pandas as pd

pkg  = pd.read_csv("examples/ibd/dag_assignments/ST000923.csv")
orig = pd.read_csv("ST000923_orig.csv")

m = pkg.merge(orig, on="Metabolite_name", suffixes=("_pkg", "_orig"))
class_diff = m[m["Assigned_Chemical_Class_pkg"] != m["Assigned_Chemical_Class_orig"]]
print(f"{len(class_diff)} / {len(m)} metabolites differ on assigned class")
print(class_diff[["Metabolite_name",
                  "Assigned_Chemical_Class_pkg",
                  "Assigned_Chemical_Class_orig"]].head(30))
```

## Things that legitimately cause differences (not bugs)

- **Single vs multi-dataset mode.** With one dataset the pipeline switches to
  integer (class-grouping) mode by design; with several it uses dynamic mode.
  Compare like with like: run your original in the same mode.
- **ChEBI OBO version.** Different OBO snapshots give different IDs, names, and
  depths. Use the same OBO file on both sides.
- **ChEBI IDs from names.** If your original resolved names differently (a
  different ChemEquivMapper version or settings), the IDs feeding the DAG differ,
  so the classes will too. Feed both sides the same ChEBI IDs (use
  `*_ChEBI.csv`, i.e. the default here) to isolate the DAG logic itself.

If, on identical inputs, identical OBO, and the same mode, the assigned classes
still differ, that is a real discrepancy in the packaged DAG worth reporting.
