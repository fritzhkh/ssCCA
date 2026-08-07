#!/usr/bin/env python3
"""
Export the package's per-metabolite ChEBI DAG assignments, for comparison against
your original standalone ChEBI DAG script.

It runs Stage 1 (if needed) + Stage 2 (ChEBI DAG) on the IBD datasets using the
LOCAL OBO, then writes one CSV per dataset with:

    Metabolite_name, ChEBI_ID, Assigned_Chemical_Class, Assigned_Depth

so you can diff these against your original output row by row.

Usage
-----
From the repository root:

    python tools/export_dag_assignments.py

By default it uses the pre-annotated *_ChEBI.csv inputs (skips Stage 1) and the
OBO at examples/ibd/chebi.obo, in dynamic mode across all three datasets (true
multi-dataset dynamic, matching a normal run). Outputs land in
examples/ibd/dag_assignments/.

Options:
    --obo PATH        path to chebi.obo            (default examples/ibd/chebi.obo)
    --mode MODE       'dynamic' or an integer      (default dynamic)
    --from-names      resolve ChEBI IDs from names via ChemEquivMapper (Stage 1)
                      instead of using the pre-annotated *_ChEBI.csv
    --out DIR         output directory             (default examples/ibd/dag_assignments)

Compare, e.g.:
    # your original wrote ST000923_orig.csv with the same columns
    python -c "import pandas as pd; \
      a=pd.read_csv('examples/ibd/dag_assignments/ST000923.csv'); \
      b=pd.read_csv('ST000923_orig.csv'); \
      m=a.merge(b, on='Metabolite_name', suffixes=('_pkg','_orig')); \
      diff=m[m['Assigned_Chemical_Class_pkg']!=m['Assigned_Chemical_Class_orig']]; \
      print('rows differing on class:', len(diff)); print(diff.head(20))"
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pandas as pd  # noqa: E402

from sscca import PipelineConfig, DatasetConfig  # noqa: E402
from sscca.dataflow import read_dataset  # noqa: E402
from sscca import stage1_annotate, stage2_chebi_dag  # noqa: E402


DATASETS = ("ST000923", "ST001000", "MTBLS8713")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--obo", default=str(ROOT / "examples" / "ibd" / "chebi.obo"))
    ap.add_argument("--mode", default="dynamic")
    ap.add_argument("--from-names", action="store_true")
    ap.add_argument("--out", default=str(ROOT / "examples" / "ibd" / "dag_assignments"))
    args = ap.parse_args()

    obo = Path(args.obo)
    if not obo.exists():
        raise SystemExit(
            f"OBO not found at {obo}. Download chebi.obo from "
            "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/ and pass --obo.")

    mode = args.mode if args.mode == "dynamic" else int(args.mode)
    id_source = "chemequivmapper" if args.from_names else "pre-annotated"
    suffix = "RefMet" if args.from_names else "ChEBI"

    cfg = PipelineConfig(
        class_source="chebi_dag", chebi_ontology_source="obo", obo_path=str(obo),
        chemequiv_chebi_source="local", chebi_max_step=2,
        chebi_pipeline_mode=mode, primary_factor="Diagnosis",
        datasets=[DatasetConfig(name=n,
                                path=str(ROOT / "examples" / "ibd" / f"{n}_{suffix}.csv"),
                                chebi_id_source=id_source,
                                skip_log2=(n == "MTBLS8713"))
                  for n in DATASETS],
    )
    cfg.cache_dir = str(obo.parent)

    datasets = {d.name: read_dataset(d.path, d.name) for d in cfg.datasets}
    if args.from_names:
        need = {n: ds for n, ds in datasets.items()}
        datasets.update(stage1_annotate.run(need, cfg))
    datasets = stage2_chebi_dag.run(datasets, cfg)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, ds in datasets.items():
        rows = [{"Metabolite_name": m,
                 "ChEBI_ID": ds.chebi_id.get(m, ""),
                 "Assigned_Chemical_Class": ds.chemical_class.get(m, "Unclassified"),
                 "Assigned_Depth": ds.assigned_depth.get(m)}
                for m in ds.metabolites]
        path = out_dir / f"{name}.csv"
        pd.DataFrame(rows).to_csv(path, index=False)
        n_assigned = sum(1 for r in rows if r["Assigned_Chemical_Class"] != "Unclassified")
        print(f"{name}: wrote {path}  ({n_assigned}/{len(rows)} assigned)")

    print(f"\nMode: {cfg.effective_chebi_pipeline_mode()}  |  OBO: {obo}")
    print("Diff these against your original per-metabolite output on Metabolite_name.")


if __name__ == "__main__":
    main()
