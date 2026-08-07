# Stage 4: merge + output scaling

Combines the per-dataset class scores into one chemical class x sample matrix
and scales it, producing the stacked CSV.

Reads the class scores of each dataset. Produces one integrated matrix: rows are
chemical classes, columns are samples, with a `Dataset` row and harmonised label
rows on top.

## Config

- `join_strategy` - `inner` keeps the classes shared by every dataset; `outer`
  keeps the union (a class missing from a dataset is filled with its mean across
  samples).
- `output_scaling` - `autoscaling` (each class centred to mean 0 and unit
  variance, ready for PCA), `meancentering`, or `none`.
- `primary_factor` - which label row leads the CSV after `Dataset`.
- `label_map` - harmonises raw metadata values (e.g. `CD` and `UC` to `IBD`).

## Fixed settings (edit `stage4_merge.py` to change)

Stage 4 has no tunable constants; these are its fixed behaviours:

- Missing-value fill - when a kept class is absent from one dataset, its cells
  are filled with that class's mean across all samples before scaling.
- Autoscaling standard deviation - `autoscaling` uses scikit-learn
  `StandardScaler(with_std=True)`, i.e. the population standard deviation
  (ddof = 0).
- Empty-class drop - a class that is all-missing across every sample after the
  join is removed from the matrix.
- Single-dataset `Dataset` row - omitted automatically when only one dataset is
  merged (there is nothing to distinguish).
