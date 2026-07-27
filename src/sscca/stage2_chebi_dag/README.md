# Stage 2 (ChEBI DAG): chemical class assignment

Assigns a chemical class to each metabolite by walking the ChEBI ontology: the
OBO file is built into a directed acyclic graph, node depths are computed by
longest path from the root, and each metabolite is assigned to the deepest
ancestor at the chosen depth that is shared across the datasets. Charged species
are mapped to their neutral parent first, and a multi-stage rescue reaches
metabolites that would otherwise be left unassigned.

Reads a dataset's ChEBI IDs. Produces the chemical class for each metabolite.
Needs the ChEBI OBO file, downloaded to `cache_dir` on first run.

## How it works

1. **DAG construction** - `chebi.obo` is parsed into a directed acyclic graph of
   `is_a` relationships. Charge-state normalisation maps deprotonated or
   zwitterionic forms to their neutral parent first, using `is_conjugate_base_of`
   and `has_functional_parent` relationships (`NORMALISE_CHARGE_STATES`).
2. **Depth computation** - each node's depth is the **longest path** from the
   root, which guarantees `steps_climbed = original_depth − assigned_depth ≥ 0`
   for every assignment.
3. **Ancestor climbing and class assignment** - each metabolite is assigned to
   the deepest ancestor node that meets the depth threshold (`chebi_depth`) and
   is shared across the datasets.
4. **Intensity aggregation** - sample intensities are summed for all metabolites
   that land on the same assigned class node.
5. **Rescue passes** - before a metabolite is left excluded, three passes extend
   the shared-class pool:
   - *Stage-A (sibling-climb)* - climbs each unshared metabolite to its nearest
     shared ancestor.
   - *Stage-B (smart ancestor rescue)* - for those still unshared, looks up to
     `MAX_RESCUE_STEPS` above the assigned node and checks whether a common
     ancestor is reachable in every other dataset within the same budget.
   - *Cleanup-A* - a second sibling-climb after Stage-B to capture classes newly
     created by Stage-B reassignments.
6. **Deep-excluded rescue** (`DEEP_RESCUE_ENABLED`) - a second-chance pass for
   metabolites that stay excluded despite a deep (specific) ChEBI annotation,
   searching up to `DEEP_RESCUE_MAX_STEPS` above the shared pool.
7. **Redundancy reduction** - ancestor–descendant class pairs in the final set
   are detected and, in the default `flag` mode, flagged (never reassigned) so
   the output stays auditable.
8. **Cross-dataset consistency fix** - metabolites assigned to different nodes
   across datasets (multiple valid upward paths) are reconciled to their Lowest
   Common Ancestor; if the LCA is shallower than the depth, the original
   assignments are kept and the conflict is recorded.
9. **Absorb-into-class** (`ABSORB_INTO_CLASS_MAX_STEPS > 0`) - a
   directly-assigned specific species deeper than the threshold climbs up to
   that many steps into its nearest shared class (e.g. sphingomyelin 16:1 →
   sphingomyelin).
10. **Depth-promotion** (`DEPTH_PROMOTION_ENABLED`) - a pass that promotes
    metabolites stuck at shallow classes to deeper, jointly-reachable classes.
    With `SOFT_DEPTH_PROMOTION`, promotions only descend within the same branch
    (to a more-specific subtype), and the source-class guard becomes a soft one:
    a promotion is refused only if it would drop the source class out of the
    shared-across-all-datasets set.
11. **Compound-consistency reconciliation** (`COMPOUND_CONSISTENCY_ENABLED`) -
    a final pass, run after depth-promotion, that keys on the input ChEBI ID
    (so it also catches the same compound named differently across datasets,
    e.g. `histidine` vs `L_Histidine`). For any compound whose across-dataset
    assignments form a single ancestor–descendant chain, every instance is
    re-assigned to the deepest shared class on that chain; conflicts that span
    different ontology branches are left unchanged.

**Pipeline modes.** `dynamic` runs the full per-metabolite pipeline above.
Integer mode (a number, or a single dataset which defaults to 2) instead groups
metabolites into classes holding at least that many distinct compounds per
dataset, with no post-processing.

## Config

- `chebi_depth` - the single ontology depth metabolites are assigned at (a
  direct value; there is no depth grid or depth-scoring step).
- `chebi_pipeline_mode` - `dynamic` (per-metabolite assignment with the full
  rescue pipeline) or an integer (class-grouping: each class must hold at least
  that many distinct compounds per dataset). A single dataset switches to
  integer mode with a default of 2.
- `min_class_size` - in integer mode, the minimum number of compounds a class
  must contain.

## Fixed settings (edit `stage2_chebi_dag.py` to change)

- `NORMALISE_CHARGE_STATES` = `True` - map deprotonated / zwitterionic species to
  their neutral parent (via `is_conjugate_base_of` / `has_functional_parent`)
  before any class assignment.
- `MAX_RESCUE_STEPS` = `3` - the most ontology levels the Stage-A / Stage-B
  rescue passes may climb to find a shared class.
- `ABSORB_INTO_CLASS_MAX_STEPS` = `1` - after assignment, how many steps a
  directly-assigned specific species may climb into its shared parent class.
- `DEEP_RESCUE_ENABLED` = `True`, `DEEP_RESCUE_MAX_STEPS` = `2` - a second-chance
  rescue for metabolites whose ChEBI term is deep but whose class has no shared
  partner across datasets, and how far above the shared pool it may search.
- `DEPTH_PROMOTION_ENABLED` = `True`, `DEPTH_PROMOTION_SCOPE` = `2`,
  `DEPTH_PROMOTION_MIN_CLASS_MEMBERS` = `3` - a post-processing pass that
  promotes shallow assignments to deeper, jointly-reachable classes; the scope
  controls which depths are eligible, and the last value protects small source
  classes from being emptied (used as the floor when `SOFT_DEPTH_PROMOTION` is off).
- `SOFT_DEPTH_PROMOTION` = `True` - restrict depth-promotion to same-branch
  (subtype) moves and replace the member-count floor with a soft guard that only
  blocks a promotion which would drop the source class out of the shared set.
- `COMPOUND_CONSISTENCY_ENABLED` = `True` - run the post-promotion reconciliation
  that keys on ChEBI ID and re-assigns ancestor–descendant conflicts to the
  deepest shared class (branch conflicts are left unchanged).
- `_REDUNDANCY_MODE` = `"flag"`, `_REDUNDANCY_OVERLAP_THRESHOLD` = `0.3` - flag
  overlapping parent–child class pairs (above the overlap threshold) in the
  report without reassigning any metabolite, keeping the output auditable.
- `DEPTH_SCORE_CEILING` = `12.0` - a leftover ceiling from the depth-scoring
  formula; inert now that a single fixed depth is used.
