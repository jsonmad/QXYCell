# Cell typing

1. **Set a cutoff for each marker.** In QuPath, select the marker’s mean or median intensity measurement in a single-measurement classifier. Adjust the cutoff while previewing positive and negative cells across representative tissue regions, then save the classifier as a JSON file. [QuPath classifier setup](02_qupath_preparation.md#threshold-classifiers)
2. **Apply the cutoffs to the cell measurements.** QXYCell reads the classifier JSONs or a reviewed threshold table, which can specify different cutoffs by image. For each marker, cells at or above the cutoff are positive and cells below it are negative. [Apply marker thresholds](03_running_workflow.md#3-apply-marker-thresholds)
3. **Assign cell types from marker combinations.** QXYCell checks each cell against the rules in the reviewed YAML file, in order. For example, a rule can label a cell `CD8_T_cell` if it is CD3-positive, CD8-positive and CD4-negative. The first matching rule assigns the label. Cells that match none receive `Unknown` by default.

## Prerequisites

Thresholding creates `adata.obs["<MARKER>_pos"]` columns. Cell-type rules use
the marker portion of those names exactly, including compartment suffixes such
as `CD3-nuc`, `CD3-mem`, or `CD3-cyto`.

```python
sorted(column for column in adata.obs.columns if column.endswith("_pos"))
```

## Generate a first-pass LLM prompt

QXYCell can create an LLM prompt containing the available thresholded markers and
project context:

```python
prompt = qxy.celltype_prompt(
    adata,
    context=(
        "Describe the tissue, disease, experimental groups, and expected "
        "cell populations."
    ),
)
```

The prompt is printed, returned, and saved to:

```text
celltype/current_prompt.txt
```

Copy it into an external LLM to draft `celltype_logic.yaml`. Treat the response
only as a starting point. A biology domain expert must review the marker names,
phenotypes, exclusions, rule order, and fallback behavior before the YAML is
applied.

## Cell-type YAML structure

The file can contain exclusive cell-type `rules`, non-exclusive `features`,
and `derived_features`:

```yaml
rules:
  - name: CD8_T_cell
    positive: [CD3, CD8]
    negative: [CD4]

  - name: CD4_T_cell
    positive: [CD3, CD4]
    negative: [CD8]

  - name: Macrophage
    positive: [CD68]
    any_positive: [CD163, CD206]

features:
  PD1_positive:
    positive: [PD1]

  Proliferating:
    positive: [Ki67]

derived_features:
  PD1_proliferating:
    all_of: [PD1_positive, Proliferating]
```

Rules and features should use marker names present in the generated prompt.
Derived features may also use feature names defined in the same YAML.

## Rule behavior

Cell-type rules are exclusive and evaluated from top to bottom. The first
matching rule assigns `adata.obs["celltype"]`; later matching rules cannot
replace it.

- `positive` requires every listed marker or feature to be positive.
- `negative` requires every listed marker or feature to be negative.
- `any_positive` requires at least one listed marker or feature to be positive.

Place rare and specific phenotypes before broad parent populations. Otherwise,
a broad early rule may capture cells intended for a later subtype. Cells that
match no rule receive `Unknown` by default.

Features are non-exclusive flags and do not assign a cell type. Derived
features can combine markers or previously defined feature columns with:

- `positive` or `all_of` for references that must all be positive;
- `negative` or `none_of` for references that must all be negative; and
- `any_of` for at least one positive reference.

## Apply reviewed logic

Save the reviewed YAML, preferably in the active run folder, and apply it:

```python
summary = qxy.celltype(
    adata,
    "/path/to/output/celltype/celltype_logic.yaml",
)
```

`qxy.apply_celltypes()` is the equivalent long function name. If no YAML path
is supplied, QXYCell uses the newest `.yaml` or `.yml` file in the active
`celltype/` folder and prints the selected path.

Alternative output names can be supplied when required:

```python
summary = qxy.celltype(
    adata,
    "/path/to/celltype_logic.yaml",
    celltype_column="celltype_reviewed",
    unknown_label="Unassigned",
)
```

## Review assignments

Inspect counts and the returned diagnostics before continuing:

```python
adata.obs["celltype"].value_counts(dropna=False)
summary["unknown_count"]
summary["zero_raw_match_rules"]
summary["zero_assigned_rules"]
summary["missing_references"]
summary["multi_rule_match_count"]
```

An empty `zero_assigned_rules` list means every rule assigned at least one cell. The rule-summary TSV reports raw matches, assigned cells, cells blocked by
earlier rules, overlap with other rules, and missing references for every
rule. Rules with raw matches but no assignments were completely captured by
earlier rules and usually need their order or definitions reviewed.

Validate the result spatially and against marker patterns:

```python
qxy.plot_spatial(adata, category_col="celltype", show=True)
qxy.plot_marker_positivity_heatmap(
    adata,
    category_col="celltype",
    show=True,
)
qxy.plot_marker_intensity_heatmap(
    adata,
    category_col="celltype",
    show=True,
)
```

These plots are biological sanity checks, not independent validation of the
cell-type schema.

## Outputs and provenance

Cell typing adds or replaces:

- `adata.obs["celltype"]`, or the selected `celltype_column`;
- non-exclusive feature and derived-feature columns from the YAML;
- `adata.uns["qxycell_celltyping"]`; and
- staged provenance in `adata.uns["qxycell"]`.

It also writes:

```text
celltype/celltype_rules_summary_<yaml-name>.tsv
tables/celltype_counts.csv
```

The active H5AD and public observation/marker tables are checkpointed after a
successful application.

## Revise and rerun

After editing the YAML, rerun `qxy.celltype(adata, reviewed_yaml)` and compare counts and rule diagnostics. For earlier inputs, see [what to rerun after changes](11_what_to_rerun_after_changes.md).

## Common problems

- **No thresholded markers:** apply Stage 3 before generating the prompt.
- **A rule assigns no cells:** inspect its missing references, raw matches, and
  whether an earlier rule captured the same cells.
- **Too many `Unknown` cells:** check threshold quality, missing phenotypes,
  overly restrictive exclusions, and unsupported marker combinations.
- **Unexpected broad population:** move specific rules earlier or add
  biologically justified negative markers to the broad rule.
- **Wrong YAML selected automatically:** pass the intended YAML path
  explicitly.

## Related documentation

- Prepare and revise thresholds with
  [Workflow guide](03_running_workflow.md#threshold-tables-and-refinement).
- Follow checkpoint and rerun order in
  [Running the staged workflow](03_running_workflow.md).
- Create validation figures with the [plotting guide](06_plotting.md).
- Continue to [cellular neighbourhood analysis](07_cellular_neighbourhoods.md).
