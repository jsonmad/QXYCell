# What to rerun after changes

For a full rebuild, use a fresh output folder so earlier reports and figures remain associated with the run that produced them.

| What changed? | Where to restart | What to regenerate |
|---|---|---|
| Cell segmentation, measurements or object IDs | Re-export measurements and any matching cell boundaries, then run `qxy.import_cells`. | Reapply the spatial data, exclusions, thresholds, metadata and rules used in the original analysis. |
| Annotation or cell-boundary GeoJSON, or pixel calibration | Run `qxy.add_annotations(adata, pixel_size_um=...)` with the verified value. | Refresh dependent thresholds, cell types and analyses. If the object has already been filtered and membership of an exclusion region may change, use the next row. |
| An exclusion polygon changed after cells were removed | **Reimport the full measurement table**, add the updated annotations, then repeat `qxy.remove_cells` with the exclusion label. | Reapply thresholds and rules to the rebuilt cell set. Rebuild metadata joins, neighbourhoods and plots used downstream. A filtered H5AD alone cannot restore excluded rows. |
| Classifier JSON or a reviewed threshold table | Rerun `qxy.threshold_from_classifiers` or `qxy.threshold_from_table` for the chosen source. | Review the available markers and rules, reapply cell typing and regenerate dependent results. Copy the generated classifier TSV before editing it. [Threshold refinement](03_running_workflow.md#threshold-tables-and-refinement) |
| Context used to draft rules | Rerun `qxy.celltype_prompt`. It replaces `celltype/current_prompt.txt`. | Review the existing YAML against the revised prompt. Reapply the reviewed rules. |
| Cell-type YAML | Run `qxy.celltype(adata, reviewed_yaml)`. | Check assignment counts and rule diagnostics. Recalculate neighbourhoods or figures that depend on those labels. |
| Plot layout, palette or format | Rerun the plotting call. | The call writes new figure files. |
