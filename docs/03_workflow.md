# QXYCell technical workflow

<a name="forward-workflow"></a>

The [staged workflow](04_running_workflow.md#core-staged-workflow) imports the cell measurement table, assigns cells to regions from the annotation GeoJSONs and applies marker cutoffs from the threshold classifier JSONs. It then uses reviewed rules to assign and plot cell types.

## Rerun dependencies

Use [What to rerun after changes](09_anndata_and_outputs.md#what-to-rerun-after-changes) to resume after changing annotations, exclusion polygons, marker thresholds or cell-type rules.
