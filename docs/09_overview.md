# QXYCell overview

<a name="core-staged-workflow"></a>
<a name="technical-overview"></a>

QXYCell combines the cell measurement table (intensities and coordinates), threshold classifier JSONs (marker cutoffs) and annotation GeoJSONs (sample and tissue regions) from a QuPath project in an AnnData analysis. The [staged workflow](03_running_workflow.md#core-staged-workflow) shows how to use these files to assign and plot cell types.

| Topic | Current guide |
|---|---|
| Inputs and classifier conflicts | [QuPath preparation](02_qupath_preparation.md) |
| Sample annotations and TMA cores | [Sample metadata](04_metadata.md#prepare-the-metadata-table) |
| Cell-type rules and expert review | [Cell typing](05_cell_typing.md) |
| Plot defaults and spatial neighbourhoods | [Plotting](06_plotting.md) · [Cellular neighbourhoods](07_cellular_neighbourhoods.md) |
| Outputs and AnnData fields | [AnnData structure and outputs](08_anndata_and_outputs.md) |
| Restarting after a change | [What to rerun after changes](03_running_workflow.md#what-to-rerun-after-changes) |
