# QXYCell overview

<a name="core-staged-workflow"></a>
<a name="technical-overview"></a>

QXYCell combines the cell measurement table (intensities and coordinates), threshold classifier JSONs (marker cutoffs) and annotation GeoJSONs (sample and tissue regions) from a QuPath project in an AnnData analysis. The [staged workflow](04_running_workflow.md#core-staged-workflow) shows how to use these files to assign and plot cell types.

| Topic | Current guide |
|---|---|
| Inputs and classifier conflicts | [QuPath preparation](02_qupath_preparation.md) |
| Sample annotations and TMA cores | [Sample metadata](05_metadata.md#prepare-the-metadata-table) |
| Cell-type rules and expert review | [Cell typing](06_cell_typing.md) |
| Plot defaults and spatial neighbourhoods | [Plotting](07_plotting.md) · [Cellular neighbourhoods](08_cellular_neighbourhoods.md) |
| Outputs, AnnData fields and rerun rules | [AnnData structure and outputs](09_anndata_and_outputs.md) |
