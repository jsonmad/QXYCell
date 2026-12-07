# QXYCell documentation

| Where are you starting? | Open |
|---|---|
| I have images or a QuPath project | [Prepare the cell measurement table, threshold classifier JSONs and annotation GeoJSONs](02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell) |
| My QuPath exports are ready | [Import cells, assign regions and apply thresholds](03_running_workflow.md#core-staged-workflow) |
| I already have a QXYCell `.h5ad` | [Open the saved analysis](08_anndata_and_outputs.md#load) |

[Set up the QXYCell environment](03_running_workflow.md#install-locally) for your preferred Python editor, notebook or terminal.

## Analysis tasks

| I want to… | Guide |
|---|---|
| Identify several biopsies or specimens in one QuPath image | [Multiple samples in one image](02_qupath_preparation.md#multiple-samples-in-one-image) |
| Change a marker cutoff for one image or resolve competing classifiers | [Threshold tables and refinement](03_running_workflow.md#threshold-tables-and-refinement) |
| Attach project metadata to images, samples or TMA cores | [Sample metadata](04_metadata.md#prepare-the-metadata-table) |
| Write cell-type rules or understand an unexpected assignment | [Cell typing](05_cell_typing.md) |
| Plot cell locations, outlines, marker heatmaps or proportions | [Plotting](06_plotting.md) |
| Calculate local cell-type composition and find neighbourhood labels | [Cellular neighbourhoods](07_cellular_neighbourhoods.md) |
| Work out what to rerun after editing exclusions, thresholds or YAML | [What to rerun after changes](03_running_workflow.md#what-to-rerun-after-changes) |
| Find a field, output file or stage record | [AnnData structure and outputs](08_anndata_and_outputs.md) |

## Reference

[Python functions and CLI commands](10_function_reference.md)
