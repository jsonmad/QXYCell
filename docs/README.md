# QXYCell documentation

| Where are you starting? | Open |
|---|---|
| I have images or a QuPath project | [Prepare the cell measurement table, threshold classifier JSONs and annotation GeoJSONs](02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell) |
| My QuPath exports are ready | [Import cells, assign regions and apply thresholds](04_running_workflow.md#core-staged-workflow) |
| I already have a QXYCell `.h5ad` | [Open the saved analysis](09_anndata_and_outputs.md#load) |

To work in your preferred Python editor, notebook or terminal, [install QXYCell locally](04_running_workflow.md#install-locally) or [use the shared OVD environment](04_running_workflow.md#use-qxycell-on-the-ovd).

## Analysis tasks

| I want to… | Guide |
|---|---|
| Identify several biopsies or specimens in one QuPath image | [Multiple samples in one image](02_qupath_preparation.md#multiple-samples-in-one-image) |
| Change a marker cutoff for one image or resolve competing classifiers | [Threshold tables and refinement](02_qupath_preparation.md#threshold-tables-and-refinement) |
| Attach project metadata to images, samples or TMA cores | [Sample metadata](05_metadata.md#prepare-the-metadata-table) |
| Write cell-type rules or understand an unexpected assignment | [Cell typing](06_cell_typing.md) |
| Plot cell locations, outlines, marker heatmaps or proportions | [Plotting](07_plotting.md) |
| Calculate local cell-type composition and find neighbourhood labels | [Cellular neighbourhoods](08_cellular_neighbourhoods.md) |
| Work out what to rerun after editing exclusions, thresholds or YAML | [What to rerun after changes](09_anndata_and_outputs.md#what-to-rerun-after-changes) |
| Find a field, output file or stage record | [AnnData structure and outputs](09_anndata_and_outputs.md) |

## Reference

[Python functions and CLI commands](11_function_reference.md) · [Examples of inspecting results](12_function_examples.md)
