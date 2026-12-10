# QXYCell

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/qxycell-badge-dark.png">
    <img src="docs/assets/qxycell-badge.png" alt="QXYCell badge" width="96">
  </picture>
</p>

QXYCell builds a spatial single-cell dataset in AnnData (`.h5ad`) from a multiplex immunofluorescence project in QuPath. Use it to identify marker-positive cells, assign cell types from reviewed rules, and analyse their spatial neighbourhoods.

<a name="prepare-data-in-qupath"></a>

## Quick start

1. [Prepare your QuPath exports](docs/02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell). Export the **cell measurement table** (CSV or TSV) for cell features and coordinates, save the **threshold classifier JSONs** for marker cutoffs, and export the **annotation GeoJSONs** for cell boundries, samples regions, tissue regions, and/or exclusions regions.
2. [Run the staged workflow](docs/03_running_workflow.md). Import the cell tables, assign them to annotated regions, apply marker thresholds, then use reviewed cell-type logic rules and spatially plot the cell type assignments.
3. [Reopen a saved analysis](docs/08_anndata_and_outputs.md#load) to continue from its checkpoint.

## Installation

Use your usual Python editor, notebook or terminal with the `qxycell` environment. [Installation instructions](docs/03_running_workflow.md#install-locally)

## Workflow

![Workflow from multiplex imaging through QuPath to AnnData and spatial analysis](docs/assets/qxycell_workflow.png)

## Example output

![Spatial maps of selected T-cell phenotypes in three samples labelled F, G and H](docs/assets/example-spatial-celltypes.png)

Selected T-cell phenotypes are shown over the all-cell background in three
whole samples, matching the cellular-neighbourhood example. The maps use the
same physical scale and preserve spatial aspect ratios. Sample labels have
been replaced with aliases. See more [example plots and explanations](docs/06_plotting.md).

## Documentation

[Browse the guides by task](docs/README.md)

1. [QuPath quick start for QXYCell](docs/01_qupath_quick_start.md)
2. [Prepare QuPath data for QXYCell](docs/02_qupath_preparation.md)
3. [Running the staged QXYCell workflow](docs/03_running_workflow.md)
4. [Sample metadata](docs/04_metadata.md)
5. [Cell typing](docs/05_cell_typing.md)
6. [Plotting](docs/06_plotting.md)
7. [Cellular neighbourhoods](docs/07_cellular_neighbourhoods.md)
8. [AnnData structure and outputs](docs/08_anndata_and_outputs.md)
9. [QXYCell overview](docs/09_overview.md)
10. [Python and command-line reference](docs/10_function_reference.md)
11. [What to rerun after changes](docs/11_what_to_rerun_after_changes.md)

## Support and license

Report bugs or request features through [GitHub Issues](https://github.com/jsonmad/QXYCell/issues). For security reports, follow the [security policy](SECURITY.md). QXYCell uses the [MIT licence](LICENSE).
