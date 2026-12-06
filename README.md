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

1. [Prepare your QuPath exports](docs/02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell). Export the **cell measurement table** (CSV or TSV) for intensities and coordinates, save the **threshold classifier JSONs** for marker cutoffs, and export the **annotation GeoJSONs** for samples, tissue regions and exclusions.
2. [Run the staged workflow](docs/04_running_workflow.md). Import the cells, assign them to annotated regions, apply marker thresholds, then use reviewed cell-type rules and plot the assignments.
3. [Reopen a saved analysis](docs/09_anndata_and_outputs.md#load) to continue from its checkpoint.

## Installation

Use your usual Python editor, notebook or terminal with the `qxycell` environment. [Install QXYCell locally](docs/04_running_workflow.md#install-locally) or [use the shared environment on the Sydney Cytometry OVD](docs/04_running_workflow.md#use-qxycell-on-the-ovd).

## Workflow

![Workflow from multiplex imaging through QuPath to AnnData and spatial analysis](docs/assets/qxycell_workflow.png)

## Documentation

[Browse the guides by task](docs/README.md) · [Python and command-line reference](docs/11_function_reference.md)

## Support and license

Report bugs or request features through [GitHub Issues](https://github.com/jsonmad/QXYCell/issues). For security reports, follow the [security policy](SECURITY.md). QXYCell uses the [MIT licence](LICENSE).
