# QXYCell

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/qxycell-badge-dark.png">
    <img src="docs/assets/qxycell-badge.png" alt="QXYCell badge" width="96">
  </picture>
</p>

QXYCell converts multiplex immunofluorescence cell measurements exported from QuPath into an AnnData (`.h5ad`) file. Use it to apply marker thresholds, assign cell types from reviewed rules, and analyse their spatial neighbourhoods.

<a name="prepare-data-in-qupath"></a>

## Quick start

1. [Prepare your QuPath exports](docs/02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell). Start with the cell measurement table. Add region or boundary GeoJSON when your analysis uses those features.
2. [Run the staged workflow](docs/04_running_workflow.md). Import the cells, choose a threshold source, apply reviewed cell-type rules and plot the assignments.
3. [Reopen a saved analysis](docs/09_anndata_and_outputs.md#load) to continue from its checkpoint.

## Installation

[Install QXYCell locally](docs/04_running_workflow.md#install-locally) or [start Marimo in the shared Sydney Cytometry OVD environment](docs/04_running_workflow.md#start-marimo-on-the-ovd).

## Workflow

![Workflow from multiplex imaging through QuPath to AnnData and spatial analysis](docs/assets/qxycell_workflow.png)

## Documentation

[Browse the guides by task](docs/README.md) · [Python and command-line reference](docs/11_function_reference.md)

## Support and license

Report bugs or request features through [GitHub Issues](https://github.com/jsonmad/QXYCell/issues). For security reports, follow the [security policy](SECURITY.md). QXYCell uses the [MIT licence](LICENSE).
