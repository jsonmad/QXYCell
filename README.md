# QXYCell

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/qxycell-badge-dark.png">
    <img src="docs/assets/qxycell-badge.png" alt="QXYCell badge" width="96">
  </picture>
</p>

QXYCell builds a spatial single-cell dataset in AnnData (`.h5ad`) using data prepared in QuPath from multiplex immunofluorescence images. Use it to identify marker-positive cells, assign cell types from reviewed rules, and analyse their spatial relationships.

<a name="prepare-data-in-qupath"></a>

## Quick start

1. [Prepare your QuPath project folder](docs/02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell). Export the **cell measurement table** (CSV or TSV) for cell features and coordinates, save the **threshold classifier JSONs** for marker cutoffs, and export the **annotation GeoJSONs** for cell boundries, samples regions, tissue regions, and/or exclusions regions. Keep all exports within the QuPath project folder.
2. [Run the staged workflow](docs/03_running_workflow.md). Import the cell tables, assign them to annotated regions, apply marker thresholds, then use reviewed cell-type logic rules to assign cell types. Spatially plot the cell type assignments to assess their tissue distribution.
3. [Reopen a saved analysis](docs/08_anndata_and_outputs.md#load) to continue from its checkpoint.

## Installation

Use your usual Python editor, notebook or terminal with the `qxycell` environment. [Installation instructions](docs/03_running_workflow.md#install-locally)

## Workflow

![Workflow from multiplex imaging through QuPath to AnnData and spatial analysis](docs/assets/qxycell_workflow.png)

## Example output

### AnnData object

QXYCell uses the exported image data in a QuPath project folder to create an AnnData spatial object (`h5ad/qxycell.h5ad`) in the run folder.
Each row of `adata.X` is a cell, and each column is a QuPath feature measurement.
QXYCell uses the QuPath measurements and cutoffs specified for each marker in the classifier JSON files to create a threshold table for gating marker positivity.

```python
import qxycell as qxy

adata = qxy.load("/path/to/run_folder/h5ad/qxycell.h5ad")
print(adata)  # Shows the dataset dimensions and available fields
```

[Explore the AnnData structure and outputs](docs/08_anndata_and_outputs.md#anndata-layout).

The plots below use whole samples from a multiplex imaging analysis. The spatial maps show Samples F, G and H at the
same physical scale, preserving their aspect ratios.

<br>

### Spatial cell types

Selected T-cell phenotypes are shown over a grey background of all cells.
[Generate spatial plots](docs/06_plotting.md#spatial-plots).

![Spatial maps of selected T-cell phenotypes in three samples labelled F, G and H](docs/assets/example-spatial-celltypes.png)

<br>

### T-cell composition

Each bar shows the proportions of selected T-cell phenotypes in a sample.
[Generate stacked bar plots](docs/06_plotting.md#stacked-bar-plots).

<img src="docs/assets/example-celltype-stacked-bar.png" alt="Stacked bars showing the T-cell phenotype composition of Samples A to E" width="70%">

<br>

### Marker positivity

The heatmap shows the fraction of cells positive for each marker, grouped by
cell type. [Generate marker heatmaps](docs/06_plotting.md#marker-heatmaps).

<img src="docs/assets/example-marker-positivity.png" alt="Heatmap of marker-positive fractions by cell type across Samples A to E" width="39.2%">

<br>

### Marker intensity

Mean marker intensities are Z-scored across cell types for each marker.
[Generate marker heatmaps](docs/06_plotting.md#marker-heatmaps).

<img src="docs/assets/example-marker-intensity.png" alt="Heatmap of Z-scored mean marker intensities by cell type across Samples A to E" width="39.2%">

<br>

### Cellular neighbourhood maps

These maps show five neighbourhood clusters across the same three samples.
[Generate and plot cellular neighbourhoods](docs/07_cellular_neighbourhoods.md).

![Spatial maps of five cellular-neighbourhood clusters in Samples F, G and H](docs/assets/example-cn-spatial.png)

<br>

### Cellular neighbourhood proportions

Each column shows the fraction of cells in each neighbourhood for a sample.
[Generate neighbourhood heatmaps](docs/06_plotting.md#cellular-neighbourhood-heatmaps).

<img src="docs/assets/example-cn-heatmap.png" alt="Heatmap of neighbourhood fractions for Samples F, G and H" width="39.2%">

## Documentation

[Browse the guides by task](docs/README.md)

1. [Prepare QuPath data for QXYCell](docs/02_qupath_preparation.md)
2. [Running the staged QXYCell workflow](docs/03_running_workflow.md)
3. [Sample metadata](docs/04_metadata.md)
4. [Cell typing](docs/05_cell_typing.md)
5. [Plotting](docs/06_plotting.md)
6. [Cellular neighbourhoods](docs/07_cellular_neighbourhoods.md)
7. [AnnData structure and outputs](docs/08_anndata_and_outputs.md)
8. [QXYCell overview](docs/09_overview.md)
9. [Python and command-line reference](docs/10_function_reference.md)
10. [What to rerun after changes](docs/11_what_to_rerun_after_changes.md)

## Support and license

Report bugs or request features through [GitHub Issues](https://github.com/jsonmad/QXYCell/issues). For security reports, follow the [security policy](SECURITY.md). QXYCell uses the [MIT licence](LICENSE).
