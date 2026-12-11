# Plotting

| Question | Figure |
|---|---|
| Where are the cells, and do the regions align? | [Centroid map](#spatial-plots), [cell boundaries](#cell-boundaries) or [annotation overlay](#annotation-polygons) |
| How frequent is each cell type? | [Stacked bar by image, sample or group](#stacked-bar-plots) |
| Which markers distinguish my cell types? | [Marker heatmaps](#marker-heatmaps) for the fraction positive or the relative mean intensity |
| How do neighbourhood proportions vary across samples? | [Neighbourhood heatmap](#cellular-neighbourhood-heatmaps) |

Figures are written under the active run’s `plots/` folder.

The stacked-bar and marker heatmap examples below use five whole samples from
a real multiplex imaging analysis. Samples A and B share one slide; C and D
share another. The cell-type spatial maps and neighbourhood examples use three
additional whole samples labelled F, G and H.
The study annotated one sample per slide and assigned other cells on that
slide to the paired sample. Cells flagged for exclusion were removed. Sample
and image labels have been replaced with aliases, which are consistent across
the figures. The cell-type plots share a palette adapted from [Sanzo Wada's
combination #287](https://wadacolors.com/combinations/287/) and expanded to
seven categories; neighbourhood clusters use their own colours. The spatial
maps retain real tissue geometry;
replacing labels does not guarantee that samples cannot be re-identified.
The plots illustrate QXYCell output; they do not independently validate the
cell-type assignments.

## Spatial plots

```python
qxy.plot_spatial(adata)
```

The default groups cells by `Sample` when available and otherwise by `Image`. Set `sample_col="Image"` for one panel per image or `category_col="cn"` to colour by neighbourhood. Unknown and negative cells appear in the grey background.

![Cell-centroid maps for Samples F, G and H with selected T-cell phenotypes coloured over a grey all-cell background](assets/example-spatial-celltypes.png)

These maps show selected T-cell phenotypes across the whole of Samples F, G
and H, the same samples shown in the [neighbourhood spatial maps](07_cellular_neighbourhoods.md#review-and-plot-neighbourhoods).
Grey dots show all retained cells; the scale bars are 1 mm. All three panels
use the same spatial extent and equal X:Y scaling, so the samples retain their
aspect ratios and relative sizes. The example uses `celltypes` to select
coloured categories and `combined=True` to place the samples in one figure.

## Cell boundaries

When `adata.obs["cell_polygon_wkt"]` is available, plot cell polygons instead
of centroid dots:

```python
qxy.plot_cell_boundaries(
    adata,
    sample_col="Sample",
    samples=["sample_A", "sample_B"],
    label_celltypes="Tumor",
    auto_figsize=True,
    flip_y=True,
    save_pdf=False,
)
```

Boundary plots are more memory-intensive because every cell is drawn as a
polygon. Labels are optional and are added only for the cell types selected by
`label_celltypes`.

## Annotation polygons

Plot the original QuPath annotation polygons:

```python
qxy.plot_annotation_polygons(adata)
```

Pass `project_dir` if the QuPath project moved. QXYCell stores annotation membership rather than polygon geometry in AnnData,
so this function reloads GeoJSON from the project folder and applies the saved
pixel size. A low-resolution cell-density underlay is enabled by default.
Polygons use boundary-only rendering unless `fill=True`.

After `qxy.simple_image_names()`, the default `image_col="Image"` uses
`Image_original` to match GeoJSON and cell locations, while titles and filenames
use the short `Image` labels. The `images` filter accepts either short labels or
original image names. An explicit alternative `image_col` is used as supplied.

Adjust `boundary_linewidth` for outlines or `underlay_alpha` for the background density. The diagnostic plot is saved as a PNG.

## Stacked bar plots

Plot cell-type or neighbourhood frequencies per sample:

```python
qxy.plot_stacked_bar(adata)
```

Set `group_col="group"` to compare experimental groups or `category_col="cn"` to plot neighbourhoods.

<img src="assets/example-celltype-stacked-bar.png" alt="Stacked bars showing the T-cell phenotype composition of five samples labelled A to E" width="70%">

In this example, `celltypes` selects the T-cell phenotypes and
`denominator="plotted_cells"` makes each bar sum to 100% of those selected
cells. The general `Cell` and `Unknown` categories are not included in the
bars. The five bars use all retained cells in each whole sample.

Publication-width controls use `width="single"` for 90 mm or
`width="double"` for 180 mm. Set `bar_width_mm` to control individual bar
width.

## Marker heatmaps

Marker positivity and intensity are separate functions:

```python
# Fraction positive per category and marker, scaled 0–1.
qxy.plot_marker_positivity_heatmap(adata)

# Z-scored mean intensity per category and marker.
qxy.plot_marker_intensity_heatmap(adata)
```

Positivity reads `adata.obs["<marker>_pos"]`. Intensity starts with the mean
intensity for each category and marker, then Z-scores each marker across
categories. It is not a median or count heatmap.

When `markers=None`, heatmaps use the exact threshold source measurement,
including Mean or Median, and display the canonical compartment-aware marker
name. Each heatmap saves the plotted matrix as CSV alongside the figure. The
legacy `plot_marker_heatmap(values=...)` entry point remains for older code.

<img src="assets/example-marker-positivity.png" alt="Heatmap of marker-positive fractions for the cell types in five samples labelled A to E" width="49%">

<img src="assets/example-marker-intensity.png" alt="Heatmap of Z-scored mean marker intensities for the cell types in five samples labelled A to E" width="49%">

The first example shows the fraction positive from 0 to 1. The second shows
Z-scored mean nuclear median intensities, calculated across the cell-type
rows for each marker. Both use the retained cells from all five samples A–E, and
their row strips share the cell-type colours used above.

## Cellular-neighbourhood heatmaps

```python
qxy.plot_cn_heatmap(adata)
```

Each column shows the fraction of cells in each neighbourhood for one sample (or image if sample labels are unavailable). Columns sum to one. Set `sample_col="Image"` to group by image, `normalize="cn"` for the sample distribution within each neighbourhood, or `condition_col="group"` to add a condition strip.

<img src="assets/example-cn-heatmap.png" alt="Heatmap of neighbourhood fractions for three samples labelled F, G and H" width="49%">

This example uses three whole samples. It clusters 12-neighbour cell-type
profiles, built separately for each sample, into five neighbourhoods (N0–N4),
including `Cell` and `Unknown` in the profiles. Each column shows the
neighbourhood fractions within that sample, and the row colours match the
spatial maps. See the matching
[spatial neighbourhood maps](07_cellular_neighbourhoods.md#review-and-plot-neighbourhoods).

## Figure options

Spatial, cell-boundary and annotation plots default to PNG. Stacked bars and heatmaps default to PDF. Heatmaps also accept `save_png`, `save_svg` and `save_tiff`.

Set `cmap` on heatmaps, for example `"batlow"` for fractions or `"roma"` for Z-scored intensity. Spatial plots, stacked bars and marker heatmap row strips share category colours stored in `adata.uns["qxycell"]["palettes"]`. See the [plotting reference](10_function_reference.md#plotting-commands) for more options.
