# Plotting

| Question | Figure |
|---|---|
| Where are the cells, and do the regions align? | [Centroid map](#spatial-plots), [cell boundaries](#cell-boundaries) or [annotation overlay](#annotation-polygons) |
| How frequent is each cell type? | [Stacked bar by image, sample or group](#stacked-bar-plots) |
| Which markers distinguish my cell types? | [Marker heatmaps](#marker-heatmaps) for the fraction positive or the relative mean intensity |
| How do neighbourhood proportions vary across samples? | [Neighbourhood heatmap](#cellular-neighbourhood-heatmaps) |

Figures are written under the active run’s `plots/` folder.

## Spatial plots

```python
qxy.plot_spatial(adata)
```

The default groups cells by `Sample` when available and otherwise by `Image`. Set `sample_col="Image"` for one panel per image or `category_col="cn"` to colour by neighbourhood. Unknown and negative cells appear in the grey background.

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

## Cellular-neighbourhood heatmaps

```python
qxy.plot_cn_heatmap(adata)
```

Each column shows the fraction of cells in each neighbourhood for one sample (or image if sample labels are unavailable). Columns sum to one. Set `sample_col="Image"` to group by image, `normalize="cn"` for the sample distribution within each neighbourhood, or `condition_col="group"` to add a condition strip.

## Figure options

Spatial, cell-boundary and annotation plots default to PNG. Stacked bars and heatmaps default to PDF. Heatmaps also accept `save_png`, `save_svg` and `save_tiff`.

Set `cmap` on heatmaps, for example `"batlow"` for fractions or `"roma"` for Z-scored intensity. Spatial plots, stacked bars and marker heatmap row strips share category colours stored in `adata.uns["qxycell"]["palettes"]`. See the [plotting reference](11_function_reference.md#plotting-commands) for more options.
