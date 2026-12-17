# Python and command-line reference

The calls below use `import qxycell as qxy`. For all keyword arguments and defaults in your installed version, run `help(qxy.plot_spatial)` or substitute the function you are using. For the analysis sequence, see the [staged workflow](03_running_workflow.md#core-staged-workflow).

## Import and inspect

| Call | Result |
|---|---|
| `qxy.check(project_dir)` | Checks the cell measurement tables, threshold classifier JSONs and annotation GeoJSONs in the project. Returns a `qxy.CheckReport` and writes reports to a sibling check folder. Use `count_rows=True` for measurement row counts or `threshold_file=` to check a specific table. |
| `qxy.import_cells(project_dir, output_dir=run_dir)` | Returns AnnData with marker intensities and spatial centroids. Writes the base H5AD and observation/marker tables. Omit `output_dir` for a timestamped sibling folder. |
| `qxy.add_annotations(adata, pixel_size_um=0.28)` | Imports GeoJSON membership and available cell polygons, updates the checkpoint and returns a summary. Supply the verified calibration for your image. |
| `qxy.dataset_summary(adata, sample_col="Image")` | Returns descriptive tables and paths and writes an HTML report under `dataset_summary/`. |

## Annotations and metadata

| Call | Result |
|---|---|
| `qxy.assign_samples(adata)` | Collapses sample-membership columns into categorical `Sample`. Overlap receives `Ambiguous` and cells outside samples have missing values. |
| `qxy.assign_annotations(adata, ["Tumour", "Stroma"], target_col="Region")` | Combines selected annotation columns, reports conflicts and unassigned cells, and drops the source columns by default. Use `drop=False` to keep them. |
| `qxy.assign_core_ids_from_measurements(adata)` | Derives categorical `CoreID` from `TMA Core`. Import runs this automatically when the field is present. |
| `qxy.load_cell_polygons(adata, project_dir, pixel_size_um=0.28)` | Matches cell polygons by object ID, writes WKT to `cell_polygon_wkt` and returns the number matched. |
| `qxy.remove_cells(adata, remove_cells="ignore")` | Filters cells in matching exclusion annotations. The general form is `qxy.remove_annotations(adata, text="ignore")`. Both modify the object in memory by default and accept `copy=True`. |
| `qxy.simple_image_names(adata)` | Shortens `Image`, keeps `Image_original` and returns the name mapping. Set `save=True` to write to the known H5AD. |
| `qxy.add_metadata(adata, metadata, sample_col="Image")` | Joins a table to cells and returns match diagnostics. Use `metadata_sample_col=` for a differently named source key, `columns=` to select fields, and `prefix=` or `overwrite=` for naming conflicts. |

`simple_image_names` keeps the text after the last underscore and strips a trailing `.ome.tiff`. It uses the preserved `Image_original` on later calls, leaves missing names missing and gives colliding names numeric suffixes in first-appearance order. Keep `Image_original` for annotation and classifier matching. By default the edit stays in memory. With `save=True`, the whole current object is written to its known H5AD path. The CSV exports are unchanged.

## Thresholds and cell types

| Call | Result |
|---|---|
| `qxy.generate_threshold_table(project_dir, output_dir=run_dir)` | Returns the path of a new timestamped table for review. |
| `qxy.threshold_from_classifiers(adata)` | Applies simple QuPath classifier JSONs and writes applied values to `thresholds/classifier_thresholds.tsv`. |
| `qxy.threshold_from_table(adata, threshold_file)` | Applies the specified reviewed CSV/TSV. Either threshold method produces `<marker>_pos` columns and returns a summary. |
| `qxy.threshold(adata, threshold_file=threshold_file)` | Automatic-source interface used in older workflows. `qxy.apply_thresholds` is the same function. |
| `qxy.celltype_prompt(adata, context="…")` | Builds a prompt from the thresholded markers and saves `celltype/current_prompt.txt` by default. Returns the prompt text. |
| `qxy.load_celltype_logic(logic)` | Loads a YAML path or dictionary into a rule bundle. |
| `qxy.find_latest_celltype_yaml(celltype_dir)` | Returns the most recently modified `.yaml` or `.yml` path in the supplied directory. |
| `qxy.celltype(adata, logic)` | Applies ordered rules and returns assignment diagnostics. `qxy.apply_celltypes` is the same function. Defaults are `celltype_column="celltype"` and `unknown_label="Unknown"`. With no `logic` argument it selects the newest YAML in the active celltype folder. |

[Resolve classifier conflicts](03_running_workflow.md#threshold-tables-and-refinement) · [Interpret rule diagnostics](05_cell_typing.md#review-assignments)

## Cellular neighbourhoods

| Call | Result |
|---|---|
| `qxy.cn_knn(adata, k=12, cell_type_col="celltype", image_col="Image")` | Builds a local cell-type composition profile in `adata.obsm["cn_profile"]`. Neighbours are calculated separately for each image. |
| `qxy.cn_kmeans(adata, n_cn=12, random_state=0)` | Clusters profiles and writes categorical IDs in `adata.obs["cn"]`. `key=` changes the destination and `n_clusters=` is the legacy cluster-count argument. |
| `qxy.cn_name(adata)` | Replaces cluster IDs with descriptive labels and returns the label table. `compaction=` abbreviates long names. An explicit `output_dir=` is the directory for `cn_labels.csv`. |

## Plotting commands

| Call | Default output and useful controls |
|---|---|
| `qxy.plot_spatial(adata)` | PNG of cell centroids. `category_col="celltype"`, `sample_col=None` (prefer usable `Sample`, then `Image`), `combined=False`. Use `underlay_adata=` for the full dataset behind a subset, `include_missing_samples=True` to show unassigned sample labels, or `save_pdf=True` for a PDF. |
| `qxy.plot_cell_boundaries(adata)` | PNG of cell polygons, grouped by `Image`. Uses `cell_polygon_wkt`. `label_celltypes=` selects labels, `auto_figsize=True` scales the panel to the data extent. |
| `qxy.plot_annotation_polygons(adata)` | PNG of annotation boundaries reloaded from GeoJSON. Defaults include `fill=False` and a cell-density background. Pass `project_dir=` if the source has moved. |
| `qxy.plot_stacked_bar(adata)` | PDF and frequency tables. Defaults to `sample_col="Image"` and `denominator="all_cells"`. Use `denominator="plotted_cells"` to normalise over displayed categories, or `group_col=` for group means. |
| `qxy.plot_marker_distributions(adata)` | [Marker distribution overlays](06_plotting.md#marker-distributions) with thresholds and a CSV of positive counts and percentages. Set `sample_col="Sample"` or `"Image"`, choose `markers=` and `samples=`, and pass `project_dir=` to compare current QuPath gates. Use `threshold_file=` for image-specific gates. |
| `qxy.plot_marker_positivity_heatmap(adata)` | Fraction positive per category and marker, from 0 to 1. |
| `qxy.plot_marker_intensity_heatmap(adata)` | Category mean intensity, Z-scored across categories for each marker. `qxy.plot_marker_heatmap` is the older interface with a `values=` selector. |
| `qxy.plot_cn_heatmap(adata)` | Neighbourhood abundance. `normalize="sample"` gives fractions per sample, `"cn"` gives sample distribution within each neighbourhood, and `"both"` produces both matrices. |

Heatmaps save PDF and matrix CSV by default and also accept `save_png`, `save_svg` and `save_tiff`. Use `cluster_rows=False` or `cluster_cols=False` to retain order, `annotate=True` for values, and `row_strip=True` for category colours. Width options are `"single"` (90 mm), `"double"` (180 mm) and `"auto"` for heatmaps. For stacked bars the journal width is a minimum, with `bar_width_mm=15` per bar. [Figure formats and palettes](06_plotting.md#figure-options)

## Save and load

| Call | Result |
|---|---|
| `qxy.save(adata)` | Writes the current H5AD and returns its path. Use `path=` for an exact file or `output_dir=` for a run folder. |
| `qxy.load(path_or_output_dir)` | Opens an exact H5AD or the most recent matching H5AD in a specified run folder. |
| `qxy.load_latest(base_dir=".")` | Opens the latest discoverable timestamped run in that directory. Use `qxy.load` when choosing a specific analysis. |

[AnnData fields and output files](08_anndata_and_outputs.md) · [What to rerun after changes](11_what_to_rerun_after_changes.md)

## Single-call workflow

`qxy.workflow` combines import, annotations, optional metadata, exclusion filtering, thresholding, cell typing, reports and plots in one call. The wrapper uses 0.28 µm/pixel for GeoJSON. For a different calibration use `qxy.add_annotations` in the staged workflow. Defaults enable thresholding, removal of `ignore` regions, the dataset summary and plotting when typed cells are available.

```python
adata = qxy.workflow(
    project_dir,
    output_dir=run_dir,
    threshold_file=reviewed_table,
    celltype_logic=reviewed_yaml,
)
```

## CLI commands

| Command | Options |
|---|---|
| `qxycell check PROJECT_DIR` | `--count-rows`, `--threshold-file FILE`, `--out DIR` or `--output-dir DIR`. Prints PASS/FAIL and the report path. |
| `qxycell import-cells PROJECT_DIR` | `--out DIR` or `--output-dir DIR`. Prints the saved H5AD and run-folder paths. |

Run `qxycell --help` for the command list or `qxycell check --help` for command-specific help.
