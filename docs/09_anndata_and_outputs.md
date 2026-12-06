# AnnData structure and outputs

The H5AD is the saved analysis. It contains cell measurements, coordinates, labels and provenance. Changing a source file on disk takes effect when you rerun the corresponding QXYCell operation.

## Load

```python
import qxycell as qxy

adata = qxy.load("/path/to/analysis/run_1")  # or pass the exact .h5ad path
print(adata.shape)
print(adata.uns["qxycell"]["h5ad_path"])
```

For the most recently modified timestamped run under a known directory, use `qxy.load_latest("/path/to/analysis")`.

**If you moved the analysis to another drive**, check `adata.uns["qxycell"]["output_dir"]` before writing results. Loading records the H5AD you opened, but the stored output folder can still refer to the original drive. For example, pass `output_dir="/new/run_1/cn"` to `qxy.cn_name` to write its label table there. For GeoJSON-based plots, pass the current QuPath folder as `project_dir`.

## What to rerun after changes

For a full rebuild, use a fresh output folder so earlier reports and figures remain associated with the run that produced them.

| What changed? | Where to restart | What to regenerate |
|---|---|---|
| Cell segmentation, measurements or object IDs | Re-export measurements and any matching cell boundaries, then run `qxy.import_cells`. | Reapply the spatial data, exclusions, thresholds, metadata and rules used in the original analysis. |
| Annotation or cell-boundary GeoJSON, or pixel calibration | Run `qxy.add_annotations(adata, pixel_size_um=...)` with the verified value. | Refresh dependent thresholds, cell types and analyses. If the object has already been filtered and membership of an exclusion region may change, use the next row. |
| An exclusion polygon changed after cells were removed | **Reimport the full measurement table**, add the updated annotations, then repeat `qxy.remove_cells` with the exclusion label. | Reapply thresholds and rules to the rebuilt cell set. Rebuild metadata joins, neighbourhoods and plots used downstream. A filtered H5AD alone cannot restore excluded rows. |
| Classifier JSON or a reviewed threshold table | Rerun `qxy.threshold_from_classifiers` or `qxy.threshold_from_table` for the chosen source. | Review the available markers and rules, reapply cell typing and regenerate dependent results. Copy the generated classifier TSV before editing it. [Threshold refinement](02_qupath_preparation.md#threshold-tables-and-refinement) |
| Context used to draft rules | Rerun `qxy.celltype_prompt`. It replaces `celltype/current_prompt.txt`. | Review the existing YAML against the revised prompt. Reapply the reviewed rules. |
| Cell-type YAML | Run `qxy.celltype(adata, reviewed_yaml)`. | Check assignment counts and rule diagnostics. Recalculate neighbourhoods or figures that depend on those labels. |
| Plot layout, palette or format | Rerun the plotting call. | The call writes new figure files. |

## Save

Import, annotation import, thresholding, prompt generation and cell typing checkpoint the H5AD and refresh `tables/cells_obs.csv` and `tables/markers_var.csv`. Exclusion filtering changes the in-memory cell set. Save explicitly if you stop after filtering. Also save after metadata joins or neighbourhood analysis to retain those changes.

```python
qxy.save(adata)  # update the active H5AD
```

Use `qxy.save(adata, output_dir="/path/to/another_run")` to write the H5AD for a separate run, or `qxy.save(adata, path="/path/to/copy.h5ad")` for an exact filename. A manual save writes the H5AD. Flat tables reflect the stage that last exported them.

## AnnData layout

| Location | What it contains |
|---|---|
| `adata.X` and `adata.var` | Cells × imported marker measurements and their names, source measurement columns and threshold metadata. |
| `adata.obs["Image"]`, `["Object ID"]`, `["Xµm"]`, `["Yµm"]` | Image, QuPath object ID and centroid coordinates. `quxy_source_file` and `quxy_source_row` identify the source record. `quxy_cell_id` combines the image and object ID. |
| `adata.obsm["spatial"]` | Numeric centroid coordinates in µm, in X/Y order. |
| `adata.obs["Sample"]`, `["annotation__<label>"]`, `["cell_polygon_wkt"]` | Sample label, region membership or cell outline when their respective GeoJSON inputs were imported. |
| `adata.obs["TMA Core"]` and `["CoreID"]` | Original core label and its categorical identifier when the measurement export includes `TMA Core`. |
| `adata.obs["<marker>_pos"]` and `["celltype"]` | Binary positivity calls (0/1) and the assigned cell type. Sample metadata and optional YAML features are also stored in `obs`. |
| `adata.obsm["cn_profile"]` and `adata.obs["cn"]` | Local cell-type fractions and cluster IDs or descriptive neighbourhood names. |

## Provenance and summaries

| Entry in `adata.uns` | What to look for |
|---|---|
| `qxycell` | Project and output paths, stage records in `stages`, threshold source and saved prompt path. |
| `qxycell_thresholding`, `qxycell_celltyping` | Applied threshold definitions or sources, rule diagnostics, unknown counts and output locations. |
| `qxycell_annotation_labels`, `qxycell_sample_annotations`, `qxycell_core_ids_from_measurements` | Assignment information for regions, samples and TMA cores. |
| `qxycell_sample_metadata`, `qxycell_dataset_summary` | Metadata matching results and generated report paths. |
| `cn` | Neighbourhood parameters, cell types and the original ID-to-name mapping in `label_map`. |

## Active output folder

With default settings, `qxy.import_cells(project_dir)` creates `<project-name>_run_YYMMDD_HHMM` beside the project. The standard checkpoint is `h5ad/qxycell.h5ad` inside that folder. `qxy.check` writes its reports to a separate `<project-name>_check_YYMMDD_HHMM` folder.

## CSV and TSV review files

| Run-relative path | Created for |
|---|---|
| `tables/cells_obs.csv`, `tables/markers_var.csv` | Per-cell and per-marker checkpoint exports. |
| `tables/annotation_assignments.csv`, `tables/annotation_conflicts.csv` | Region assignment counts. The current importer writes an empty conflicts CSV even when same-label polygons overlap. |
| `thresholds/classifier_thresholds.tsv`, `tables/thresholding_summary.csv` | Values applied from classifier JSON and the thresholding audit, respectively. |
| `celltype/current_prompt.txt`, `celltype/celltype_rules_summary_<yaml-name>.tsv`, `tables/celltype_counts.csv` | Drafting prompt, per-rule diagnostics and counts by cell type. |
| `cn/cn_labels.csv` | Cluster names and composition from neighbourhood naming. |
| `plots/` | Figures and, for functions such as heatmaps, the underlying tables. |

## Dataset summary

`qxy.dataset_summary(adata, sample_col="Image")` writes `dataset_summary/dataset_summary.html` and descriptive TSVs for available markers, cell types, annotations and groups. Use `sample_col="Sample"` for annotated samples. Save the object after generating the report if you want its paths recorded in the H5AD.
