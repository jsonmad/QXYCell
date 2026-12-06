# QuPath quick start for QXYCell

<a name="1-export-from-qupath"></a>
<a name="checklist"></a>

Prepare three exports in your QuPath project folder. The [preparation guide](02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell) lists their filenames and formats.

| Task | Current instructions |
|---|---|
| Export the cell measurement table (CSV or TSV) | [Export cell IDs, centroid coordinates and marker intensities](02_qupath_preparation.md#4-export-measurements) |
| Save the threshold classifier JSONs | [Create one single-measurement classifier per marker](02_qupath_preparation.md#threshold-classifiers) |
| Export the annotation GeoJSONs | [Save sample, tissue-region and exclusion polygons for each image](02_qupath_preparation.md#5-export-annotations-and-import) |

For cell-outline plots, also [export cell boundaries](02_qupath_preparation.md#cell-boundary-geojson). If cutoffs vary by image, see [threshold tables and refinement](02_qupath_preparation.md#threshold-tables-and-refinement).

[Run the staged workflow](04_running_workflow.md#core-staged-workflow) to import the cells, assign regions, apply thresholds and review cell types.
