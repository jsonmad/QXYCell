# Prepare QuPath data for QXYCell

**Applies to:** QuPath 0.7.0 and QXYCell 0.1

## How to prepare QuPath exports for QXYCell

Prepare these three QuPath exports in the project folder. Each answers a different question about the same cells.

| QuPath export | What it tells QXYCell | How to save it |
|---|---|---|
| Cell measurement table (CSV or TSV) | Where each cell is and how much signal was measured for each marker | [Export measurements](#4-export-measurements) as `measurements.tsv` or `measurements.csv`. QXYCell also recognises filenames containing `measurement` and the names `detections.csv` and `detections.tsv`. |
| Threshold classifier JSONs | Which marker intensity counts as positive | [Save a single-measurement classifier](#threshold-classifiers) for each marker you want to threshold, for example `CD3.json`. |
| Annotation GeoJSONs | Which sample, tissue region or exclusion area contains each cell’s centroid | [Export the annotations](#5-export-annotations-and-import) for each image together in one file, for example `slide01.geojson` for `slide01.ome.tif`. |

**Minimum for the initial cell import.** `qxy.import_cells` can create the base AnnData object from the measurement table alone. Include `Image`, `Object ID`, `Centroid X µm`, `Centroid Y µm` and at least one marker intensity column with `mean` or `median` in its name. The annotation and thresholding stages then add region membership and marker positivity.

If you maintain cutoffs per image, a [reviewed threshold table](#threshold-tables-and-refinement) can supply the cutoffs in place of classifier JSONs. For cell-outline plots, export a separate [cell-boundary GeoJSON](#cell-boundary-geojson) in addition to the annotations.

## Standard route

### 1. Verify image

Open each project image in QuPath. Confirm the fluorescence series, check each channel name against your panel, and inspect channel alignment.

For batch analysis, the channel name for each marker must match exactly across all images, including spelling, capitalisation, spacing and punctuation. Correct any differences in QuPath before measuring cells.

### 2. Create annotations

#### Multiple samples in one image

All specimens in the same image share the QuPath `Image` value. Use sample annotations to record which specimen each cell belongs to.

1. Draw a polygon around each specimen and set its **Name** to `Sample_<specimen ID>`, for example `Sample_P017`. Give each distinct specimen a unique label across the project. If a specimen has separate fragments, draw a polygon around each fragment and reuse that specimen’s label.
2. Leave these named polygons unclassified. QXYCell looks for `sample` in both the name and the classification, ignoring case. Adding the class `Sample` to a named sample polygon introduces an extra sample label for the same area.
3. Save the image data and export all annotations for the image together in one GeoJSON file. For example, save the annotations for `slide01.ome.tif` as `slide01.geojson`. Import them with `qxy.add_annotations` using the image’s verified pixel size. [GeoJSON export instructions](#5-export-annotations-and-import)

QXYCell assigns `adata.obs["Sample"]` from the location of each cell’s centroid.

| Where the cell centroid falls | `Sample` value |
|---|---|
| Within a single distinct sample label | The full specimen label, for example `Sample_P017` |
| Outside all sample polygons | Missing (`NaN`). The cell stays in the dataset. |
| Within polygons with different sample labels | `Ambiguous`. Correct the overlap in QuPath and re-export. Conflicts can interrupt checkpoint saving. |

After import, check the cell counts by image and sample. Include cells with a missing sample label so you can see how many fell outside the polygons.

```python
print(adata.obs.groupby(["Image", "Sample"], observed=True, dropna=False).size())
```

For specimen metadata, use one row per specimen and join on `Sample` using the full annotation label. [Sample metadata guide](05_metadata.md#add-metadata)

<a name="annotation-behavior"></a>

#### Tissue regions and exclusions

Give tissue regions labels such as `Tumour` or `Stroma`. A cell inside both `Sample_A` and `Tumour` keeps its sample ID and receives `True` in `adata.obs["annotation__Tumour"]`. Regions with different labels can overlap. Multiple polygons with the same region label produce one boolean membership flag per cell.

For artefacts, use a common string in the labels, such as `Ignore_fold` and `Ignore_edge`. After importing the annotations, run `qxy.remove_cells(adata, remove_cells="ignore")` to exclude cells in those regions. If an exclusion changes after filtering, follow the [rerun table](09_anndata_and_outputs.md#what-to-rerun-after-changes).

For a TMA, create and label the grid **before cell detection**. QXYCell derives `CoreID` from QuPath’s `TMA Core` measurement column. [TMA core identity](#tma-core-identity)

### 3. Segment and review cells

Run your established segmentation workflow on the required analysis regions.
InstanSeg is supported but not required; QXYCell needs QuPath cell objects,
measurements, and stable Object IDs.

For InstanSeg, open **Extensions > InstanSeg**, test an appropriate fluorescence
model and input channels on a representative region, enable **Make
measurements**, and inspect boundaries across dim, bright, crowded, sparse,
edge, and artefact regions before running the accepted settings at full scale.

Open **Measure > Show detection measurements** and confirm cells include:

- `Object ID`
- `Centroid X µm`
- `Centroid Y µm`
- intended cell, cytoplasm, or nucleus marker measurements
- `TMA Core` when TMA identity is required

QXYCell imports marker columns whose names contain `mean` or `median`
(case-insensitive). A successful segmentation run is not evidence that the
boundaries are biologically appropriate; review remains required.

### 4. Export measurements

1. Save the QuPath image data.
2. Choose **Measure > Export measurements**.
3. Select the required project images and set **Export type** to cells.
4. Export all columns unless a reduced selection has been checked against the
   required fields and marker measurements.
5. Save `measurements.csv` or `measurements.tsv` below the project folder,
   for example in `qxycell_input/`.

QXYCell also recognises the older encoded coordinate headers `Centroid X ¬µm` and `Centroid Y ¬µm`.

For a TMA, retain the exact `TMA Core` column. Do not resave large tables in spreadsheet software: it can alter
headers, identifiers, or row counts.

### 5. Export annotations and import

For each annotated image:

1. Select annotation objects only.
2. Choose **File > Object data… > Export as GeoJSON** (or, in some QuPath 0.7
   installations, **File > Export objects as GeoJSON**).
3. Export a GeoJSON `FeatureCollection` without measurements and save it under
   the project folder.
4. Name the file using the image stem, removing only `.ome` and the image
   extension.

| Measurement `Image` value | Annotation filename |
|---|---|
| `slide01.ome.tif` | `slide01.geojson` |
| `region_A.ome.tiff` | `region_A.geojson` |
| `sample-3.tif` | `sample-3.geojson` |

`slide01-annotations.geojson` does not match `slide01.ome.tif`. QXYCell uses
this stem match to assign annotation geometry to the correct cell rows.

During the [staged workflow](04_running_workflow.md#core-staged-workflow), import the GeoJSON using the verified pixel calibration and check its alignment with the cell centroids.

<a name="threshold-classifiers"></a>

### 6. Save threshold classifier JSONs

1. Choose **Classify > Object classification > Create single measurement classifier**.
2. Filter to cells and select the mean or median measurement for the marker.
3. Set the cutoff and the classes below and above it. Use live preview to check the classification across representative images and tissue regions.
4. Save the classifier under a unique marker name in the project, for example `CD3.json`. Repeat for each marker you want to threshold.

QXYCell reads simple single-measurement classifiers. It reports composite or malformed classifiers during checking. To adjust a cutoff for individual images, follow [Threshold tables and refinement](#threshold-tables-and-refinement).

<a name="calibration-annotations-and-thresholds"></a>

## Calibration and thresholds

### Pixel calibration

In QuPath's **Image** tab, check that pixel width and height are equal. QuPath
centroids are already in µm, but GeoJSON uses full-resolution pixels. QXYCell
uses `0.28` µm/pixel by default; supply the verified value only when it differs:

```python
qxy.add_annotations(adata, pixel_size_um=0.325)
```

Do not average unequal pixel dimensions.

### Threshold tables and refinement

A cell is positive when its measured intensity is greater than or equal to the cutoff. Choose the final source for the positivity calls.

| Starting point | Action |
|---|---|
| Reviewed QuPath classifiers | Run `qxy.threshold_from_classifiers(adata)`. It writes the applied values to `thresholds/classifier_thresholds.tsv` in the run folder. |
| Classifier values that need adjustment | **Copy** that TSV to a new filename before editing. Each classifier run replaces the generated file. Apply the reviewed copy with `qxy.threshold_from_table(adata, reviewed_file)`. |
| A blank table or competing classifiers | Run `qxy.generate_threshold_table(project_dir, output_dir=output_dir)`. It returns a timestamped TSV. Review each marker and enter a numeric value for each image, then apply that file with `qxy.threshold_from_table`. |
| An existing reviewed CSV or TSV | Pass its path directly to `qxy.threshold_from_table`. Per-image headers match the QuPath image names. When `Image` has been shortened, the default matching uses `Image_original`. |

Different thresholds for the same measurement and image scope are a classifier conflict. The check report lists the candidates in `tables/classifier_conflicts.csv`. A generated table preserves the candidate names, sources and thresholds and leaves the affected image values blank. Direct classifier thresholding rejects the conflict. Fill all image values on a conflict-marked row before applying the reviewed table. Measurement import can proceed while thresholds are under review.

<a name="optional-assets"></a>

## TMA cores and cell outlines

### TMA core identity

Create and label the QuPath TMA grid before detection. In **Measure > Export
measurements**, export cells and retain the exact `TMA Core` field.
`qxy.import_cells()` preserves it and creates categorical `CoreID`; without it,
QXYCell does not infer core identity. See QuPath's
[TMA grid commands](https://qupath.readthedocs.io/en/stable/docs/reference/commands.html#tma).

### Cell-boundary GeoJSON

Cell GeoJSON is optional, but required for `cell_polygon_wkt` and cell-boundary
plots. For each image:

1. Choose **Objects > Select > Select detections > Select cells**.
2. Choose the GeoJSON export command and export a `FeatureCollection` without
   measurements.
3. Preserve QuPath Object IDs and save as `<image-stem>-cells.geojson`, for
   example `qxycell_input/cells/slide01-cells.geojson`.

QXYCell distinguishes the two exports through QuPath's GeoJSON `objectType`:
`annotation` features are assigned by their matching image-stem filename,
while `cell` features are matched to measurements by Object ID. Do not
regenerate Object IDs between the measurement and cell-GeoJSON exports. For
large images, export one image at a time and sanity-check the feature count.

## Suggested input layout

```text
qupath_project/
|-- project.qpproj
|-- data/
|-- classifiers/
|   `-- object_classifiers/
|       |-- CD3.json
|       `-- PanCK.json
`-- qxycell_input/
    |-- measurements.tsv
    |-- annotations/
    |   `-- slide01.geojson
    `-- cells/
        `-- slide01-cells.geojson
```

Source OME-TIFFs can remain outside the project when project links are valid;
the exported inputs above must remain inside it.

## Troubleshooting

| Symptom | Recovery |
|---|---|
| No measurement file is found | Rename it to include `measurement`, or use `detections.csv` / `detections.tsv`. |
| Required columns are missing | Re-export cells with `Image`, `Object ID`, `Centroid X µm`, and `Centroid Y µm`; do not edit headers. |
| Annotations are found but not assigned | Match each GeoJSON filename stem to `Image`. |
| Saving annotations fails at `sample_assignment/conflict_examples` | Check for cells inside overlapping regions with different sample labels. Correct the boundaries in QuPath, export again and rebuild from measurements in a fresh output folder. |
| Cell polygons are missing | Export cell objects rather than annotations and preserve the matching Object IDs. |

## Final checklist

- [ ] Intended image series and channels verified. For batch analysis, channel names match exactly across images.
- [ ] Segmentation reviewed across representative regions.
- [ ] Measurement export contains every required column and, for TMA, `TMA Core`.
- [ ] Threshold classifier JSONs contain the reviewed cutoff for each marker. If using the table route, check the reviewed cutoffs for each image.
- [ ] Annotation GeoJSONs contain the intended samples, regions and exclusions. Each filename matches its image stem.
- [ ] Cell GeoJSON is named `<image-stem>-cells.geojson` and retains the
  measurement-export Object IDs, when used.
- [ ] Check the annotation overlay against the cell centroids after import.

## Official references

- [QuPath 0.7.0 releases](https://github.com/qupath/qupath/releases)
- [QuPath projects](https://qupath.readthedocs.io/en/stable/docs/tutorials/projects.html)
- [QuPath image concepts and pixel calibration](https://qupath.readthedocs.io/en/stable/docs/concepts/images.html)
- [QuPath InstanSeg workflow](https://qupath.readthedocs.io/en/stable/docs/deep/instanseg.html)
- [QuPath measurement export](https://qupath.readthedocs.io/en/stable/docs/tutorials/exporting_measurements.html)
- [QuPath GeoJSON export](https://qupath.readthedocs.io/en/stable/docs/advanced/exporting_annotations.html)
- [QuPath 0.7.0 command reference](https://qupath.readthedocs.io/en/stable/docs/reference/commands.html)
