# Running the staged QXYCell workflow

Start with the QuPath project folder containing your **cell measurement table** (CSV or TSV), **threshold classifier JSONs** and **annotation GeoJSONs**. For file formats and naming, see [Prepare QuPath data](02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell). If you already have a QXYCell `.h5ad`, [reload the saved object](09_anndata_and_outputs.md#load).

## Install locally

From a terminal with Git and Conda available, create the QXYCell environment. The package requires Python 3.10 or newer.

```shell
git clone https://github.com/jsonmad/QXYCell.git
cd QXYCell
conda env create -f environment.yml
conda activate qxycell
python -c "import qxycell; print('QXYCell import OK')"
qxycell --help
```

Run the workflow in your usual Python editor, notebook or terminal. In an editor, select the `qxycell` interpreter. In a notebook, select a kernel that uses that environment. To run a script from the activated terminal, use `python your_script.py`.

To update your local installation later, run `git pull` and `conda env update -f environment.yml --prune` from the repository folder.

## Core staged workflow

Run the code blocks in order in the same Python session.

**Import the measurements.** One measurement table can contain cells from several images. Set `project_dir` to the QuPath project folder. QXYCell searches that folder and its subfolders for measurement tables. Set `output_dir` to a new folder outside the project for each independent run.

The import saves the initial H5AD checkpoint with one row per cell, its centroid coordinates and its marker intensities.

```python
import qxycell as qxy

project_dir = "/path/to/qupath_project"
output_dir = "/path/to/analysis/run_1"
adata = qxy.import_cells(project_dir, output_dir=output_dir)
```

<a name="explicit-pixel-size"></a>

**Assign cells to annotated regions.** QXYCell uses each cell’s centroid to identify which sample, tissue-region and exclusion polygons contain it. Supply the square-pixel size verified in QuPath. The same call also imports cell outlines if you exported a separate cell-boundary GeoJSON. Check [sample assignments](02_qupath_preparation.md#multiple-samples-in-one-image) and [tissue-region and exclusion labels](02_qupath_preparation.md#tissue-regions-and-exclusions).

```python
qxy.add_annotations(adata, pixel_size_um=0.28)  # replace with your calibration
# Optional for exclusion regions named with "ignore"
# qxy.remove_cells(adata, remove_cells="ignore")
```

**Choose the final threshold source.** Run the call for the source you reviewed. Each produces per-marker positivity columns such as `CD3_pos`.

| Source | Call |
|---|---|
| QuPath single-measurement classifier JSONs | `qxy.threshold_from_classifiers(adata)` |
| A reviewed table, including a manually adjusted copy of classifier cutoffs | `qxy.threshold_from_table(adata, "/path/to/reviewed_thresholds.tsv")` |

A cell is positive at or above its cutoff. After thresholding, check the fraction positive for each marker:

```python
print(adata.obs.filter(regex="_pos$").mean())
```

To adjust cutoffs, see [Threshold tables and refinement](#threshold-tables-and-refinement).

**Apply reviewed cell-type rules.** If you need to draft rules, `qxy.celltype_prompt(adata, context="your tissue and expected populations")` writes a prompt to `celltype/current_prompt.txt`. Have a domain expert check the YAML for marker names, exclusions and rule order before applying it. [Cell typing and diagnostics](06_cell_typing.md)

```python
summary = qxy.celltype(adata, "/path/to/celltype_logic.yaml")
print(adata.obs["celltype"].value_counts())
qxy.plot_spatial(adata, category_col="celltype", show=True)
```

<a name="checkpoints-and-active-output-folder"></a>
<a name="annotation-and-measurement-outputs"></a>

Cell typing updates the H5AD. The spatial plot writes a PNG under `plots/spatial_celltypes/`. Find the [checkpoint and exported tables](09_anndata_and_outputs.md#active-output-folder). Look up additional analyses in the [documentation index](README.md#analysis-tasks).

## Threshold tables and refinement

To adjust classifier cutoffs, copy `thresholds/classifier_thresholds.tsv` from the run folder before editing. Each classifier run replaces that file. For a blank table or competing classifiers, use `qxy.generate_threshold_table(project_dir, output_dir=output_dir)`.

Enter the reviewed cutoff for each image under its original QuPath image name. If classifiers disagree for a measurement, the generated table lists the candidates and leaves the affected values blank. Fill every image value on that row. Apply the reviewed CSV or TSV with `qxy.threshold_from_table(adata, reviewed_file)`, then repeat cell typing.

## What to rerun after changes

For a full rebuild, use a fresh output folder so earlier reports and figures remain associated with the run that produced them.

| What changed? | Where to restart | What to regenerate |
|---|---|---|
| Cell segmentation, measurements or object IDs | Re-export measurements and any matching cell boundaries, then run `qxy.import_cells`. | Reapply the spatial data, exclusions, thresholds, metadata and rules used in the original analysis. |
| Annotation or cell-boundary GeoJSON, or pixel calibration | Run `qxy.add_annotations(adata, pixel_size_um=...)` with the verified value. | Refresh dependent thresholds, cell types and analyses. If the object has already been filtered and membership of an exclusion region may change, use the next row. |
| An exclusion polygon changed after cells were removed | **Reimport the full measurement table**, add the updated annotations, then repeat `qxy.remove_cells` with the exclusion label. | Reapply thresholds and rules to the rebuilt cell set. Rebuild metadata joins, neighbourhoods and plots used downstream. A filtered H5AD alone cannot restore excluded rows. |
| Classifier JSON or a reviewed threshold table | Rerun `qxy.threshold_from_classifiers` or `qxy.threshold_from_table` for the chosen source. | Review the available markers and rules, reapply cell typing and regenerate dependent results. Copy the generated classifier TSV before editing it. [Threshold refinement](04_running_workflow.md#threshold-tables-and-refinement) |
| Context used to draft rules | Rerun `qxy.celltype_prompt`. It replaces `celltype/current_prompt.txt`. | Review the existing YAML against the revised prompt. Reapply the reviewed rules. |
| Cell-type YAML | Run `qxy.celltype(adata, reviewed_yaml)`. | Check assignment counts and rule diagnostics. Recalculate neighbourhoods or figures that depend on those labels. |
| Plot layout, palette or format | Rerun the plotting call. | The call writes new figure files. |

## Optional Marimo notebook

If you prefer Marimo, open a terminal in your analysis folder and start a notebook with these commands.

```shell
conda activate qxycell
marimo edit qxycell_workflow.py
```

Run each Python block in its own notebook cell. Save the notebook and use the same command to reopen it later. Press **Ctrl+C** in the terminal to stop Marimo. If the `marimo` command is unavailable, use `python -m marimo edit qxycell_workflow.py` from the activated environment.
