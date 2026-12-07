# Running the staged QXYCell workflow

Start with the QuPath project folder containing your **cell measurement table** (CSV or TSV), **threshold classifier JSONs** and **annotation GeoJSONs**. For file formats and naming, see [Prepare QuPath data](02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell). If you already have a QXYCell `.h5ad`, [reload the saved object](08_anndata_and_outputs.md#load).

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

To update your local installation later, run `git pull` and `conda env update -f environment.yml --prune` from the repository folder.

## Optional Marimo notebook

To use Marimo, launch it from your analysis folder.

```shell
conda activate qxycell
marimo edit qxycell_workflow.py
```

## Core staged workflow

Run the stages below in the `qxycell` environment.

### 1. Import cell measurements

One measurement table can contain cells from several images. Set `project_dir` to the QuPath project folder. QXYCell searches that folder and its subfolders for measurement tables. Set `output_dir` to a new folder outside the project for each independent run.

The import saves the initial H5AD checkpoint with one row per cell, its centroid coordinates and its marker intensities.

```python
import qxycell as qxy

project_dir = "/path/to/qupath_project"
output_dir = "/path/to/analysis/run_1"
adata = qxy.import_cells(project_dir, output_dir=output_dir)
```

<a name="explicit-pixel-size"></a>

### 2. Assign cells to annotated regions

QXYCell uses cell centroids to assign sample, tissue and exclusion labels.

```python
qxy.add_annotations(adata, pixel_size_um=0.28)  # use your QuPath pixel size in µm
```

**Optional:** Remove cells in exclusion regions labelled with `ignore`.

```python
qxy.remove_cells(adata, remove_cells="ignore")
```

### 3. Apply marker thresholds

Run the call for the source you reviewed. Each produces per-marker positivity columns such as `CD3_pos`.

| Source | Call |
|---|---|
| QuPath single-measurement classifier JSONs | `qxy.threshold_from_classifiers(adata)` |
| A reviewed table, including a manually adjusted copy of classifier cutoffs | `qxy.threshold_from_table(adata, "/path/to/reviewed_thresholds.tsv")` |

A cell is positive at or above its cutoff. After thresholding, check the fraction positive for each marker:

```python
print(adata.obs.filter(regex="_pos$").mean())
```

To adjust cutoffs, see [Threshold tables and refinement](#threshold-tables-and-refinement).

### 4. Apply cell-type rules and review assignments

If you need to draft rules, `qxy.celltype_prompt(adata, context="your tissue and expected populations")` writes a prompt to `celltype/current_prompt.txt`. Have a domain expert check the YAML for marker names, exclusions and rule order before applying it. [Cell typing and diagnostics](05_cell_typing.md)

```python
summary = qxy.celltype(adata, "/path/to/celltype_logic.yaml")
print(adata.obs["celltype"].value_counts())
qxy.plot_spatial(adata, category_col="celltype", show=True)
```

<a name="checkpoints-and-active-output-folder"></a>
<a name="annotation-and-measurement-outputs"></a>

Cell typing updates the H5AD. The spatial plot writes a PNG under `plots/spatial_celltypes/`. Find the [checkpoint and exported tables](08_anndata_and_outputs.md#active-output-folder). Look up additional analyses in the [documentation index](README.md#analysis-tasks).

<a name="threshold-tables-and-refinement"></a>

### 5. Threshold tables and refinement

To adjust classifier cutoffs, copy `thresholds/classifier_thresholds.tsv` from the run folder before editing. Each classifier run replaces that file. For a blank table or competing classifiers, use `qxy.generate_threshold_table(project_dir, output_dir=output_dir)`.

Enter the reviewed cutoff for each image under its original QuPath image name. If classifiers disagree for a measurement, the generated table lists the candidates and leaves the affected values blank. Fill every image value on that row. Apply the reviewed CSV or TSV with `qxy.threshold_from_table(adata, reviewed_file)`, then repeat cell typing.

See [What to rerun after changes](11_what_to_rerun_after_changes.md) when revising an existing analysis.
