# Running the staged QXYCell workflow

Use this workflow on a QuPath project folder containing an exported cell measurement table. If you already have a QXYCell `.h5ad`, [reload the saved object](09_anndata_and_outputs.md#load).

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

To update your own installation later, run `git pull` and `conda env update -f environment.yml --prune` from the repository folder. To start a notebook, switch to your analysis folder and run `marimo edit`.

## Start Marimo on the OVD

In a PowerShell tab in Windows Terminal, activate the shared environment and switch to your own analysis folder. Replace the example path with yours.

```powershell
conda activate qxycell
cd "Z:\path\to\analysis"
marimo edit
```

Save the notebook as a Python file. To reopen it later, use `marimo edit qxycell_workflow.py` with your filename. If the launch command is unavailable, use `python -m marimo edit`. To check the active interpreter, run `import sys` and `print(sys.executable)` in the notebook. The shared installation normally uses `C:\CondaCommon\envs\qxycell\python.exe`. Stop Marimo with **Ctrl+C** in PowerShell.

## Core staged workflow

Run the blocks in order in the same Python session. See the [required measurement fields and optional exports](02_qupath_preparation.md#how-to-prepare-qupath-exports-for-qxycell).

**Import the measurements.** One measurement table can contain cells from several images. Set `project_dir` to the QuPath project folder. QXYCell searches that folder and its subfolders for measurement tables. Set `output_dir` to a new folder outside the project for each independent run.

The import creates the AnnData object and saves the initial H5AD checkpoint. Its centroids are sufficient for a spatial point plot.

```python
import qxycell as qxy

project_dir = "/path/to/qupath_project"
output_dir = "/path/to/analysis/run_1"
adata = qxy.import_cells(project_dir, output_dir=output_dir)
```

<a name="explicit-pixel-size"></a>

**Import annotations or cell boundaries if you exported GeoJSON.** Supply the square-pixel size verified in QuPath. For slides containing several specimens, follow [Multiple samples in one image](02_qupath_preparation.md#multiple-samples-in-one-image) to check the sample assignments. For [tissue regions and exclusions](02_qupath_preparation.md#tissue-regions-and-exclusions), use the region labels from QuPath.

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

See [how to generate or refine a threshold table](02_qupath_preparation.md#threshold-tables-and-refinement).

**Apply reviewed cell-type rules.** If you need to draft rules, `qxy.celltype_prompt(adata, context="your tissue and expected populations")` writes a prompt to `celltype/current_prompt.txt`. Have a domain expert check the YAML for marker names, exclusions and rule order before applying it. [Cell typing and diagnostics](06_cell_typing.md)

```python
summary = qxy.celltype(adata, "/path/to/celltype_logic.yaml")
print(adata.obs["celltype"].value_counts())
qxy.plot_spatial(adata, category_col="celltype", show=True)
```

<a name="checkpoints-and-active-output-folder"></a>
<a name="annotation-and-measurement-outputs"></a>

Cell typing updates the H5AD. The spatial plot writes a PNG under `plots/spatial_celltypes/`. Find the [checkpoint and exported tables](09_anndata_and_outputs.md#active-output-folder). Look up additional analyses in the [documentation index](README.md#analysis-tasks).

## What to rerun after changes

Use the [rerun table](09_anndata_and_outputs.md#what-to-rerun-after-changes) for changes to measurements, exclusion polygons, thresholds or YAML.

## Optional single-call workflow

For a run with inputs already reviewed, see [`qxy.workflow` and its defaults](11_function_reference.md#single-call-workflow).
