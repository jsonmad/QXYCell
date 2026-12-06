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

## Use QXYCell on the OVD

Open your analysis folder in the Python tool you normally use. For example, in VS Code select `C:\CondaCommon\envs\qxycell\python.exe` as the interpreter. In Jupyter, select a kernel that uses the same environment. To check which Python your session is running, use the following.

```python
import sys
print(sys.executable)
```

If you work in a terminal, open PowerShell and change to your analysis folder. Replace the example path with yours.

```powershell
conda activate qxycell
cd "Z:\path\to\analysis"
python
```

## Core staged workflow

Run the blocks in order in the same Python session.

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

<a name="start-marimo-on-the-ovd"></a>

## Optional Marimo notebook on the OVD

If you prefer Marimo, run these commands in PowerShell to open a notebook in your analysis folder.

```powershell
conda activate qxycell
cd "Z:\path\to\analysis"
marimo edit qxycell_workflow.py
```

Run each workflow block in a notebook cell. Save the notebook and use the same command to reopen it later. Stop Marimo with **Ctrl+C** in PowerShell. If the `marimo` command is unavailable, use `python -m marimo edit qxycell_workflow.py`.
