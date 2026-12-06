# Examples of inspecting QXYCell results

These checks use `adata` from the stage named in each section. The [Python and CLI reference](11_function_reference.md) lists the available functions and options.

## After measurement import

```python
print(adata.shape)
print(adata.var_names.tolist())
print(adata.obs[["Image", "Object ID", "Xµm", "Yµm"]].head())
```

Shape is cells × measurements. A table with two cells and one mean intensity column gives `(2, 1)`. To find the checkpoint for this import, read `adata.uns["qxycell"]["h5ad_path"]`.

## After thresholding

```python
positive = adata.obs.filter(regex="_pos$")
print(positive.sum())
print(positive.mean())
```

The sum is the number of positive cells per marker and the mean is their fraction. For example, intensities of 40 and 50 with a cutoff of 50 give one positive cell and a fraction of 0.5. QXYCell includes measurements equal to the cutoff. [Threshold table preparation](02_qupath_preparation.md#threshold-tables-and-refinement)

## After cell typing

```python
print(adata.obs["celltype"].value_counts(dropna=False))
diagnostics = adata.uns["qxycell_celltyping"]
print(diagnostics["unknown_count"])
print(diagnostics["zero_assigned_rules"])
```

An empty `zero_assigned_rules` list means every rule assigned at least one cell. If a rule assigned none, the rule-summary TSV shows whether cells matched it but were claimed by an earlier rule. [Review assignments](06_cell_typing.md#review-assignments)

## After neighbourhood naming

```python
print(adata.obs["cn"].value_counts())
print(adata.uns["cn"]["label_map"])
```

The counts use the current neighbourhood names. The mapping relates the original cluster IDs to those names. [Neighbourhood outputs and saving](08_cellular_neighbourhoods.md#outputs-and-saving)
