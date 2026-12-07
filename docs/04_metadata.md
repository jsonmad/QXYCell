# Sample metadata

QXYCell can attach sample-level experimental metadata to every matching cell in
an AnnData object. Typical fields include treatment group, patient or animal
identifier, time point, tissue site, batch, and outcome. Metadata import does
not change marker measurements, annotations, thresholds, or cell types.

## Prepare the metadata table

Use a CSV or TSV with one row per sample and one column containing the sample
identifier. The remaining columns contain values to add to `adata.obs`.

```text
sample	image	group	timepoint	batch
Sample_A	slide01.ome.tif	control	baseline	1
Sample_B	slide01.ome.tif	treated	day_7	1
Sample_C	slide02.ome.tif	treated	day_14	2
```

The matching column must contain unique values. Matching is case-sensitive after surrounding
whitespace is removed. Choose an AnnData identifier column whose values refer
to the same units as the metadata rows:

- `Image` for one metadata row per QuPath image.
- `Sample` for one metadata row per specimen when several specimens share an image. Use the full sample annotation label as the key. [Multiple samples in one image](02_qupath_preparation.md#multiple-samples-in-one-image)
- `CoreID` for one metadata row per imported TMA core. Import creates the categorical identifier from QuPath’s exact `TMA Core` measurement column. Cells with an empty or unassigned core have a missing ID. Use `adata.obs["CoreID"].value_counts(dropna=False)` to see both assigned and missing cells. For the export step, see [TMA core identity](02_qupath_preparation.md#tma-core-identity).

Inspect the available identifiers before importing metadata:

```python
adata.obs["Sample"].value_counts(dropna=False)
```

## Add metadata

Specify both matching columns explicitly when their names differ:

```python
summary = qxy.add_metadata(
    adata,
    "sample_metadata.tsv",
    sample_col="Sample",
    metadata_sample_col="sample",
)
```

`sample_col` identifies the key in `adata.obs`, while
`metadata_sample_col` identifies the corresponding key in the CSV or TSV.
When `metadata_sample_col` is omitted, QXYCell uses a table column matching
`sample_col`, or otherwise the first table column. Explicit names are
recommended because they make the match unambiguous.

The imported values are broadcast to every cell with the matching sample
identifier:

```python
adata.obs[["Sample", "image", "group", "timepoint", "batch"]].head()
```

Use `columns=["group", "timepoint"]` to select fields or `prefix="clinical_"` to avoid a name collision. Existing fields require explicit `overwrite=True` to replace them.

## Review matching results

Check how many identifiers matched, which are missing from the table and which table rows went unused:

```python
print(summary["n_matched_samples"], summary["missing_in_metadata"], summary["unused_metadata"])
```

Unmatched cells receive missing values in the imported columns. Duplicate keys
in the metadata table raise an error because QXYCell cannot determine which
row should be used.

## Outputs and saving

The matching summary is stored in
`adata.uns["qxycell_sample_metadata"]`. QXYCell also writes:

```text
tables/sample_metadata_summary.tsv
tables/sample_metadata_applied.tsv
```

The first table records matching results. The second preserves the metadata
table that was applied. Save the AnnData checkpoint after reviewing the match:

```python
qxy.save(adata)
```

## Shorten image names

Optionally run `qxy.simple_image_names(adata)` for shorter display labels. If your metadata uses full image names, join on `Image_original`. See [image naming behaviour](10_function_reference.md#annotations-and-metadata).
