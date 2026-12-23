# FigB — PCA panels from expression matrices

This folder rebuilds the three requested FigB PCA panels directly from the processed expression matrices and sample manifests:

1. Mouse tissue (Lung/RV), Batch 1 and Batch 2;
2. Rat pulmonary artery (PA), Batch 1 and Batch 2;
3. Rat right ventricle (RV), Batch 1 and Batch 2.

No precomputed PCA coordinate table is read by `make_FigB_PCA_panels.R`.

## Code

```text
make_FigB_PCA_panels.R
fix_pdf_size.py
```

## Input files

```text
input/mouse_tdr_type_counts.csv
input/q3_sample_manifest.csv
input/Rat tissue_mergedtDRtype_counts.csv
input/2611newdata_merged_tdr_type_counts.csv
input/grouping_sheet1.csv
```


## Analysis steps

### Mouse

- Read the mouse tDR expression matrix and sample manifest.
- Filter features (count >= 5 in at least 2 Discovery samples) and run DESeq2 for Discovery (Batch 1) Lung versus RV.
- Define the Discovery signature as `raw P < 0.05` and `|log2FC| > 1` (185 signature tDRs).
- Calculate log2(RPM + 1) from the count matrix.
- Fit PCA across all 16 samples using the Discovery signature and `prcomp(center = TRUE, scale. = TRUE)`.

### Rat PA/RV

- Read the Batch 1 and Batch 2 count matrices and fixed grouping sheet.
- Use shared features between the two matrices.
- In Batch 1, run DESeq2 for HYP1, HYP14 and HYP21 versus NC after filtering counts >= 10 in at least 3 samples in the corresponding tissue.
- Define the Batch 1 signature as the union of FDR < 0.05 and `|log2FC| >= 1` features.
- Calculate log2(CPM + 1) on the merged matrix; fit PCA in Batch 1 and project Batch 2 without re-selecting features.

## Run

```bash
cd tsRNA_PAH/FigB
Rscript make_FigB_PCA_panels.R
python fix_pdf_size.py
```

## Output

```text
results/FigB_PCA_1_mouse_combined_signature.pdf
results/FigB_PCA_2_rat_PA_signature.pdf
results/FigB_PCA_3_rat_RV_signature.pdf
results/FigB_PCA_preview_3panels.pdf
results/FigB_PCA_preview_3panels.png
```

The three individual PDFs are vector figures with exact panel size 2.7412 × 3.0038 cm.




## Rat sample naming and Plan A matrix scope

The rat grouping file `input/grouping_sheet1.csv` uses anonymized, unique sample IDs in `count_column`:

```text
Batch1_<condition>_<tissue>_<number>
Batch2_<condition>_<tissue>_<number>
```

The old `animal_id` and `animal_group` columns were removed. The two FigB rat input matrices contain only the FigB-used samples, with columns equal to the grouping-sheet `count_column` IDs:

```text
input/Rat tissue_mergedtDRtype_counts.csv:     628 rows × 28 sample columns
input/2611newdata_merged_tdr_type_counts.csv: 659 rows × 30 sample columns
```

The full original feature universe (628/659 rows) is retained with zero-filled absent feature rows, so shared-feature filtering and the PCA results remain identical to the full server matrices. `make_FigB_PCA_panels.R` reads the manifest by column name and does not use `animal_id` or `animal_group`.

## Mouse sample anonymization

The mouse FigB input manifest `input/q3_sample_manifest.csv` uses anonymized sample IDs only:

```text
Mouse_Discovery_Lung_1 ... Mouse_Discovery_Lung_4
Mouse_Discovery_RV_1 ... Mouse_Discovery_RV_4
Mouse_Validation_Lung_1 ... Mouse_Validation_Lung_4
Mouse_Validation_RV_1 ... Mouse_Validation_RV_4
```

The original `sample_number` column and all original animal/sample identifiers were removed. `input/mouse_tdr_type_counts.csv` was filtered to these 16 anonymized sample columns while retaining all 824 original feature rows. `make_FigB_PCA_panels.R` sorts the mouse manifest by `count_column` instead of `sample_number`.
