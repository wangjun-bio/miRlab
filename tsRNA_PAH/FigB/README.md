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
