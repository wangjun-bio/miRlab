# FigG — Cardiac output and cardiac index scatterplots

This folder contains the code for the two FigG panels added to Final.v3.tif:

- FigG B: tsRNA index versus cardiac output;
- FigG C: tsRNA index versus cardiac index.

The tsRNA index is calculated directly from the IPAH expression matrix using the fixed five-tDR logistic model coefficients. The clinical cardiac-output and cardiac-index values are from the raw clinical table derived from `临床资料-20250414.xlsx`.

## Input files

```text
input/IPAH_mergedtDRtype_counts.csv
input/meta_all_sample.csv
input/index_coefficients.csv
input/clinical_co_ci.csv
```

## Run

```bash
cd tsRNA_PAH/FigG
python make_FigG_index_severity.py
```

## Output

```text
output/FigG_B_cardiac_output.pdf
output/FigG_B_cardiac_output.png
output/FigG_C_cardiac_index.pdf
output/FigG_C_cardiac_index.png
output/FigG_combined.pdf
output/FigG_combined.png
```

The individual panels contain the same scatter pattern, regression line, 95% CI band, and Spearman rho shown in Final.v3.tif. The combined file stacks B and C for convenience.
