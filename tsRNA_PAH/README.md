# tsRNA_PAH

Analysis code for the AJRCCM manuscript:

> **A Plasma tsRNA Signature Associated with Idiopathic Pulmonary Arterial Hypertension Identified by iARM-seq**

This repository contains the code and reproducible outputs for manuscript panels **FigB, FigC, FigE, FigD, FigF, and FigG**. Figure-specific folders are named exactly after the manuscript panels. The repository contains processed count matrices and metadata for the relevant datasets; raw FASTQ files, patient-level clinical data, and large intermediate files are not included.

## Repository layout

```text
tsRNA_PAH/
├── README.md
├── FigB/
│   ├── README.md
│   ├── make_FigB_PCA_panels.R
│   ├── fix_pdf_size.py
│   ├── input/
│   │   ├── mouse_tdr_type_counts.csv
│   │   ├── q3_sample_manifest.csv
│   │   ├── Rat tissue_mergedtDRtype_counts.csv
│   │   ├── 2611newdata_merged_tdr_type_counts.csv
│   │   └── grouping_sheet1.csv
│   └── results/
├── FigC/
│   ├── make_FigC.R
│   └── output/
├── FigE/
│   ├── make_FigE.R
│   └── output/
├── FigD/
│   ├── make_FigD.R
│   └── output/
├── FigF/
│   ├── make_FigF_ROC_and_boxplots.R
│   ├── make_FigF_probability_boxplot.R
│   └── output/
├── FigG/
│   ├── README.md
│   ├── make_FigG_index_severity.py
│   ├── input/
│   └── output/
├── data/
│   ├── AAA-tRNA-IPAH/
│   ├── 2604data/IPAH/data/
│   └── splits/ipah_cohort_assignment.csv
├── requirements.txt
└── run_all.sh
```

## Figure folders

### FigB — Mouse tissue and rat PA/RV PCA panels

`FigB/` contains only the three requested tissue PCA panels:

1. Mouse tissue — Batch 1 and Batch 2;
2. Rat pulmonary artery — Batch 1 and Batch 2;
3. Rat right ventricle — Batch 1 and Batch 2.

The code starts from the processed expression matrices and sample manifests in `FigB/input/`; it computes the required DESeq2 signatures and PCA scores directly and does not read precomputed PCA coordinate tables. It does not generate mouse liver/heart or other unused tissue time-course plots.

Output:

```text
FigB/results/FigB_PCA_1_mouse_combined_signature.pdf
FigB/results/FigB_PCA_2_rat_PA_signature.pdf
FigB/results/FigB_PCA_3_rat_RV_signature.pdf
FigB/results/FigB_PCA_preview_3panels.pdf
FigB/results/FigB_PCA_preview_3panels.png
```

Run:

```bash
cd tsRNA_PAH/FigB
Rscript make_FigB_PCA_panels.R
python fix_pdf_size.py
```

### FigC — Training-cohort volcano plot

`FigC/make_FigC.R` uses the fixed 78 Training / 32 Validation assignment and the training cohort only for differential expression.

Output:

```text
FigC/output/FigC_volcano.pdf
FigC/output/FigC_volcano.png
```

Run:

```bash
cd tsRNA_PAH/FigC
export AATRNA_PROJECT_ROOT="$(cd ../data && pwd)"
Rscript make_FigC.R
```

### FigD — Training 16-feature heatmap

`FigD/make_FigD.R` uses the training-cohort matrix and the 16 annotated candidate tDRs shown in Fig. D.

Output:

```text
FigD/output/FigD_heatmap.pdf
FigD/output/FigD_heatmap.png
```

Run:

```bash
cd tsRNA_PAH/FigD
export AATRNA_PROJECT_ROOT="$(cd ../data && pwd)"
Rscript make_FigD.R
```

### FigE — Five selected tDR boxplots

`FigE/make_FigE.R` fits the fixed five-tDR model and produces the five selected-tDR boxplots.

Output:

```text
FigE/output/boxplot_tDR-tRF-3-Glu-TTC-2.pdf/png
FigE/output/boxplot_tDR-tRF-3-Leu-CAG-1.pdf/png
FigE/output/boxplot_tDR-i-tRF-Trp-CCA-4.pdf/png
FigE/output/boxplot_tDR-3_tRH-Trp-CCA-4.pdf/png
FigE/output/boxplot_tDR-i-tRF-Arg-TCT-1.pdf/png
```

Run:

```bash
cd tsRNA_PAH/FigE
export AATRNA_PROJECT_ROOT="$(cd ../data && pwd)"
Rscript make_FigE.R
```

### FigF — ROC and predicted-probability boxplot

`FigF/` contains:

- `make_FigF_ROC_and_boxplots.R`: fixed five-tDR logistic model, ROC and score outputs;
- `make_FigF_probability_boxplot.R`: predicted-probability boxplot.

Output:

```text
FigF/output/FigF_ROC.pdf
FigF/output/FigF_ROC.png
FigF/output/FigF_probability_boxplot.pdf
FigF/output/FigF_probability_boxplot.png
```

Run:

```bash
cd tsRNA_PAH/FigF
export AATRNA_PROJECT_ROOT="$(cd ../data && pwd)"
Rscript make_FigF_ROC_and_boxplots.R
Rscript make_FigF_probability_boxplot.R
```

## Fixed training/validation assignment

The training/validation split is **not random**. It is fixed from the final R2 Q9 clinical master table:

```text
data/splits/ipah_cohort_assignment.csv
```

The assignment is:

```text
Training:   78 samples (35 IPAH + 43 Control)
Validation: 32 samples (14 IPAH + 18 Control)
```

No `set.seed()`, `createDataPartition()` or 70/30 resampling is used.

## Software requirements

The analysis was run with R >= 4.1. Required R packages are listed in `requirements.txt`; Python packages for FigG are listed in `requirements-python.txt`:

```text
DESeq2, ggplot2, ggrepel, pheatmap, plotly, htmlwidgets,
pROC, ggpubr, RColorBrewer, ggbeeswarm, patchwork,
readxl, R.utils, dplyr, stringr, igraph, randomForest
```

### FigG — Cardiac output and cardiac index scatterplots

`FigG/make_FigG_index_severity.py` calculates the tsRNA index directly from the IPAH expression matrix and plots the two panels added to FigG in Final.v3.tif.

Output:

```text
FigG/output/FigG_B_cardiac_output.pdf
FigG/output/FigG_B_cardiac_output.png
FigG/output/FigG_C_cardiac_index.pdf
FigG/output/FigG_C_cardiac_index.png
FigG/output/FigG_combined.pdf
FigG/output/FigG_combined.png
```

Run:

```bash
cd tsRNA_PAH/FigG
python make_FigG_index_severity.py
```

## Data availability

- Processed count matrices and sample metadata required for the code are included in `data/` for the relevant datasets.
- Raw sequencing reads are not stored in this repository; they should be deposited in the appropriate sequencing archive and cited by accession in the manuscript.
- Detailed patient-level clinical data are not included in this repository and should be requested through the controlled-access procedure described in the manuscript. FigG includes only the minimal sample-level cardiac output and cardiac index values needed to reproduce the two panels.

## Notes

- The FigB code computes PCA from the processed expression matrices and does not regenerate any unused mouse liver/heart or other time-course panels.
- The final multi-panel layouts may include manual typography adjustments made during manuscript preparation; the underlying data and plotting code are provided.

