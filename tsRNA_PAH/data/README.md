# Processed data inputs

This directory contains the processed IPAH count matrix, metadata and cohort assignment needed by the FigC/FigD/FigE/FigF scripts. Representative mouse and rat matrices used by FigB are stored in `FigB/input/`.

## Included files

```text
AAA-tRNA-IPAH/meta_all_sample.csv
2604data/IPAH/data/IPAH_mergedtDRtype_counts.csv
splits/ipah_cohort_assignment.csv
```

## Data dictionary

- `*_mergedtDRtype_counts.csv`: processed tDR count matrix; rows are tDR features and columns are sequencing sample IDs.
- `meta_all_sample.csv`: human plasma sample metadata used for the IPAH analysis; contains sample IDs, sequencing/QC information and group labels.
- `ipah_cohort_assignment.csv`: fixed Training/Validation assignment (78 Training, 32 Validation) with `ID`, `cohort` and `group`.

## Not included

- raw FASTQ/BAM files;
- patient-level clinical data or identifiers beyond sequencing sample IDs;
- large intermediate outputs.

Raw sequencing data and controlled-access clinical data should be described by accession/access procedure in the manuscript.
