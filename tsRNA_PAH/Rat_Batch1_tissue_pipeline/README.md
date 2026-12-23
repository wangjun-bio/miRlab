# Rat tissue Batch1 pipeline

This folder documents the Batch1 rat tissue pipeline from clean R1 FASTQ reads to the FigB-ready 628 × 28 rat tissue expression matrix.

## Final matrix

```text
output/Rat tissue_mergedtDRtype_counts.csv
```

- Dimensions: **628 tDR cluster features × 28 samples**
- Sample columns: anonymized `Batch1_*` IDs matching `FigB/input/grouping_sheet1.csv`
- Total counts: **23,856,728**
- MD5: `82dbaa783d8b0c8d1e0bde9150f63b85`
- Identical to `FigB/input/Rat tissue_mergedtDRtype_counts.csv`.

The historical server-side full matrix contained 43 samples. The public FigB-ready matrix retains only the 28 FigB-used samples, with the original 628-feature row universe preserved through zero-filled absent rows.

## Folder contents

```text
Rat_Batch1_tissue_pipeline/
├── README.md
├── checksums.sha256
├── metadata/
│   ├── sample_metadata.csv
│   └── raw_clean_R1_manifest.tsv
├── reference/
│   ├── tRNA_position.csv
│   ├── feature_universe.txt
│   ├── rn7tRNA-dbinfo.txt
│   └── rn7-dbinfo.txt
├── upstream/
│   ├── 241124-tDR_results.py
│   ├── barcode_extract_new.py
│   ├── extract_unique_tRNA_bam.py
│   ├── tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py
│   └── tRNA_seq_merged_pipeline.sh
├── per_sample/
│   ├── tDR_info/      (28 Batch1_*_data.csv files)
│   └── tDRcounts/     (28 Batch1_*_tDRcounts.txt files)
├── downstream/
│   └── build_rat_tissue_legacy_matrix.R
└── output/
    ├── Rat tissue_mergedtDRtype_counts.csv
    └── Rat tissue_mergedtDRtype_counts_reproduced.csv
```

## Raw clean R1 FASTQ and upload naming

The raw clean R1 FASTQ files are not included in GitHub because of their size. The public upload manifest is:

```text
metadata/raw_clean_R1_manifest.tsv
```

Columns:

```text
count_column, batch, tissue, condition, size_bytes, recommended_upload_filename
```

Recommended upload base name:

```text
<count_column>_cutada_trim_R1.fastq.gz
```

Example:

```text
Batch1_NC_PA_1_cutada_trim_R1.fastq.gz
```

`metadata/sample_metadata.csv` provides the same 28 samples with:

```text
count_column, group, batch, tissue, condition, size_bytes, recommended_upload_filename
```

The original server-side FASTQ names, logs, and original metadata contained laboratory identifiers and are not included in the public folder; they are retained outside the public repository for internal audit.

## Upstream pipeline

Server run root:

```text
/mnt/data2/qiushuyong/040424-Rat_hyp/
```

Pipeline stages:

1. clean R1 FASTQ input;
2. first-pass tRAX alignment to the rat rn7 tRNA database using Bowtie2 with `-k 100 --very-sensitive --ignore-quals --np 5 --reorder -p 1` and `choosemappings.py --minnontrnasize 20`;
3. unique tRNA read extraction using `extract_unique_tRNA_bam.py` and `tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py`;
4. second-pass tRAX alignment;
5. tDRnamer with:
   ```text
   --mode seq --source euk --minread 10 --minlen 15 --maxlen 70 --cores 4 --force
   ```
   using tDRnamer 1.2.1 and the rat rn7 database;
6. raw count recovery with `241124-tDR_results.py`;
7. matrix aggregation with `downstream/build_rat_tissue_legacy_matrix.R`.

The pipeline helper scripts are included in `upstream/`.

Server reference paths:

```text
/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/rn7tRNA
/mnt/data3/qiushuyong/Reference/tdrnamer/rn7/rn7
```

Small reference metadata are included in `reference/`.

## Downstream matrix construction

Script:

```text
downstream/build_rat_tissue_legacy_matrix.R
```

For each selected sample:

1. Read the per-sample `Batch1_*_data.csv` annotation/count file.
2. Check whether `position` contains an insertion token containing `i` (for example `i1-1` or `8i2`).
3. If present, exclude base positions matching `^e`, `20a`, and `20b` from `reference/tRNA_position.csv`; otherwise use the full position list.
4. Classify with the rat tissue legacy rule and `allow_unalkb_rule = FALSE`:
   ```text
   other, tRF-5c, tRF-5b, tRF-5a, 5'tRH, tRF-3, 3'tRH, i-tRF
   ```
   using the original character comparison `Start <= 3` and position precedence.
5. Build cluster names:
   ```text
   tDR-<tDRstype>-<source tRNA descriptor>
   ```
6. Sum `Count` per cluster within each sample.
7. Merge the 28 samples.
8. Reindex to the original 628-feature universe in `reference/feature_universe.txt`, filling missing entries with 0.

This retains the original FigB shared-feature behavior.

### Reproduce

```bash
cd tsRNA_PAH/Rat_Batch1_tissue_pipeline
Rscript downstream/build_rat_tissue_legacy_matrix.R
```

Output:

```text
output/Rat tissue_mergedtDRtype_counts_reproduced.csv
```

Validation:

```text
final matrix:       628 × 28
reproduced matrix:  628 × 28
different cells:    0
final MD5:          82dbaa783d8b0c8d1e0bde9150f63b85
reproduced MD5:     82dbaa783d8b0c8d1e0bde9150f63b85
```

## Notes

- All public sample identifiers in this folder use the anonymized `Batch1_*` naming convention.
- Original sample identifiers, raw FASTQ filenames, server logs, and old metadata are deliberately excluded from the public repository.
- The full reference databases are not included; their server paths and small metadata files are recorded here.
