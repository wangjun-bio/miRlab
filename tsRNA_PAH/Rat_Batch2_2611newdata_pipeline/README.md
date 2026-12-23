# Rat Batch2 pipeline (2611newdata)

This folder documents the Batch2 rat iARM-seq pipeline from clean R1 FASTQ reads to the FigB-ready 659 × 30 expression matrix.

## Final matrix

```text
output/2611newdata_merged_tdr_type_counts.csv
```

- Dimensions: **659 tDR cluster features × 30 samples**
- Sample columns: anonymized `Batch2_*` IDs matching `FigB/input/grouping_sheet1.csv`
- Total counts: **38,511,775**
- MD5: `2d8c63135b3a694feb32abff1c379510`
- Identical to `FigB/input/2611newdata_merged_tdr_type_counts.csv`.

The full server-side 2026-11 run contained 77 samples. The public FigB-ready matrix retains only the 30 FigB-used samples, with the original 659-feature row universe preserved through zero-filled absent rows.

## Folder contents

```text
Rat_Batch2_2611newdata_pipeline/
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
│   ├── tRNA_seq_merged_pipeline_rat_20261118.sh
│   ├── run_from_firstpass_bam_noqc.sh
│   ├── setup_and_start.sh
│   ├── continue_after_input_copy.sh
│   └── utils/
│       ├── barcode_extract_new.py
│       ├── extract_unique_tRNA_bam.py
│       ├── tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py
│       └── 241124-tDR_results.py
├── per_sample/
│   ├── tDRinfo/       (30 Batch2_*_uniq_tDRs-tDR-info.txt files)
│   └── tDRcounts/     (30 Batch2_*_tDRs_counts.txt files)
├── downstream/
│   └── build_2611newdata_matrix.R
└── output/
    ├── 2611newdata_merged_tdr_type_counts.csv
    └── 2611newdata_merged_tdr_type_counts_reproduced.csv
```

## Raw clean R1 FASTQ and upload naming

Raw clean R1 FASTQ files are not included in GitHub because of their size. The public upload manifest is:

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
Batch2_NC_PA_1_cutada_trim_R1.fastq.gz
```

`metadata/sample_metadata.csv` provides the same 30 samples with:

```text
count_column, group, batch, tissue, condition, size_bytes, recommended_upload_filename
```

The original server-side FASTQ names, logs, and original metadata contained laboratory identifiers and are not included in the public folder; they are retained outside the public repository for internal audit.

## Upstream pipeline

Server run root:

```text
/mnt/4T_SSD/qiushuyong/rat_iARMseq_barcode_batch_20261117_resume_bam_noqc_20261119/
```

Pipeline stages:

1. clean R1 FASTQ input;
2. first-pass tRAX BAM files reused after integrity checks;
3. unique tRNA extraction, second-pass tRAX, and tDRnamer rerun on NVMe;
4. tDRnamer parameters:
   ```text
   --mode seq --source euk --minread 10 --minlen 15 --maxlen 70 --cores 4 --force
   ```
   using tDRnamer 1.2.1 and the rat rn7 database;
5. raw count recovery with `241124-tDR_results.py`;
6. matrix aggregation with `downstream/build_2611newdata_matrix.R`.

Important server parameters:

```text
approved samples: 77 (public FigB subset: 30)
TRAX_CORES=80
TDR_JOBS=48
TDR_CORES=4
TDR_COUNT_JOBS=64
TDR_MINREAD=10
TRAX_SKIP_QC=1
```

`TRAX_SKIP_QC=1` skipped only tRAX coverage/QC plotting; mapping, unique-tRNA extraction, tDRnamer, raw-count recovery, and downstream export were retained.

The main scripts are in `upstream/`:

```text
tRNA_seq_merged_pipeline_rat_20261118.sh
run_from_firstpass_bam_noqc.sh
setup_and_start.sh
continue_after_input_copy.sh
utils/
```

Server reference paths:

```text
/mnt/4T_SSD/qiushuyong/rat_iARMseq_barcode_batch_20261117_resume_bam_noqc_20261119/references/rn7db/
/mnt/4T_SSD/qiushuyong/rat_iARMseq_barcode_batch_20261117_resume_bam_noqc_20261119/references/tdrnamer/rn7/
```

Equivalent reference locations:

```text
/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/
/mnt/data3/qiushuyong/Reference/tdrnamer/rn7/
```

Small reference metadata are included in `reference/`.

## Downstream matrix construction

Script:

```text
downstream/build_2611newdata_matrix.R
```

The script:

1. reads the 30 selected `Batch2_*` tDRinfo and tDRcounts files;
2. classifies tDRs with the standard rule and `allow_unalkb_rule = FALSE`;
3. builds:
   ```text
   cluster_name = tDR-<tDRstype>-<source tRNA descriptor>
   ```
4. matches counts to annotations by `seq_name`/fragment identifier;
5. sums `Count` per cluster within each sample;
6. merges the 30 samples;
7. reindexes to the original 659-feature universe in `reference/feature_universe.txt`, filling missing entries with 0.

This retains the original FigB shared-feature behavior.

### Reproduce

```bash
cd tsRNA_PAH/Rat_Batch2_2611newdata_pipeline
Rscript downstream/build_2611newdata_matrix.R
```

Output:

```text
output/2611newdata_merged_tdr_type_counts_reproduced.csv
```

Validation:

```text
final matrix:       659 × 30
reproduced matrix:  659 × 30
different cells:    0
final MD5:          2d8c63135b3a694feb32abff1c379510
reproduced MD5:     2d8c63135b3a694feb32abff1c379510
```

## Notes

- All public sample identifiers in this folder use the anonymized `Batch2_*` naming convention.
- Original sample identifiers, raw FASTQ filenames, server logs, and old metadata are deliberately excluded from the public repository.
- The full reference databases are not included; their server paths and small metadata files are recorded here.
