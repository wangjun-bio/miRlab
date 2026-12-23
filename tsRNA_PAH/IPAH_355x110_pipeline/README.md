# Human IPAH 355 × 110 tDR expression matrix pipeline

This folder documents the human IPAH plasma tDR workflow from the 110 per-sample tDR annotation/count files to the final 355 × 110 cluster-level expression matrix used in the manuscript (FigC, FigD, FigE, FigF and FigG).

All public sample IDs are anonymized:

```text
Control-1 ... Control-61   (NOR/control)
IPAH-1    ... IPAH-49      (IPAH)
```

No original human sample identifiers are included in this folder or the public repository.

## Final matrix

```text
output/IPAH_mergedtDRtype_counts.csv
```

- Dimensions: **355 tDR cluster features × 110 samples**
- Sample columns: anonymized `Control-*` and `IPAH-*` IDs
- Total counts: **22,438,710**
- MD5: `93ab75e32f02a7f6017137524a2f8708`
- Identical to:
  - `data/2604data/IPAH/data/IPAH_mergedtDRtype_counts.csv`
  - `FigG/input/IPAH_mergedtDRtype_counts.csv`
  - `output/IPAH_mergedtDRtype_counts_reproduced.csv`

## Folder contents

```text
IPAH_355x110_pipeline/
├── README.md
├── checksums.sha256
├── metadata/
│   ├── meta_all_sample.csv
│   ├── sample_metadata.csv
│   └── sample_barcode_list.txt
├── reference/
│   ├── tRNA_position.csv
│   ├── sample_order.txt
│   └── (reference database metadata files)
├── upstream/
│   ├── barcode_extract_new.py
│   ├── extract_unique_tRNA_bam.py
│   ├── tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py
│   ├── 241124-tDR_results.py
│   └── tRNA_seq_merged_pipeline.sh
├── per_sample/
│   ├── tDR_info/       (110 Control-* / IPAH-*_uniq_tDRs-tDR-info.txt)
│   └── tDRcounts/      (110 Control-* / IPAH-*_tDRcounts.txt)
├── downstream/
│   └── build_ipah_final_matrix.R
└── output/
    ├── IPAH_mergedtDRtype_counts.csv
    └── IPAH_mergedtDRtype_counts_reproduced.csv
```

## Metadata and per-sample files

`metadata/meta_all_sample.csv` contains the anonymized sample ID and sample QC metadata; the old `seqID` column and all original sample identifiers have been removed. `metadata/sample_metadata.csv` contains the anonymized sample ID, QC metrics, type, anonymized group/cohort, and no original identifiers.

`metadata/sample_barcode_list.txt` is the list of 110 anonymized sample IDs.

The 110 per-sample annotation files and 110 count files are included in:

```text
per_sample/tDR_info/
per_sample/tDRcounts/
```

They are named by the anonymized sample IDs:

```text
Control-*_uniq_tDRs-tDR-info.txt
IPAH-*_uniq_tDRs-tDR-info.txt
Control-*_tDRcounts.txt
IPAH-*_tDRcounts.txt
```

The original raw FASTQ filenames, original run manifests, and server logs contained original sample identifiers and are not included in the public folder; they are retained outside the public repository for internal audit.

## Upstream pipeline

The human IPAH tDR processing used the human hg38 tRAX and tDRnamer references on the laboratory server:

```text
tRAX hg38:
/mnt/data3/qiushuyong/Reference/tRAX/hg38/

tDRnamer hg38:
/mnt/data3/qiushuyong/Reference/tdrnamer/hg38/
```

Pipeline stages:

1. clean per-sample R1 FASTQ input;
2. first-pass tRAX alignment to `hg38tRAX-tRNAgenome` with Bowtie2 `-k 100 --very-sensitive --ignore-quals --np 5 --reorder -p 1` and `choosemappings.py --minnontrnasize 20`;
3. unique tRNA extraction using `extract_unique_tRNA_bam.py` and `tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py`;
4. second-pass tRAX alignment;
5. tDRnamer with:
   ```text
   --mode seq --source euk --minread 10 --minlen 15 --maxlen 70 --cores 4 --force
   ```
   using tDRnamer 1.2.1 and the human hg38 tDRnamer database;
6. raw count recovery with `241124-tDR_results.py`;
7. final matrix aggregation with `downstream/build_ipah_final_matrix.R`.

Pipeline helper scripts are included in `upstream/`. Raw FASTQ files are available under GSA-Human accession `HRA029286`; raw FASTQ files are not copied into GitHub.

Small reference metadata are in `reference/`; the full hg38 reference databases are not copied because of their size.

## Downstream matrix construction

Script:

```text
downstream/build_ipah_final_matrix.R
```

For each of the 110 samples:

1. Read the per-sample tDR annotation and count files.
2. Match the count record to the annotation by `seq_name`/fragment identifier.
3. Check whether the sample's `position` values contain the insertion token `i1-1`.
4. Build the position levels from `reference/tRNA_position.csv`:
   - if `i1-1` is present, exclude base positions starting with `e` and the base position `20a`;
   - otherwise use the complete position list.
5. Classify each tDR using the original type rule with `allow_unalkb_rule = TRUE` and the character comparison `Start <= 3`.
6. Build:
   ```text
   cluster_name = tDR-<tDRstype>-<source tRNA descriptor>
   ```
7. Sum `Count` per cluster within each sample.
8. Merge all 110 samples and fill missing combinations with 0.
9. Order columns using `reference/sample_order.txt`.

### Reproduce

```bash
cd tsRNA_PAH/IPAH_355x110_pipeline
Rscript downstream/build_ipah_final_matrix.R
```

Output:

```text
output/IPAH_mergedtDRtype_counts_reproduced.csv
```

Validation:

```text
final matrix:       355 × 110
reproduced matrix:  355 × 110
different cells:    0
final MD5:          93ab75e32f02a7f6017137524a2f8708
reproduced MD5:     93ab75e32f02a7f6017137524a2f8708
```

## Notes

- All public sample identifiers in this folder use the anonymized `Control-*` and `IPAH-*` naming convention.
- Original sample identifiers, original raw FASTQ filenames, old server logs, and old sequence IDs are deliberately excluded from the public repository.
- The full reference databases are not included; their server paths and small metadata files are recorded here.
