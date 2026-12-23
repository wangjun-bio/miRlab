#!/usr/bin/env bash
set -Eeuo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
CONDA_BASE="/mnt/data3/qiushuyong/installpackage/anaconda3"
TRIM_DIR="$ROOT/result_trimming/trimmomatic"
log(){ printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
exec > >(tee -a "$ROOT/logs/01_resume_from_firstpass_bam.log") 2>&1
trap 'rc=$?; log "ERROR at line ${LINENO} (exit=${rc})"; exit "${rc}"' ERR

export TRAX_SKIP_QC=1
export TMPDIR="$ROOT/tmp_trax"
export TMP="$ROOT/tmp_trax"
export TEMP="$ROOT/tmp_trax"
mkdir -p "$TMPDIR"
log "Resume-from-BAM no-QC workflow started."
log "First-pass BAMs are reused; first-pass tRAX mapping is NOT rerun."

set +u
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate trax_env
set -u
cd "$TRIM_DIR"
while IFS=$'\t' read -r sample group fastq rest; do
  [[ -n "$sample" && -n "$fastq" ]] || continue
  [[ -s "$sample.bam" ]] || { log "ERROR missing BAM: $sample.bam"; exit 1; }
  [[ -s "$fastq" ]] || { log "ERROR missing FASTQ: $fastq"; exit 1; }
  samtools quickcheck -v "$sample.bam"
  /home/Software/miniconda3/envs/R/bin/python3 "$ROOT/scripts/utils/tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py" "$sample.bam" "$fastq" "$ROOT/references/rn7-tRNAs_name_map.txt"
  unique="${fastq%_R1.fastq}_uniqtRNAmap_R1.fastq"
  [[ -s "$unique" ]] || { log "ERROR missing unique FASTQ: $unique"; exit 1; }
  n=$(wc -l < "$unique"); (( n % 4 == 0 )) || { log "ERROR malformed unique FASTQ: $unique"; exit 1; }
done < "$ROOT/tRAX_info.txt"
log "Unique-tRNA FASTQ extraction completed for all 77 samples."

cd "$ROOT"
TRAX_SCRIPT="$ROOT/software/tRAX-master-noqc/processsamples.py" \
TRAX_DB="$ROOT/references/rn7db/rn7tRNA" \
TRAX_GTF="$ROOT/references/rn7db/ensembl/rn7ensemblgenes.gtf" \
TRNA_NAME_MAP="$ROOT/references/rn7-tRNAs_name_map.txt" \
TDR_DB="$ROOT/references/tdrnamer/rn7/rn7" \
BARCODE_SCRIPT="$ROOT/scripts/utils/barcode_extract_new.py" \
UNIQUE_READ_SCRIPT="$ROOT/scripts/utils/tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py" \
COUNT_SCRIPT="$ROOT/scripts/utils/241124-tDR_results.py" \
START_STEP=9 STOP_AFTER_STEP=12 TDR_MINREAD=10 \
TRAX_CORES=80 TDR_JOBS=48 TDR_CORES=4 TDR_COUNT_JOBS=64 \
TMPDIR="$TMPDIR" TMP="$TMP" TEMP="$TEMP" TRAX_SKIP_QC=1 \
bash "$ROOT/scripts/tRNA_seq_merged_pipeline_rat_20261118.sh"
