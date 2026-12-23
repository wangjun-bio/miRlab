#!/usr/bin/env bash


set -Eeuo pipefail
shopt -s nullglob

usage() {
    cat <<'EOF'
用法：
  bash tRNA_seq_merged_pipeline.sh [--help]

本脚本没有位置参数，所有配置均通过环境变量传入。

常用环境变量：
  START_STEP=1           从第几步开始，范围1-12；默认1
  STOP_AFTER_STEP=12     运行到第几步停止，范围1-12；默认12
  ALLOW_OVERWRITE=0      第1步开始时是否允许已有非空 result_trimming；默认0
  TDR_MINREAD=10         tDRnamer最低相同序列read数；正式分析默认10

并行参数：
  PREPROCESS_JOBS=4      cutadapt并行样本数
  BARCODE_JOBS=4         barcode拆分并行样本数
  TRIM_JOBS=4            Trimmomatic并行样本数
  TRAX_CORES=4           每次tRAX使用的核心数
  TDR_JOBS=4             同时运行的tDRnamer样本数
  TDR_CORES=2            每个tDRnamer任务使用的核心数
  TDR_COUNT_JOBS=8       Step 11 simultaneous count jobs

环境名称：
  PREPROCESS_ENV=base
  TRAX_ENV=trax_env
  TDRNAMER_ENV=tdrnamer_env

示例：
  TDR_MINREAD=5 bash tRNA_seq_merged_pipeline.sh

  STOP_AFTER_STEP=7 bash tRNA_seq_merged_pipeline.sh

  START_STEP=10 TDR_MINREAD=5 bash tRNA_seq_merged_pipeline.sh

  ALLOW_OVERWRITE=1 TDR_MINREAD=5 bash tRNA_seq_merged_pipeline.sh

详细说明见同目录：tRNA_seq_merged_pipeline_USAGE.md
EOF
}

case "${1:-}" in
    -h|--help)
        usage
        exit 0
        ;;
    "")
        ;;
    *)
        echo "[ERROR] unknown positional argument: $1" >&2
        usage >&2
        exit 2
        ;;
esac

SCRIPT_PATH="$(readlink -f "${BASH_SOURCE[0]}")"
WORK_DIR="$(pwd -P)"

START_STEP="${START_STEP:-1}"
STOP_AFTER_STEP="${STOP_AFTER_STEP:-12}"
ALLOW_OVERWRITE="${ALLOW_OVERWRITE:-0}"

PREPROCESS_JOBS="${PREPROCESS_JOBS:-4}"
BARCODE_JOBS="${BARCODE_JOBS:-4}"
TRIM_JOBS="${TRIM_JOBS:-4}"
TRAX_CORES="${TRAX_CORES:-4}"
TDR_JOBS="${TDR_JOBS:-4}"
TDR_CORES="${TDR_CORES:-2}"
TDR_COUNT_JOBS="${TDR_COUNT_JOBS:-8}"
TDR_MINREAD="${TDR_MINREAD:-10}"

CONDA_BASE="${CONDA_BASE:-/mnt/data3/qiushuyong/installpackage/anaconda3}"
PREPROCESS_ENV="${PREPROCESS_ENV:-base}"
TRAX_ENV="${TRAX_ENV:-trax_env}"
TDRNAMER_ENV="${TDRNAMER_ENV:-tdrnamer_env}"

BARCODE_SCRIPT="${BARCODE_SCRIPT:-/mnt/data3/qiushuyong/Script/cfRNA/barcode_extract_new.py}"
UNIQUE_READ_SCRIPT="${UNIQUE_READ_SCRIPT:-/mnt/data3/qiushuyong/Script/tRNA_seq/tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py}"
COUNT_SCRIPT="${COUNT_SCRIPT:-/mnt/data3/qiushuyong/Script/241124-tDR_results.py}"
PYTHON3_BIN="${PYTHON3_BIN:-/home/Software/miniconda3/envs/R/bin/python3}"
TRIMMOMATIC_JAR="${TRIMMOMATIC_JAR:-/mnt/data3/qiushuyong/installpackage/anaconda3/envs/nor_env/share/trimmomatic-0.39-2/trimmomatic.jar}"
TRAX_SCRIPT="${TRAX_SCRIPT:-/mnt/data3/qiushuyong/tRAX/tRAX-master/processsamples.py}"
TRAX_DB="${TRAX_DB:-/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/rn7tRNA}"
TRAX_GTF="${TRAX_GTF:-/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/ensembl/rn7ensemblgenes.gtf}"
TRNA_NAME_MAP="${TRNA_NAME_MAP:-/mnt/data3/qiushuyong/Reference/rat/rat-GtRNAdb/rn7-tRNAs_name_map.txt}"
TDRNAMER="${TDRNAMER:-/mnt/data3/qiushuyong/installpackage/tDRnamer-master/tDRnamer}"
TDR_DB="${TDR_DB:-/mnt/data3/qiushuyong/Reference/tdrnamer/rn7/rn7}"

TRAX_INFO="${TRAX_INFO:-${WORK_DIR}/tRAX_info.txt}"
TRAX_INFO_CLEANED="${TRAX_INFO_CLEANED:-${WORK_DIR}/tRAX_info_cleaned.txt}"
PAIRS_FILE="${PAIRS_FILE:-${WORK_DIR}/pairs.txt}"

RAW_DIR="${WORK_DIR}/rawdata"
RESULT_DIR="${WORK_DIR}/result_trimming"
INDEX_DIR="${RESULT_DIR}/index"
CUTADAPT_DIR="${RESULT_DIR}/cutadapter"
SPLIT_DIR="${RESULT_DIR}/splitbar"
TRIM_DIR="${RESULT_DIR}/trimmomatic"
ORIGIN_BAM_DIR="${TRIM_DIR}/origin/bam"
ORIGIN_FASTQ_DIR="${TRIM_DIR}/origin/fastq"
UNIQUE_BAM_DIR="${TRIM_DIR}/unique/bam"
UNIQUE_FASTQ_DIR="${TRIM_DIR}/unique/fastq"
TDR_DIR="${TRIM_DIR}/tDRs_minread${TDR_MINREAD}"
TDR_COUNT_DIR="${TRIM_DIR}/tDRcounts_minread${TDR_MINREAD}"
TDR_LOG_DIR="${TRIM_DIR}/logs_minread${TDR_MINREAD}"
DOWNLOAD_DIR="${TRIM_DIR}/downl_minread${TDR_MINREAD}"
RAW_SAMPLE_LIST="${WORK_DIR}/raw_sample_list.txt"
BARCODE_SAMPLE_LIST="${WORK_DIR}/split_barcode_list.txt"
TDR_SAMPLE_LIST="${WORK_DIR}/tdr_sample_list.txt"

exec > >(tee -a "${WORK_DIR}/tRNA_seq_pipeline.log") 2>&1

trap 'rc=$?; echo "[ERROR] line ${LINENO}: command failed (exit=${rc})"; exit "$rc"' ERR
log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
die() { log "ERROR: $*"; exit 1; }
require_file() { [[ -s "$1" ]] || die "missing or empty file: $1"; }
require_command() { command -v "$1" >/dev/null 2>&1 || die "command not found: $1"; }
should_run() { (( $1 >= START_STEP && $1 <= STOP_AFTER_STEP )); }

activate_env() {
    set +u
    source "${CONDA_BASE}/etc/profile.d/conda.sh"
    conda activate "$1"
    set -u
    log "active conda environment: ${CONDA_DEFAULT_ENV:-unknown}"
}

validate_fastq() {
    require_file "$1"
    local n
    n="$(wc -l < "$1")"
    (( n % 4 == 0 )) || die "FASTQ line count is not divisible by 4: $1"
}

validate_tdr_outputs() {
    local sample missing=0
    while IFS= read -r sample; do
        if [[ ! -s "${TDR_DIR}/${sample}_uniq_tDRs-tDR.fa" || ! -s "${TDR_DIR}/${sample}_uniq_tDRs-tDR-info.txt" ]]; then
            log "MISSING tDRnamer output: $sample"
            missing=1
        fi
    done < "$TDR_SAMPLE_LIST"
    (( missing == 0 )) || die "a sample produced no tDR at minread=${TDR_MINREAD}; inspect ${TDR_LOG_DIR}. Use TDR_MINREAD=5 uniformly for this low-depth technical test."
}

[[ "$START_STEP" =~ ^[0-9]+$ ]] || die "START_STEP must be an integer"
[[ "$STOP_AFTER_STEP" =~ ^[0-9]+$ ]] || die "STOP_AFTER_STEP must be an integer"
(( START_STEP >= 1 && START_STEP <= 12 )) || die "START_STEP must be 1-12"
(( STOP_AFTER_STEP >= START_STEP && STOP_AFTER_STEP <= 12 )) || die "invalid STOP_AFTER_STEP"
[[ "$TDR_MINREAD" =~ ^[1-9][0-9]*$ ]] || die "TDR_MINREAD must be positive"

log "pipeline started: steps ${START_STEP}-${STOP_AFTER_STEP}, minread=${TDR_MINREAD}"
log "working directory: $WORK_DIR"

for f in "$TRAX_INFO" "$TRAX_INFO_CLEANED" "$PAIRS_FILE" "$BARCODE_SCRIPT" \
         "$UNIQUE_READ_SCRIPT" "$COUNT_SCRIPT" "$PYTHON3_BIN" "$TRIMMOMATIC_JAR" "$TRAX_SCRIPT" \
         "${TRAX_DB}-trnatable.txt" "$TRAX_GTF" "$TRNA_NAME_MAP" "$TDRNAMER" \
         "${TDR_DB}-dbinfo.txt"; do require_file "$f"; done
[[ -d "$RAW_DIR" ]] || die "missing rawdata directory: $RAW_DIR"

if should_run 1 && [[ "$ALLOW_OVERWRITE" != 1 ]] && [[ -d "$RESULT_DIR" ]] &&
   find "$RESULT_DIR" -mindepth 1 -print -quit | grep -q .; then
    die "result_trimming is not empty; use a new directory, START_STEP, or ALLOW_OVERWRITE=1"
fi
mkdir -p "$INDEX_DIR" "$CUTADAPT_DIR" "$SPLIT_DIR" "$TRIM_DIR" \
         "$ORIGIN_BAM_DIR" "$ORIGIN_FASTQ_DIR" "$UNIQUE_BAM_DIR" "$UNIQUE_FASTQ_DIR" \
         "$TDR_DIR" "$TDR_COUNT_DIR" "$TDR_LOG_DIR" "$DOWNLOAD_DIR"

if (( START_STEP <= 7 && STOP_AFTER_STEP >= 3 )); then
    activate_env "$PREPROCESS_ENV"
fi

if should_run 1; then
    log "STEP 1/12: raw sample list"
    find -L "$RAW_DIR" -maxdepth 1 -type f -name '*_R1.fastq' -printf '%f\n' |
        sed 's/_R1\.fastq$//' | sort -u > "$RAW_SAMPLE_LIST"
    require_file "$RAW_SAMPLE_LIST"
    while IFS= read -r s; do
        require_file "${RAW_DIR}/${s}_R1.fastq"
        require_file "${RAW_DIR}/${s}_R2.fastq"
    done < "$RAW_SAMPLE_LIST"
    log "raw libraries: $(wc -l < "$RAW_SAMPLE_LIST")"
fi

if should_run 2; then
    log "STEP 2/12: extract first 8 nt from R2"
    while IFS= read -r s; do
        awk 'NR%4==2 {print substr($0,1,8)}' "${RAW_DIR}/${s}_R2.fastq" > "${INDEX_DIR}/${s}_R2_index.txt"
        require_file "${INDEX_DIR}/${s}_R2_index.txt"
    done < "$RAW_SAMPLE_LIST"
fi

if should_run 3; then
    log "STEP 3/12: cutadapt"
    require_command cutadapt; require_command parallel
    parallel -j "$PREPROCESS_JOBS" --halt soon,fail=1 cutadapt \
        -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
        -o "${CUTADAPT_DIR}/{}_cut_R1_temp.fastq.gz" "${RAW_DIR}/{}_R1.fastq" :::: "$RAW_SAMPLE_LIST"
    parallel -j "$PREPROCESS_JOBS" --halt soon,fail=1 cutadapt \
        -a AAAAAAAAAA -o "${CUTADAPT_DIR}/{}_cut_R1.fastq.gz" \
        "${CUTADAPT_DIR}/{}_cut_R1_temp.fastq.gz" :::: "$RAW_SAMPLE_LIST"
    tmp=("${CUTADAPT_DIR}"/*_temp.fastq.gz); ((${#tmp[@]}==0)) || rm -f -- "${tmp[@]}"
fi

if should_run 4; then
    log "STEP 4/12: barcode split"
    require_command parallel
    parallel -j "$BARCODE_JOBS" --halt soon,fail=1 "$PYTHON3_BIN" "$BARCODE_SCRIPT" \
        "${CUTADAPT_DIR}/{}_cut_R1.fastq.gz" "${INDEX_DIR}/{}_R2_index.txt" :::: "$RAW_SAMPLE_LIST"
fi

if should_run 5; then
    log "STEP 5/12: select barcode samples from tRAX_info.txt"
    awk -F '\t' 'NF>=3{x=$3;sub(/_cutada_trim_R1\.fastq$/, "", x);if(x!=""&&!a[x]++)print x}' \
        "$TRAX_INFO" > "$BARCODE_SAMPLE_LIST"
    require_file "$BARCODE_SAMPLE_LIST"
    while IFS= read -r s; do
        [[ -f "${SPLIT_DIR}/${s}_cut_R1.fastq.gz" ]] || die "missing barcode FASTQ: ${s}_cut_R1.fastq.gz"
    done < "$BARCODE_SAMPLE_LIST"
fi

if should_run 6; then
    log "STEP 6/12: decompress selected barcode FASTQ"
    require_command pigz
    while IFS= read -r s; do
        require_file "${SPLIT_DIR}/${s}_cut_R1.fastq.gz"
        pigz -dc "${SPLIT_DIR}/${s}_cut_R1.fastq.gz" > "${SPLIT_DIR}/${s}_cut_R1.fastq.tmp"
        mv -f -- "${SPLIT_DIR}/${s}_cut_R1.fastq.tmp" "${SPLIT_DIR}/${s}_cut_R1.fastq"
        validate_fastq "${SPLIT_DIR}/${s}_cut_R1.fastq"
    done < "$BARCODE_SAMPLE_LIST"
fi

if should_run 7; then
    log "STEP 7/12: Trimmomatic"
    require_command java; require_command parallel
    parallel -j "$TRIM_JOBS" --halt soon,fail=1 java -jar "$TRIMMOMATIC_JAR" SE \
        "${SPLIT_DIR}/{}_cut_R1.fastq" "${TRIM_DIR}/{}_cutada_trim_R1.fastq" \
        LEADING:30 TRAILING:30 SLIDINGWINDOW:4:15 AVGQUAL:20 MINLEN:15 :::: "$BARCODE_SAMPLE_LIST"
    while IFS= read -r s; do validate_fastq "${TRIM_DIR}/${s}_cutada_trim_R1.fastq"; done < "$BARCODE_SAMPLE_LIST"
fi

if should_run 8; then
    log "STEP 8/12: first tRAX and unique-tRNA extraction"
    activate_env "$TRAX_ENV"; require_command Rscript; require_command samtools
    pushd "$TRIM_DIR" >/dev/null
    "$TRAX_SCRIPT" --cores="$TRAX_CORES" --experimentname=Rat_plasma_first_pass \
        --databasename="$TRAX_DB" --ensemblgtf="$TRAX_GTF" \
        --samplefile="$TRAX_INFO" --exppairs="$PAIRS_FILE" 2>&1 | tee step8_first_tRAX.log
    [[ ! -f Rlog.txt ]] || cp -p Rlog.txt step8_first_tRAX_Rlog.txt
    while IFS=$'\t' read -r sample group fastq rest; do
        [[ -n "$sample" && -n "$fastq" ]] || continue
        require_file "${sample}.bam"; require_file "$fastq"
        "$PYTHON3_BIN" "$UNIQUE_READ_SCRIPT" "${sample}.bam" "$fastq" "$TRNA_NAME_MAP"
        validate_fastq "${fastq%_R1.fastq}_uniqtRNAmap_R1.fastq"
    done < "$TRAX_INFO"
    popd >/dev/null
fi

if should_run 9; then
    log "STEP 9/12: archive first pass and run second tRAX"
    activate_env "$TRAX_ENV"; require_command samtools
    pushd "$TRIM_DIR" >/dev/null
    while IFS=$'\t' read -r sample group fastq rest; do
        [[ -n "$sample" && -n "$fastq" ]] || continue
        if [[ -s "${sample}.bam" ]]; then
            mv -f -- "${sample}.bam" "$ORIGIN_BAM_DIR/"
        else
            require_file "${ORIGIN_BAM_DIR}/${sample}.bam"
        fi
        [[ ! -f "${sample}.bam.bai" ]] || mv -f -- "${sample}.bam.bai" "$ORIGIN_BAM_DIR/"
        [[ ! -f "${sample}.bai" ]] || mv -f -- "${sample}.bai" "$ORIGIN_BAM_DIR/"
        if [[ -s "$fastq" ]]; then
            mv -f -- "$fastq" "$ORIGIN_FASTQ_DIR/"
        else
            require_file "${ORIGIN_FASTQ_DIR}/${fastq}"
        fi
    done < "$TRAX_INFO"
    while IFS=$'\t' read -r sample group fastq rest; do
        [[ -n "$sample" && -n "$fastq" ]] || continue
        if [[ ! -s "$fastq" && -s "${UNIQUE_FASTQ_DIR}/${fastq}" ]]; then
            cp -p -- "${UNIQUE_FASTQ_DIR}/${fastq}" "$fastq"
        fi
        require_file "$fastq"
    done < "$TRAX_INFO_CLEANED"
    "$TRAX_SCRIPT" --cores="$TRAX_CORES" --experimentname=Rat_plasma_unique_pass \
        --databasename="$TRAX_DB" --ensemblgtf="$TRAX_GTF" \
        --samplefile="$TRAX_INFO_CLEANED" --exppairs="$PAIRS_FILE" 2>&1 | tee step9_second_tRAX.log
    [[ ! -f Rlog.txt ]] || cp -p Rlog.txt step9_second_tRAX_Rlog.txt
    bams=()
    while IFS=$'\t' read -r sample group fastq rest; do
        [[ -n "$sample" && -n "$fastq" ]] || continue
        require_file "${sample}.bam"; validate_fastq "$fastq"; bams+=("${sample}.bam")
    done < "$TRAX_INFO_CLEANED"
    samtools quickcheck -v "${bams[@]}"
    while IFS=$'\t' read -r sample group fastq rest; do
        [[ -n "$sample" && -n "$fastq" ]] || continue
        mv -f -- "${sample}.bam" "$UNIQUE_BAM_DIR/"
        [[ ! -f "${sample}.bam.bai" ]] || mv -f -- "${sample}.bam.bai" "$UNIQUE_BAM_DIR/"
        [[ ! -f "${sample}.bai" ]] || mv -f -- "${sample}.bai" "$UNIQUE_BAM_DIR/"
        mv -f -- "$fastq" "$UNIQUE_FASTQ_DIR/"
    done < "$TRAX_INFO_CLEANED"
    popd >/dev/null
fi

if should_run 10; then
    log "STEP 10/12: tDRnamer, uniform minread=${TDR_MINREAD}"
    activate_env "$TDRNAMER_ENV"; require_command parallel
    awk -F '\t' 'NF>=3{x=$3;sub(/_cutada_trim_uniqtRNAmap_R1\.fastq$/, "", x);if(x!=""&&!a[x]++)print x}' \
        "$TRAX_INFO_CLEANED" > "$TDR_SAMPLE_LIST"
    require_file "$TDR_SAMPLE_LIST"
    env -u LD_LIBRARY_PATH parallel -j "$TDR_JOBS" --halt soon,fail=1 \
        "$TDRNAMER --mode seq \
        --seq ${UNIQUE_FASTQ_DIR}/{}_cutada_trim_uniqtRNAmap_R1.fastq \
        --db $TDR_DB --cores $TDR_CORES --minread $TDR_MINREAD --force \
        --output ${TDR_DIR}/{}_uniq_tDRs \
        > ${TDR_LOG_DIR}/{}_tDRnamer.log 2>&1" \
        :::: "$TDR_SAMPLE_LIST"
    validate_tdr_outputs
fi

if should_run 11; then
    log "STEP 11/12: count named tDR reads"
    require_file "$TDR_SAMPLE_LIST"; validate_tdr_outputs
    env -u LD_LIBRARY_PATH parallel -j "$TDR_COUNT_JOBS" --halt soon,fail=1 \
        "$PYTHON3_BIN \"$COUNT_SCRIPT\" \"$TDR_DIR/{}_uniq_tDRs-tDR.fa\" \"$UNIQUE_FASTQ_DIR/{}_cutada_trim_uniqtRNAmap_R1.fastq\" \"$TDR_COUNT_DIR/{}_tDRs_counts.txt\"" \
        :::: "$TDR_SAMPLE_LIST"
    while IFS= read -r sample; do
        require_file "${TDR_COUNT_DIR}/${sample}_tDRs_counts.txt"
    done < "$TDR_SAMPLE_LIST"
    awk -F '\t' 'FNR==1{if($1!="Name"||$2!="Sequence"||$3!="Count")bad=1;next}
        NF!=3||$3!~/^[0-9]+$/{bad=1} END{exit bad}' "${TDR_COUNT_DIR}"/*_tDRs_counts.txt
fi

if should_run 12; then
    log "STEP 12/12: prepare downstream export"
    mkdir -p "${DOWNLOAD_DIR}/tDRinfo" "${DOWNLOAD_DIR}/tDRcounts"
    infos=("${TDR_DIR}"/*_uniq_tDRs-tDR-info.txt); counts=("${TDR_COUNT_DIR}"/*_tDRs_counts.txt)
    ((${#infos[@]}>0)) || die "no tDR info files"; ((${#counts[@]}>0)) || die "no count files"
    cp -p -- "${infos[@]}" "${DOWNLOAD_DIR}/tDRinfo/"
    cp -p -- "${counts[@]}" "${DOWNLOAD_DIR}/tDRcounts/"
    cp -p -- "$TRAX_INFO" "$TRAX_INFO_CLEANED" "$PAIRS_FILE" "$DOWNLOAD_DIR/"
    (cd "$DOWNLOAD_DIR" && find . -type f ! -name SHA256SUMS.txt -print0 |
        sort -z | xargs -0 sha256sum > SHA256SUMS.txt)
    log "downstream export: $DOWNLOAD_DIR"
fi

log "pipeline completed successfully"
