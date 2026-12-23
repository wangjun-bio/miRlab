#!/usr/bin/env bash
set -Eeuo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
SRC="/mnt/data3/qiushuyong/AJRCCM_revision/rat_iARMseq_barcode_batch_20261117"
CONDA_BASE="/mnt/data3/qiushuyong/installpackage/anaconda3"
log(){ printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
trap 'rc=$?; log "ERROR at line ${LINENO} (exit=${rc})"; exit "${rc}"' ERR

mkdir -p "$ROOT"/{rawdata,result_trimming/trimmomatic,references,software,scripts/utils,logs,manifests,tmp_trax}
avail=$(df -PB1 "$ROOT" | awk 'NR==2{print $4}')
min=$((900*1024*1024*1024))
(( avail >= min )) || { log "ERROR: less than 900 GiB free on NVMe"; exit 1; }
log "NVMe free bytes before transfer: $avail"

cp -p "$SRC/tRAX_info.txt" "$SRC/tRAX_info_cleaned.txt" "$SRC/pairs.txt" "$ROOT/"
awk -F '\t' 'NF>=3 {print $3}' "$ROOT/tRAX_info.txt" | sort -u > "$ROOT/manifests/fastq_filenames.txt"
awk -F '\t' 'NF>=1 {print $1 ".bam"}' "$ROOT/tRAX_info.txt" | sort -u > "$ROOT/manifests/bam_filenames.txt"
[[ $(wc -l < "$ROOT/manifests/fastq_filenames.txt") -eq 77 ]] || { log "ERROR: expected 77 FASTQ"; exit 1; }
[[ $(wc -l < "$ROOT/manifests/bam_filenames.txt") -eq 77 ]] || { log "ERROR: expected 77 BAM"; exit 1; }

set +u
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate trax_env
set -u
mapfile -t source_bams < <(sed "s#^#$SRC/result_trimming/trimmomatic/#" "$ROOT/manifests/bam_filenames.txt")
samtools quickcheck -v "${source_bams[@]}"
log "Source BAM quickcheck passed for 77 samples."

log "Copying 77 post-dedup FASTQ files to NVMe."
rsync -a --partial --append-verify --info=progress2 --files-from="$ROOT/manifests/fastq_filenames.txt" "$SRC/rawdata/" "$ROOT/rawdata/"
log "Copying 77 first-pass BAM files to NVMe."
rsync -a --partial --append-verify --info=progress2 --files-from="$ROOT/manifests/bam_filenames.txt" "$SRC/result_trimming/trimmomatic/" "$ROOT/result_trimming/trimmomatic/"

find "$ROOT/rawdata" -maxdepth 1 -type f -printf '%f\n' | sort > "$ROOT/manifests/copied_fastq_filenames.txt"
find "$ROOT/result_trimming/trimmomatic" -maxdepth 1 -type f -name '*.bam' -printf '%f\n' | sort > "$ROOT/manifests/copied_bam_filenames.txt"
diff -u "$ROOT/manifests/fastq_filenames.txt" "$ROOT/manifests/copied_fastq_filenames.txt"
diff -u "$ROOT/manifests/bam_filenames.txt" "$ROOT/manifests/copied_bam_filenames.txt"
mapfile -t target_bams < <(sed "s#^#$ROOT/result_trimming/trimmomatic/#" "$ROOT/manifests/bam_filenames.txt")
samtools quickcheck -v "${target_bams[@]}"
log "NVMe input copy and BAM quickcheck passed."

log "Copying rat reference assets and isolated tRAX source to NVMe."
rsync -a --info=progress2 /mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/ "$ROOT/references/rn7db/"
rsync -a --info=progress2 /mnt/data3/qiushuyong/Reference/tdrnamer/rn7/ "$ROOT/references/tdrnamer/rn7/"
cp -p /mnt/data3/qiushuyong/Reference/rat/rat-GtRNAdb/rn7-tRNAs_name_map.txt "$ROOT/references/"
rsync -a --info=progress2 /mnt/data3/qiushuyong/tRAX/tRAX-master/ "$ROOT/software/tRAX-master-noqc/"
cp -p "$SRC/scripts/tRNA_seq_merged_pipeline_rat_20261118.sh" "$ROOT/scripts/"
cp -p /mnt/data3/qiushuyong/Script/tRNA_seq/extract_unique_tRNA_bam.py "$ROOT/scripts/utils/"
cp -p /mnt/data3/qiushuyong/Script/241124-tDR_results.py "$ROOT/scripts/utils/"
cp -p /mnt/data3/qiushuyong/Script/cfRNA/barcode_extract_new.py "$ROOT/scripts/utils/"

TRAX_NOQC="$ROOT/software/tRAX-master-noqc/processsamples.py"
sed -i '604,619c\
if os.environ.get("TRAX_SKIP_QC", "0") != "1":\
    print >>sys.stderr, "Generating Read Coverage plots"\
    gettrnacoverage(samplefilename, trnainfo,expinfo, bamdir = bamdir, orgtype = orgtype, ignoresizefactors = nosizefactors, cores = cores, mincoverage = mincoverage)\
    gettraxqc(samplefilename, trnainfo, expinfo, tgirtmode = nofrag)\
else:\
    print >>sys.stderr, "Skipping coverage and tRAX QC outputs (TRAX_SKIP_QC=1)"' "$TRAX_NOQC"
grep -q 'Skipping coverage and tRAX QC outputs' "$TRAX_NOQC"
sha256sum "$TRAX_NOQC" > "$ROOT/manifests/tRAX_noqc_processsamples.sha256"

while IFS= read -r fq; do
  ln -sfn "$ROOT/rawdata/$fq" "$ROOT/result_trimming/trimmomatic/$fq"
done < "$ROOT/manifests/fastq_filenames.txt"

bash -n "$ROOT/scripts/tRNA_seq_merged_pipeline_rat_20261118.sh"
bash -n "$ROOT/scripts/run_from_firstpass_bam_noqc.sh"
log "Setup completed successfully; beginning unique-read extraction and Steps 9-12."
exec bash "$ROOT/scripts/run_from_firstpass_bam_noqc.sh"
