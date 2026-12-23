#!/usr/bin/env bash
set -Eeuo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
SRC="/mnt/data3/qiushuyong/AJRCCM_revision/rat_iARMseq_barcode_batch_20261117"
log(){ printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
trap 'rc=$?; log "ERROR at line ${LINENO} (exit=${rc})"; exit "${rc}"' ERR

mkdir -p "$ROOT/references/tdrnamer" "$ROOT/software" "$ROOT/scripts/utils" "$ROOT/tmp_trax"
log "Continuing from verified NVMe FASTQ/BAM copies; no input files will be recopied."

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
log "Reference setup and no-QC patch completed; beginning unique-read extraction and Steps 9-12."
exec bash "$ROOT/scripts/run_from_firstpass_bam_noqc.sh"
