#!/bin/bash

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

[ -d rawdata ] || { echo "[ERROR] 缺少 rawdata 目录（含 *_R1.fastq / *_R2.fastq）"; exit 1; }
[ -f "$SCRIPT_DIR/Script/barcode_extract_new.py" ] || { echo "[ERROR] 缺少 Script/barcode_extract_new.py"; exit 1; }
command -v cutadapt    >/dev/null || { echo "[ERROR] 未找到 cutadapt"; exit 1; }
command -v trimmomatic >/dev/null || { echo "[ERROR] 未找到 trimmomatic"; exit 1; }
command -v pigz        >/dev/null || { echo "[ERROR] 未找到 pigz"; exit 1; }
command -v parallel    >/dev/null || { echo "[ERROR] 未找到 GNU parallel"; exit 1; }

mkdir -p result_trimming/{index,cutadapter,splitbar,trimmomatic}
mkdir -p result_trimming/trimmomatic/{downl,origin,unique,tDRs,tDRcounts}
mkdir -p result_trimming/trimmomatic/origin/{bam,fastq}

ls rawdata/*.fastq | cut -d '/' -f 2 | cut -d '_' -f 1 | uniq > sample_list.txt
echo "[INFO] 样本数: $(wc -l < sample_list.txt)"

echo "[STEP 2] 提取 index"
for i in `cat sample_list.txt`; do
    cat rawdata/${i}_R2.fastq | awk 'NR%4==2{print(substr($0,1,8))}' > result_trimming/index/${i}_R2_index.txt
done

echo "[STEP 3] cutadapt 去接头/polyA"
cat sample_list.txt | parallel -j 40 cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
    -o result_trimming/cutadapter/{}_cut_R1_temp.fastq.gz rawdata/{}_R1.fastq
cat sample_list.txt | parallel -j 40 cutadapt -a AAAAAAAAAA \
    -o result_trimming/cutadapter/{}_cut_R1.fastq.gz result_trimming/cutadapter/{}_cut_R1_temp.fastq.gz
rm -f result_trimming/cutadapter/*temp*

echo "[STEP 4] barcode 拆分"
cat sample_list.txt | parallel -j 12 python3 "$SCRIPT_DIR/Script/barcode_extract_new.py" \
    result_trimming/cutadapter/{}_cut_R1.fastq.gz result_trimming/index/{}_R2_index.txt

echo "[STEP 5] 生成样本-barcode 列表并过滤"
ls result_trimming/splitbar/ | sed -n 's/_cut.*//p' | sed '/^$/d' > sample_barcode_list.txt
if [ -f "./Script/Sequencing information.csv" ] && [ -f "$SCRIPT_DIR/Script/extract_spilt.sh" ]; then
    awk -F ',' 'NR > 1 {print $1}' "./Script/Sequencing information.csv" > sample_index.txt
    awk 'NR==FNR{a[$0]; next} $0 in a' sample_barcode_list.txt sample_index.txt > sample_barcode_list_2.txt
    rm -f sample_barcode_list.txt
    mv sample_barcode_list_2.txt sample_barcode_list.txt
    sh "$SCRIPT_DIR/Script/extract_spilt.sh"
else
    echo "[WARN] 未找到 Script/Sequencing information.csv 或 Script/extract_spilt.sh，跳过样本过滤"
fi
rm -f result_trimming/cutadapter/*.fastq.gz result_trimming/index/*.txt

echo "[STEP 6] 解压 splitbar"
pigz -k -d result_trimming/splitbar/*_cut_R1.fastq.gz
ls result_trimming/splitbar/*.fastq | cut -d '/' -f 3 | cut -d '_' -f 1-2 | sort -u > split_barcode_list.txt

echo "[STEP 7] trimmomatic 修剪"
cat split_barcode_list.txt | parallel -j 40 "
    trimmomatic SE result_trimming/splitbar/{}_cut_R1.fastq result_trimming/trimmomatic/{}_cut_trim_R1.fastq \
    LEADING:30 TRAILING:30 SLIDINGWINDOW:4:15 AVGQUAL:20 MINLEN:15;
"

echo "[STEP 8] tRAX 比对与 tRNA 提取"
/mnt/data3/qiushuyong/tRAX/tRAX-master/processsamples.py \
    --cores=4 --experimentname=Rat_plasma \
    --databasename=/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/rn7tRNA \
    --ensemblgtf=/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/ensembl/rn7ensemblgenes.gtf \
    --samplefile=tRAX_info.txt --exppairs=pairs.txt
python3 "$SCRIPT_DIR/extract_unique_tRNA_bam.py" \
    --input=tRAX_info.txt \
    --namemap=/mnt/data3/qiushuyong/Reference/rat/rat-GtRNAdb/rn7-tRNAs_name_map.txt \
    --script="$SCRIPT_DIR/tRNA_uniqreads_extract_fromtRAXbamfile_mouse.py"

echo "[DONE] tRNA_seq 流程完成，修剪产物位于 result_trimming/trimmomatic/"

mv result_trimming/trimmomatic/*.bam result_trimming/trimmomatic/origin/bam
mv result_trimming/trimmomatic/*.bai result_trimming/trimmomatic/origin/bam
mv result_trimming/trimmomatic/*.fastq result_trimming/trimmomatic/origin/fastq
rm -rf result_trimming/trimmomatic/Rat_plasma

echo "[STEP 9] tRAX 比对唯一序列"
/mnt/data3/qiushuyong/tRAX/tRAX-master/processsamples.py \
    --cores=4 --experimentname=Rat_plasma \
    --databasename=/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/rn7tRNA \
    --ensemblgtf=/mnt/data3/qiushuyong/tRAX/240404-Rat_tRNA/rn7db/ensembl/rn7ensemblgenes.gtf \
    --samplefile=tRAX_info_cleaned.txt --exppairs=pairs.txt

mv result_trimming/trimmomatic/*.bam result_trimming/trimmomatic/unique/
mv result_trimming/trimmomatic/*.bai result_trimming/trimmomatic/unique/
mv result_trimming/trimmomatic/*.fastq result_trimming/trimmomatic/unique/

ls result_trimming/trimmomatic/unique/*_cutada_trim_uniqtRNAmap_R1.fastq | sed 's#.*/##; s/_cutada_trim_uniqtRNAmap_R1.fastq$//' | sort -u > sample_list.txt
cat sample_list.txt | parallel -j 10 /mnt/data2/qiushuyong/installpackage/tDRnamer-master/tDRnamer --mode seq --seq result_trimming/trimmomatic/unique/{}_cutada_trim_uniqtRNAmap_R1.fastq --db /mnt/data3/qiushuyong/Reference/tdrnamer/rn7/rn7 --force --output result_trimming/trimmomatic/tDRs/{}_uniq_tDRs

echo "[DONE] tDRnamer 流程完成，结果位于 result_trimming/trimmomatic/tDRs/"

cat sample_list.txt | parallel -j 10 python /mnt/data3/qiushuyong/Script/241124-tDR_results.py  result_trimming/trimmomatic/tDRs/{}_tDRs-tDR.fa result_trimming/trimmomatic/unique/{}_cutada_trim_uniqtRNAmap_R1.fastq result_trimming/trimmomatic/tDRcounts/{}_tDRcounts.txt

mv result_trimming/trimmomatic/tDRs/*info.txt result_trimming/trimmomatic/downl/
