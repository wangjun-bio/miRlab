#!/bin/bash
mkdir rawdata result_trimming result_mapping result_calling result_final
cd result_trimming
mkdir index cutadapter splitbar decompress trimmomatic_15nt trimmomatic_19nt trimmomatic_23nt
cd ../result_mapping
mkdir rRNA yRNA miRNA piRNA hg38_15nt hg38_23nt Unmapped
cd ../result_calling
mkdir rsRNA ysRNA tRFs miRNA piRNA mRNA lncRNA snoRNA snRNA
cd ..

mv *.fastq.gz rawdata
ls rawdata/*.fastq.gz | cut -d '/' -f 2 | cut -d '_' -f 1 | uniq > sample_list.txt

echo ----------------------------------------------------
echo Start geting index from R2
for i in `cat sample_list.txt`
do
zcat rawdata/${i}_R2.fastq.gz | awk 'NR%4==2{print(substr($0,1,8))}' > result_trimming/index/${i}_R2_index.txt
done
echo Complete

echo ----------------------------------------------------
echo Start cutting R1 adapter and polyA
date
cat sample_list.txt | parallel -j 40 cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC -o result_trimming/cutadapter/{}_cut_R1_temp.fastq.gz rawdata/{}_R1.fastq.gz
cat sample_list.txt | parallel -j 40 cutadapt -a AAAAAAAAAA -o result_trimming/cutadapter/{}_cut_R1.fastq.gz result_trimming/cutadapter/{}_cut_R1_temp.fastq.gz
rm result_trimming/cutadapter/*temp*
date
echo Complete

echo ----------------------------------------------------
echo Start spliting samples
date
cat sample_list.txt | parallel -j 12 python3 /mnt/data3/qiushuyong/Script/cfRNA/barcode_extract_new.py result_trimming/cutadapter/{}_cut_R1.fastq.gz result_trimming/index/{}_R2_index.txt



sample_barcode_list="$1"

if [ -z "$1" ];then
  echo "输入样本的sample_barcode_list路径"
  exit
fi

find result_trimming/splitbar/ -type f | while read -r file; do
  filename=$(basename "$file")
  prefix=$(echo "$filename" | awk -F '_cut' '{print $1}')

  if ! grep -q "^$prefix" "$sample_barcode_list"; then
    echo "Deleting $file" >> deleted_splitbar.txt
    rm "$file"
  fi
done

split_files_number=$(ls result_trimming/splitbar/*.fastq.gz | wc -l)
index_numbers=$(wc -l < "$sample_barcode_list")
echo "sample_barcode_list中输入了 $index_numbers 行；拆分后的原始数据有 $split_files_number 个。"

rm result_trimming/cutadapter/*.fastq.gz
rm result_trimming/index/*.txt
date
echo Complete

echo ----------------------------------------------------
echo Start decompressing
date
for i in `cat sample_barcode_list.txt`
do
pigz -k -d result_trimming/splitbar/${i}_cut_R1.fastq.gz 
done
mv result_trimming/splitbar/*.fastq result_trimming/decompress
date
echo Complete

ls result_trimming/decompress/*.fastq | cut -d '/' -f 3 | cut -d '_' -f 1-2 > split_barcode_reads_list.txt

echo ----------------------------------------------------
echo Start trimming 15/19/23 nt
date
cat split_barcode_reads_list.txt | parallel -j 40 trimmomatic SE result_trimming/decompress/{}_cut_R1.fastq result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq LEADING:30 TRAILING:30 SLIDINGWINDOW:4:15 AVGQUAL:20 MINLEN:15
cat split_barcode_reads_list.txt | parallel -j 40 trimmomatic SE result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq result_trimming/trimmomatic_19nt/{}_cut_trim_R1.fastq LEADING:30 TRAILING:30 SLIDINGWINDOW:4:15 AVGQUAL:20 MINLEN:19
cat split_barcode_reads_list.txt | parallel -j 40 trimmomatic SE result_trimming/trimmomatic_19nt/{}_cut_trim_R1.fastq result_trimming/trimmomatic_23nt/{}_cut_trim_R1.fastq LEADING:30 TRAILING:30 SLIDINGWINDOW:4:15 AVGQUAL:20 MINLEN:23
date
echo Complete

echo ----------------------------------------------------
echo Start updating rsRNA database
date
cat split_barcode_reads_list.txt | parallel -j 40 bowtie2 -x /mnt/data3/qiushuyong/Reference/Slipir/Reference/rRNA/Homo_rRNA -S result_mapping/rRNA/{}_cut_trim_map2rRNA.sam -U result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq '&>' result_mapping/rRNA/{}_cut_trim_map2rRNA.log
doawk() {
  INPUT=$1
  awk '{if ($6~/^[0-9]*M$/) print $3 "\t" $10}' "$INPUT" | sort | uniq -c | sort -nr
} 
export -f doawk
cat split_barcode_reads_list.txt | parallel -j 40 doawk result_mapping/rRNA/{}_cut_trim_map2rRNA.sam '>' result_mapping/rRNA/{}_tmp.txt
doawk() {
  INPUT=$1
  awk 'BEGIN{i=1}{if($1>10 && $3~/^[ATCG]*$/){print ">"$2"-"i++"\n"$3;}}' "$INPUT" 
} 
export -f doawk
cat split_barcode_reads_list.txt | parallel -j 40 doawk result_mapping/rRNA/{}_tmp.txt '>' result_mapping/rRNA/{}_tmp.fa
for i in `cat split_barcode_reads_list.txt`
do
python3 /mnt/data3/qiushuyong/Script/cfRNA/rsRNA_db_update.py result_mapping/rRNA/${i}_tmp.fa
done
rm result_mapping/rRNA/*tmp*
rm result_mapping/rRNA/*.sam
date
echo Complete

echo ----------------------------------------------------
echo Start updating ysRNA database
date
cat split_barcode_reads_list.txt | parallel -j 40 bowtie2 -x /mnt/data3/qiushuyong/Reference/Slipir/Reference/yRNA/Homo_yRNA -S result_mapping/yRNA/{}_cut_trim_map2yRNA.sam -U result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq '&>' result_mapping/yRNA/{}_cut_trim_map2yRNA.log
doawk() {
  INPUT=$1
  awk '{if ($6~/^[0-9]*M$/) print $3 "\t" $10}' "$INPUT" | sort | uniq -c | sort -nr
} 
export -f doawk
cat split_barcode_reads_list.txt | parallel -j 40 doawk result_mapping/yRNA/{}_cut_trim_map2yRNA.sam '>' result_mapping/yRNA/{}_tmp.txt
doawk() {
  INPUT=$1
  awk 'BEGIN{i=1}{if($1>10 && $3~/^[ATCG]*$/){print ">"$2"-"i++"\n"$3;}}' "$INPUT" 
} 
export -f doawk
cat split_barcode_reads_list.txt | parallel -j 40 doawk result_mapping/yRNA/{}_tmp.txt '>' result_mapping/yRNA/{}_tmp.fa
for i in `cat split_barcode_reads_list.txt`
do
python3 /mnt/data3/qiushuyong/Script/cfRNA/ysRNA_db_update.py result_mapping/yRNA/${i}_tmp.fa
done
rm result_mapping/yRNA/*tmp*
rm result_mapping/yRNA/*.sam
date
echo Complete

echo ----------------------------------------------------
echo Start classifying tRFs  rsRNA and ysRNA references
date
Rscript /mnt/data3/qiushuyong/Script/cfRNA/Reference.R
date
echo Complete

echo ----------------------------------------------------
echo Start calling rsRNA
date
cat split_barcode_reads_list.txt | parallel -j 40 python3 /mnt/data3/qiushuyong/Script/cfRNA/rsRNA_calling_decompressed.py result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq {}_
date
echo Complete

echo ----------------------------------------------------
echo Start calling ysRNA
date
cat split_barcode_reads_list.txt | parallel -j 40 python3 /mnt/data3/qiushuyong/Script/cfRNA/ysRNA_calling_decompressed.py result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq {}_
date
echo Complete

echo ----------------------------------------------------
echo Start calling tRFs
date
cat split_barcode_reads_list.txt | parallel -j 40 python3 /mnt/data3/qiushuyong/Script/cfRNA/tRFs_calling_decompressed.py result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq {}_
date
echo Complete

echo ----------------------------------------------------
echo Start calling piRNAs
date
cat split_barcode_reads_list.txt | parallel -j 40 bowtie2 -x /mnt/data3/qiushuyong/Reference/Slipir/Reference/piRNA/piR_human -S result_mapping/piRNA/{}_map2piRNA.sam -U result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq '&>' result_mapping/piRNA/{}_map2piRNA.log
doawk() {
  INPUT=$1
  awk '{if ($6~/^[0-9]*M$/) print $3}' "$INPUT" | sort | uniq -c | sort -nr
} 
export -f doawk
cat split_barcode_reads_list.txt | parallel -j 40 doawk result_mapping/piRNA/{}_map2piRNA.sam '>' result_calling/piRNA/{}_piRNA.txt
rm result_mapping/piRNA/*.sam
date
echo Complete

echo ----------------------------------------------------
echo Start calling miRNA
date
cat split_barcode_reads_list.txt | parallel -j 40 bowtie2 -x /mnt/data3/qiushuyong/Reference/Slipir/Reference/miRNA/hsa_miRNAs -S result_mapping/miRNA/{}_map2miRNA.sam -U result_trimming/trimmomatic_19nt/{}_cut_trim_R1.fastq '&>' result_mapping/miRNA/{}_map2miRNA.log
doawk() {
  INPUT=$1
  awk '{if ($6~/^[0-9]*M$/) print $3}' "$INPUT" | sort | uniq -c | sort -nr
} 
export -f doawk
cat split_barcode_reads_list.txt | parallel -j 40 doawk result_mapping/miRNA/{}_map2miRNA.sam '>' result_calling/miRNA/{}_miRNA.txt
rm result_mapping/miRNA/*.sam
date
echo Complete

echo ----------------------------------------------------
echo Start mapping to hg38
date
cat split_barcode_reads_list.txt | parallel -j 40 bowtie2 -x /mnt/data3/qiushuyong/Reference/Slipir/Reference/GRCh38/hg38 -U result_trimming/trimmomatic_23nt/{}_cut_trim_R1.fastq -S result_mapping/hg38_23nt/{}_map2hg38.sam '&>' result_mapping/hg38_23nt/{}_map2hg38.log
cat split_barcode_reads_list.txt | parallel -j 40 bowtie2 -x /mnt/data3/qiushuyong/Reference/Slipir/Reference/GRCh38/hg38 -U result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq -S result_mapping/hg38_15nt/{}_map2hg38.sam '&>' result_mapping/hg38_15nt/{}_map2hg38.log
date
echo Complete

echo ----------------------------------------------------
echo Start calling mRNA  lncRNA  snoRNA  and snRNA
date
featureCounts -T 40 -O -s 1 -t transcript -g gene_name -a /mnt/data3/qiushuyong/Reference/Slipir/Reference/Gencode/gencode.v41.protein_coding.gtf -o result_calling/mRNA/mRNA_S1_transcript.txt result_mapping/hg38_23nt/*.sam
featureCounts -T 40 -O -s 1 -t transcript -g gene_name -a /mnt/data3/qiushuyong/Reference/Slipir/Reference/Gencode/gencode.v41.lncRNA.gtf -o result_calling/lncRNA/lncRNA_S1_transcript.txt result_mapping/hg38_23nt/*.sam
featureCounts -T 40 -O -s 1 -t transcript -g gene_name -a /mnt/data3/qiushuyong/Reference/Slipir/Reference/Gencode/gencode.v41.snRNA.gtf -o result_calling/snRNA/snRNA_S1_transcript.txt result_mapping/hg38_15nt/*.sam
featureCounts -T 40 -O -s 1 -t transcript -g gene_name -a /mnt/data3/qiushuyong/Reference/Slipir/Reference/Gencode/gencode.v41.snoRNA.gtf -o result_calling/snoRNA/snoRNA_S1_transcript.txt result_mapping/hg38_15nt/*.sam
rm result_mapping/hg38/*23nt.sam
date
echo Complete

echo ----------------------------------------------------
echo Start calculating total/trimmed/unmapped reads
date
rm -f Unmapped_reads.txt Total_reads.txt Trimmed_reads.txt
cat split_barcode_reads_list.txt | parallel -j 40 samtools view -f 4 result_mapping/hg38_15nt/{}_map2hg38.sam '>' result_mapping/Unmapped/{}_unmapped.sam
cat split_barcode_reads_list.txt | parallel -j 40 wc -l result_mapping/Unmapped/{}_unmapped.sam '>>' result_final/Unmapped_reads.txt
cat split_barcode_reads_list.txt | parallel -j 40 wc -l result_trimming/decompress/{}_cut_R1.fastq | awk '{print $1/4"\t"$2}' >> result_final/Total_reads.txt
cat split_barcode_reads_list.txt | parallel -j 40 wc -l result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq | awk '{print $1/4"\t"$2}' >> result_final/Trimmed_reads.txt
date
echo Complete

echo ----------------------------------------------------
echo Start QC-calculate total/trimmed/unmapped reads
echo "sampleID\ttotal_reads\ttrimmed_reads\tunmapped_reads" > read_counts.txt
cat result_trimming/splitbar/sample_barcode_list.txt | parallel -j 10 "
    calculate_reads() {
        file_path=\$1
        if [ -f \$file_path ]; then
            echo \$((\$(wc -l < \$file_path) / 4))
        else
            echo \"ERROR: File not found: \$file_path\" >&2
            echo NA
        fi
    }
    sampleID=\$(echo {} | sed 's/_\$//')
    total_reads=\$(calculate_reads result_trimming/decompress/{}_cut_R1.fastq)
    trimmed_reads=\$(calculate_reads result_trimming/trimmomatic_15nt/{}_cut_trim_R1.fastq)
    unmapped_reads=\$(calculate_reads result_mapping/Unmapped/{}_unmapped.sam)
    echo \"sampleID\t\$total_reads\t\$trimmed_reads\t\$dedup_reads\"
" >> read_counts.txt
