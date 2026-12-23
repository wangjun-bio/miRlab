import pandas as pd
import sys
import os
import pysam
file_path = sys.argv[3]
data = pd.read_csv(file_path, sep='\t', header=0)
data['V3'] = data.iloc[:, 1].apply(lambda x: '-'.join(x.split('-')[:-1]))
count_dict = data['V3'].value_counts().to_dict()
data['V4'] = data['V3'].map(count_dict)
new_data = data[['V3', 'V4']].drop_duplicates()
dict=dict(zip(new_data['V3'],new_data['V4']))
dict_fqid={}
bam = sys.argv[1]
bamfile = pysam.AlignmentFile(bam,"rb")
for read in bamfile:
    third_column_value = str(read.reference_name)
    tag=read.get_tags()       
    if third_column_value in dict.keys():
        new_value = dict[third_column_value]            
        new_string = f'YL:i:{new_value}' 
        mapinfo=str(tag[-1][0])+":i:"+str(tag[-1][-1])
        if mapinfo == new_string:
            dict_fqid[read.query_name]=''
i=1
fastq = sys.argv[2]
fastq = str(fastq.strip())
output_name=str(fastq.strip()).split('/')[-1].split('_R1.fastq')[0]+"_uniqtRNAmap_R1.fastq"
with open(fastq,'r') as input_fastq, open(output_name,'w') as outfile_fastq:
    for line in input_fastq:
        if i%4==1:
            R1_seq_ID=str(line.strip('\n'))[1:]
        elif i%4==2:
            R1_seq=line.strip('\n')
        elif i%4==0:
            R1_qua=line.strip('\n')
            if R1_seq_ID in dict_fqid.keys():
                outfile_fastq.write(str("@")+str(R1_seq_ID)+'\n'+str(R1_seq)+'\n'+'+'+'\n'+str(R1_qua)+'\n')
        i+=1
outfile_fastq.close()
