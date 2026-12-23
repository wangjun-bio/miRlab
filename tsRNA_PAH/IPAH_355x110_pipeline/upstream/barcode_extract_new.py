import sys
import os
import gzip

R1_path = sys.argv[1]
R2_path = sys.argv[2]

R1_name = os.path.basename(R1_path).split('_')[0]

with open(R2_path, 'r') as R2_file:
    MB_R2 = [line.strip() for line in R2_file]

print(f'Total reads in {R1_name} is: {len(MB_R2)}')

MB_uniq = [
    'AGCGTAGC', 'TCGCCTTA', 'CTAGTACG', 'TTCTGCCT',
    'GCTCAGGA', 'AGGAGTCC', 'CATGCCTA', 'GTAGAGAG',
    'CCTCTCTG', 'CAGCCTCG', 'GTAAGGAG', 'TCCTCTAC',
    'ACTGCATA', 'AAGGAGTA', 'CTAAGCCT', 'TCTCTCCG',
    'GCGTAAGA', 'TAGATCGC', 'CTCTCTAT', 'AGAGTAGA',
    'TCATGAGC', 'CTGCGCAT', 'CCTAGAGT', 'GAGCCTTA',
    'AGCAGATC', 'GCGCCTCT', 'TGCCTCTT', 'GCAGCGTA',
    'GACGTCGA', 'AAGGCTAT', 'TTATTCGT', 'AGGAAGTC',
    'AGGCTCCG', 'TAGCTGCA', 'TCGACTAG', 'ACTCATAA',
    'TACTTACT', 'GTAGCTCC', 'GTCTTAGG', 'GGCTCTGA',
    'AGGCGAAG', 'TAGCGAGT', 'CGCTCAGT', 'CCTATCCT',
    'ATAGAGGC', 'TACTACGC', 'ACTGATCG', 'CGTCTAAT',
    'TTCGGATG', 'TAATCTTA', 'CCTGAGAT', 'GAGCGCTA',
    'TATCCTCT', 'TTATGCGA', 'TATAGCCT', 'CGCGGCTA']

file_handles = {}
for item in MB_uniq:
    file_path = f'./result_trimming/splitbar/{R1_name}_{item}_cut_R1.fastq.gz'
    file_handles[item] = gzip.open(file_path, 'wt')

with gzip.open(R1_path, 'rb') as R1_file:
    for i, line in enumerate(R1_file, 1):
        if i % 4 == 1:
            R1_seq_ID = line.decode().split(' ')[0].split('/')[0].strip('\n')
        elif i % 4 == 2:
            R1_seq = line.decode().strip('\n')
        elif i % 4 == 0:
            R1_qua = line.decode().strip('\n')
            sequence = MB_R2[int(i/4-1)]
            if sequence in file_handles:
                file_handles[sequence].write(f'{R1_seq_ID}\n{R1_seq}\n+\n{R1_qua}\n')

for handle in file_handles.values():
    handle.close()
