#!/usr/bin/env python

import os
import argparse
import subprocess

print(f"开始运行提取唯一比对")

def find_input_files(prefix,suffix = ""):
    for root,dirs,files in os.walk("."):
        for file in files:
            if file == f"{prefix}{suffix}":
                return os.path.join(root,file)
    return None

def main():
    parser = argparse.ArgumentParser(description="Find input files based on tRAX sample list input")
    parser.add_argument("--input",required=True,help="Path to the tRAX sample list.")
    parser.add_argument("--namemap",required=True,help="Path to tRNAs name map from tRNAdb.")
    parser.add_argument("--script",required=True,help="Path to script.")
    args = parser.parse_args()

    with open(args.input,"r") as f:
        for line in f:
            cols = line.strip().split("\t")
            print(cols)
            if len(cols) < 3:
                print(f"跳过:{line.strip()},该行不足三列")
                continue

            col1,col2,col3 = cols[0],cols[1],cols[2]

            bam_file = find_input_files(col1,".bam")
            fastq_file = find_input_files(col3)

            if bam_file and fastq_file:
                print(f"开始处理{bam_file},{fastq_file}")
                subprocess.run(["python",args.script,bam_file,fastq_file,args.namemap])
            else:
                if not bam_file:
                    print(f"Error：没有找到{bam_file}")
                if not fastq_file:
                    print(f"Error：没有找到{fastq_file}")

if __name__ == "__main__":
    main()
