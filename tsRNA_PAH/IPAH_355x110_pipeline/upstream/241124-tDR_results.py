import argparse

def read_fa_file(tDRnamer_result):
    """
    读取tDRnamer的fa结果文件：第一行为tDRs的名称，第二行为序列，且该文件内只包含原始fa文件中的唯一序列。
    """
    sequences = {}
    with open(tDRnamer_result, 'r') as f:
        name = None
        for line in f:
            line = line.strip()
            if line.startswith(">"):  # tDR名字序列
                name = line.lstrip(">")
            else:  # tDR序列
                if name:
                    sequences[name] = line.replace("U","T")
                    name = None
    return sequences

def count_sequences_in_fa(sequences, origin_fa_path):
    """
    在原始fa文件中计算每种tDRs的出现次数
    """
    counts = {name: 0 for name in sequences}  # 为每种tDRs重置读数
    with open(origin_fa_path, 'r') as f:
        sequence = None
        for i, line in enumerate(f):
            line = line.strip()
            if i % 4 == 1: 
                sequence = line
                for name, seq in sequences.items():
                    if sequence == seq:
                        counts[name] += 1
    return counts

def write_output_to_file(sequences, counts, output_file):
    """
    将结果保存在新的文件中
    """
    with open(output_file, 'w') as f:
        f.write("Name\tSequence\tCount\n")  # 按制表符分隔
        for name, sequence in sequences.items():
            count = counts.get(name, 0)
            f.write(f"{name}\t{sequence}\t{count}\n")

def main(tDRnamer_fa_path, origin_fa_path, output_path):
    sequences = read_fa_file(tDRnamer_fa_path)

    counts = count_sequences_in_fa(sequences, origin_fa_path)

    write_output_to_file(sequences, counts, output_path)

    print(f"Output: {output_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Count sequences from tDRnamer result fa file in origin fa file.")
    parser.add_argument("tDRnamer_fa", help="Path to the tDRnamer fa file.")
    parser.add_argument("origin_fa", help="Path to the origin fa file.")
    parser.add_argument("output_file", help="Path to the output text file.")
    args = parser.parse_args()

    main(args.tDRnamer_fa, args.origin_fa, args.output_file)
