import os
import sys
from collections import defaultdict
from multiprocessing import Pool


def split_genome_and_suffix(name):
    if "-" in name:
        genome, suffix = name.rsplit("-", 1)
        return genome, suffix
    return name, None


def read_gene_fasta(file):
    gene = os.path.splitext(os.path.basename(file))[0]
    by_genome = defaultdict(list)

    raw_name = None
    seq_chunks = []

    def flush():
        if raw_name is None:
            return
        genome, suffix = split_genome_and_suffix(raw_name)
        header = f"{gene}-{suffix}" if suffix is not None else gene
        by_genome[genome].append((header, "".join(seq_chunks)))

    with open(file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                raw_name = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)
        flush()

    return dict(by_genome)


if __name__ == "__main__":
    gene_directory = sys.argv[1]
    num_proc = int(sys.argv[2])
    out_dir = sys.argv[3] if len(sys.argv) > 3 else os.path.join(gene_directory, "genomes")
    os.makedirs(out_dir, exist_ok=True)

    gene_files = [
        os.path.join(gene_directory, f)
        for f in sorted(os.listdir(gene_directory))
        if f.endswith((".fa", ".fasta")) and os.path.isfile(os.path.join(gene_directory, f))
    ]

    genomes_to_records = defaultdict(list)
    with Pool(num_proc) as p:
        for by_genome in p.map(read_gene_fasta, gene_files):
            for genome, records in by_genome.items():
                genomes_to_records[genome].extend(records)

    for genome, records in genomes_to_records.items():
        out_path = os.path.join(out_dir, f"{genome}.fa")
        with open(out_path, "w") as out:
            for header, seq in records:
                out.write(f">{header}\n{seq}\n")