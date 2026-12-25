import json
import os
import sys
from multiprocessing import Pool


def read_gene_placements(file):
    gene = os.path.splitext(os.path.basename(file))[0]
    with open(file, "r") as f:
        data = json.load(f)
    placements = data["placements"]
    for p in placements:
        genome = p["n"][0]
        copy_number = "-" + genome.rsplit("-")[-1] if genome.rsplit("-")[-1] != genome else ""
        genome = genome.rsplit("-")[0]
        p["n"][0] = f"{genome}_{gene}{copy_number}" 
    return placements


if __name__ == "__main__":
    gene_directory = sys.argv[1]
    num_threads = int(sys.argv[2])
    out_file = os.path.join(gene_directory, "all_genomes.jplace")

    gene_files = [
        os.path.join(gene_directory, f)
        for f in sorted(os.listdir(gene_directory))
        if f.endswith(".jplace") and os.path.abspath(os.path.join(gene_directory, f)) != os.path.abspath(out_file)
    ]

    with open(gene_files[0], "r") as f:
        template = json.load(f)

    metadata = template["metadata"]
    metadata.pop("invocation", None)

    all_placements = []
    with Pool(num_threads) as p:
        for placements in p.map(read_gene_placements, gene_files):
            all_placements.extend(placements)

    metadata["num_queries"] = len(all_placements)
    combined = {
        "tree": template["tree"],
        "version": template["version"],
        "fields": template["fields"],
        "metadata": metadata,
        "placements": all_placements,
    }

    os.makedirs(os.path.dirname(os.path.abspath(out_file)), exist_ok=True)
    with open(out_file, "w") as out:
        json.dump(combined, out)