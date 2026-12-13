import sys
import os
import argparse


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--krepp_input", type=str, required = True, default = "")

    parser.add_argument("--sequences", type=str, required = True, default = "")
    parser.add_argument("--ref_direc", type=str, required = True, default = "")
    

    args = parser.parse_args()
    in_path = args.krepp_input
    sequences = args.sequences
    ref_direc = args.ref_direc
    add_info = args.add_info

    if os.path.exists(ref_direc) != True:
        os.mkdir(ref_direc)
    nfiles = []
    ## keep for now
    with open(f"{sequences}","r") as f:
    #with open("data/backbone.fa","r") as f:
        while True:
            head_line = f.readline()
            if head_line == "":
                break
            else:
                seq_id = head_line.strip().split(">")[-1]
                ## might need to determone the partition somehow instead of keeping it fixed
                genome = (seq_id).split("_")[0]
                sequence = f.readline()
                with open(f"{ref_direc}/{genome}.fa","a") as gf:
                    gf.write(f"{head_line}")
                    gf.write(sequence)
    import os
    with open(f"{in_path}","w") as ff:
        for file in os.listdir(f"{ref_direc}/"):
            ref = file.split(".")[0]
            ff.write(f"{ref}\t./{ref_direc}/{file}\n")
            #f.write(f"{ref}\t./data/ref_genomes_/{file}\n")

    '''
    with open("16S_test/backbone.fa","r") as f:
        while True:
            head_line = f.readline()
            if head_line == "":
                break
            else:
                genome = (head_line.strip().split(">")[-1]).split("_")[0]
                sequence = f.readline()
                with open(f"16S_test/ref_genomes/{genome}.fa","w") as gf:
                    gf.write(head_line)
                    gf.write(sequence)

    import os
    with open("16S_test/input.tsv","w") as f:
        for file in os.listdir("16S_test/ref_genomes/"):
            ref = file.split(".")[0]
            f.write(f"{ref}\t./ref_genomes/{file}\n")
    '''
