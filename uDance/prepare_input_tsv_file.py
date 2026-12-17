import sys
import os
import argparse

if __name__ == "__main__":
    '''
    directory for sequences
    output file path
    '''
    parser = argparse.ArgumentParser()
    parser.add_argument("--sequences", type = str, required = True, default = "")
    parser.add_argument("--out", type = str, required = True, default = "")
    
    args = parser.parse_args()
    sequences = args.sequences
    out_file = args.out

    with open(f"{out_file}","w") as ff:
        for file in os.listdir(f"{sequences}/"):
            ref = file.split(".")[0]
            ff.write(f"{ref}\t./{sequences}/{file}\n")





