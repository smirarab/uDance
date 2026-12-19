#!/usr/bin/env bash
##	$1: Directory of reference sequences
##	$2: Name of KREPP Index
##	$3: Intermediate Directory
##	$4: Additional info
##	$5: Newick Tree

set -euo pipefail
sequences_in=$1
index=$2
kmer_len=${3:-25}
min_len=${4:-25}
partitions=${5:-16}
num_proc=${6:-4}
num_threads=${7:-36}


seq 0 $((partitions-=1)) | xargs -I{} -P $num_proc bash -c "krepp index  -k $kmer_len -w $kmer_len -o $index -i $sequences_in --num-threads $num_threads --no-frac -m $partitions -r {}"

