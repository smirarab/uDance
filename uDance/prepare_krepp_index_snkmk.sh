#!/bin/bash
##	$1: Directory of reference sequences
##	$2: Name of KREPP Index
##	$3: Intermediate Directory
##	$4: Additional info
##	$5: Newick Tree

set -euo pipefail
sequences_direc=$1
index=$2
tree=${4:-""}
intm_direc=${3:-"."}
#add_info=${5:-""}
kmer_len=${5:-25}
partitions=${6:-16}
num_proc=${7:-4}
num_threads=${8:-36}


#echo -e "Building KREPP Index w/ the following additonal info \n \t $add_info \t"
echo "Intermediate directory $intm_direc"
if [ ! -d $intm_direc ] ;then
	mkdir $intm_direc
fi


#if [ "$tree" != "" ]; then
#	echo "Pruning Tree and Setting up Backbone and Query"
#	nw_labels -I $tree  > $intm_direc/tree_leaves_$add_info.txt
#	grep -f $genomes $intm_direc/tree_leaves_$add_info.txt > $intm_direc/tree_matches_$add_info.txt
#	echo "number of backbone genomes on the tree: $(cat $intm_direc/tree_matches_$add_info.txt | wc -l)"
#fi


echo "Creating input file.."
python ~/Minderoo/build_krepp/prepare_input_tsv_file.py --sequences $sequences_direc --out $intm_direc/krepp_input.tsv

echo "Building the krepp index"
if [ "$tree" == "" ]; then
		seq 0 $(($partitions - 1)) | xargs -I{} -P $num_proc bash -c "krepp index  -k $kmer_len -w $kmer_len -o $index -i $intm_direc/krepp_input.tsv  --num-threads $num_threads --no-frac -m $partitions -r {}"
else
		seq 0 $(($partitions - 1)) | xargs -I{} -P $num_proc bash -c "krepp index -k $kmer_len -w $kmer_len -t $tree -o $index -i $input  --num-threads $num_threads --no-frac -m $partitions -r {}"
fi

#if [ "$tree" == "" ]; then
#	bash ~/Minderoo/build_krepp/run_krepp_partitions.sh $intm_direc/input_$add_info.tsv $index
#else
#	bash ~/Minderoo/build_krepp/run_krepp_partitions.sh $intm_direc/input_$add_info.tsv $index $tree
#fi
