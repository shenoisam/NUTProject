#!/bin/bash
# Author: Sam Shenoi
# Description: This file create a pipeline for data analysis

# Constants
MIN_GENESET_SIZE=3
MAX_GENESET_SIZE=5
MIN_PATHWAYS=2
MAX_PATHWAYS=3
NUM_PERMUTATIONS=100

# Set up the python environment

source multi-dendrix/venv/bin/activate


# Start by converting the cleaned data from cBioPortal into matrix
python3 datamatrixmaker.py -f $2 -g $1

mkdir -p multisets/$2
cd multi-dendrix
# Run Multidendrix on the resulting files
for ((i=$MIN_GENESET_SIZE; i<=$MAX_GENESET_SIZE; i++)); do
    for ((y=$MIN_PATHWAYS; y<=$MAX_PATHWAYS; y++)); do
        python3 run_multi_dendrix_mcmc.py -m ../matrix/$2.md -k $i -t $y -o ../multiresults/$2$i.$y.tsv -p $NUM_PERMUTATIONS
        python3 ../cleanmultioutput.py -i ../multiresults/$2$i.$y.tsv -o ../multisets/$2/$i.$y.txt
        done
    done

cd ..


