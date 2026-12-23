#!/bin/bash
set -e
set -o
set -u

FILES="$(cat sample_list.txt)"

for f in $FILES
do

sbatch -p gpu-g5 -N 1 -J cellbender --gpus-per-node=1 --wrap="./processed_scRNA/cellbender.sh ${f}"

done
