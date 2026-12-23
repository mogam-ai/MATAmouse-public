#!/bin/bash
set -e
set -o
set -u

echo "Processing $1"
cd $1

cellbender remove-background \
  --cuda \
  --input ./processed_scRNA/$1/outs/raw_feature_bc_matrix.h5 \
  --output ../cellbender/$1_cellbender.h5 \
  --expected-cells 10000 \
  --total-droplets-included 25000 \
  --fpr 0.01 \
  --epochs 150

cd ../

echo "done $1"
