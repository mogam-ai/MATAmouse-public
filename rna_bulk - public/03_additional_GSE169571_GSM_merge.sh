#!/bin/bash

# metadata.list.GSE169571.txt - metadata list of GSE169571 samples  
# file path
metadata_file="./rawdata_RNA/metadata.list.GSE169571.txt"

# group the file from the GSM id
declare -A gsm_groups

while read -r line; do
            read -r gse srr gsm paired use <<< "$line"

  # group the SRR sample by the GSM id

  if [[ -n "$gsm" && -n "$srr" ]]; then
    gsm_groups["$gsm"]+="$srr "
  fi
done < "$metadata_file"

# merge FASTQ file by GSM id
for gsm in "${!gsm_groups[@]}"; do
  forward_files=()
  reverse_files=()

  # addition of the file path to each SRR id
  for srr in ${gsm_groups["$gsm"]}; do
    forward_files+=("${srr}_1.fastq.gz")
        reverse_files+=("${srr}_2.fastq.gz")
          done

            # merge files
  cat "${forward_files[@]}" > "${gsm}_1.fastq.gz"
  cat "${reverse_files[@]}" > "${gsm}_2.fastq.gz"

  echo "Merged files for GSM $gsm into ${gsm}_1.fastq.gz and ${gsm}_2.fastq.gz"
done
