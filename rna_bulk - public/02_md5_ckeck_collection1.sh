#!/bin/bash

# metadata.list.all.txt - metadata for all GSE data with srr_id, gsm_id, pair/single condition, use condition

CSV_FILE="./rawdata_RNA/metadata.list.all.txt"
gseinfo=./rawdata_RNA/metadata.list.all.txt
srr_url="https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?filetype=run&location-type=forced&location=s3.us-east-1&accept-charges=aws&acc="
dir="./rawdata_RNA/$GSE"
OUTPUT_FILE="md5_results.txt"

echo "MD5 Checksum Results" > $OUTPUT_FILE
echo "====================" >> $OUTPUT_FILE



while read -r GSE srrid gsmid endv use ; do
  echo "Processing $GSE $srrid $gsmid $endv $use"
  export srrid GSE endv
#  read GSE srrid gsmid endv use < <(sed $gsmid'!d' $gseinfo)
#  echo "Processing $GSE $srrid $gsmid $endv $use"    

# downloaded SRA file name
  if [[ $endv == 'SINGLE' ]]; then
    MD5_CHECKSUM=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${srrid}&result=read_run&fields=fastq_md5" | tail -n 1)
    MD5=$(echo $MD5_CHECKSUM | awk '{print $2}')
    echo "Expected MD5 checksum for $srrid file: $MD5" >> $OUTPUT_FILE

    FILE="./rawdata_RNA/$GSE/$srrid.fastq.gz"

    # calculate MD5 checksum
    CALCULATED_MD5=$(md5sum $FILE | awk '{ print $1 }')
    echo "Calculated MD5 checksum for $srrid file: $CALCULATED_MD5" >> $OUTPUT_FILE

# MD5 checksum comparison
    if [ "$MD5" == "$CALCULATED_MD5" ]; then
      echo "MD5 checksum verification passed for $srrid file." >> $OUTPUT_FILE
    else
      echo "MD5 checksum verification failed for $srrid file." >> $OUTPUT_FILE
    fi
  else
    MD5_CHECKSUM=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${srrid}&result=read_run&fields=fastq_md5" | tail -n 1)
    MD5_1=$(echo $MD5_CHECKSUM | awk '{print $2}' | awk -F';' '{print $1}')
    MD5_2=$(echo $MD5_CHECKSUM | awk '{print $2}' | awk -F';' '{print $2}')
    echo "Expected MD5 checksum for $srrid file_1: $MD5_1" >> $OUTPUT_FILE
    echo "Expected MD5 checksum for $srrid file_2: $MD5_2" >> $OUTPUT_FILE

    FILE_1="./rawdata_RNA/$GSE/${srrid}_1.fastq.gz"
    FILE_2="./rawdata_RNA/$GSE/${srrid}_2.fastq.gz"

    CALCULATED_MD5_1=$(md5sum $FILE_1 | awk '{ print $1 }')
    echo "Calculated MD5 checksum for $srrid file_1 : $CALCULATED_MD5_1" >> $OUTPUT_FILE
    CALCULATED_MD5_2=$(md5sum $FILE_2 | awk '{ print $1 }')
    echo "Calculated MD5 checksum for $srrid file_2 : $CALCULATED_MD5_2" >> $OUTPUT_FILE
         
# MD5 checksum comparison
    if [ "$MD5_1" == "$CALCULATED_MD5_1" ] && [ "$MD5_2" == "$CALCULATED_MD5_2" ]; then
      echo "MD5 checksum verification passed for $srrid file_1 & SRA file_2." >> $OUTPUT_FILE
    else
      echo "MD5 checksum verification failed for $srrid file_1 or SRA file_2." >> $OUTPUT_FILE
    fi  
  fi   

done < "$CSV_FILE" 
