#!/bin/bash

CSV_FILE="./rawdata_RNA/metadata.list.new.select.use.txt"


while read -r GSE srrid gsmid endv use ; do
  echo "Processing $GSE $srrid $gsmid $endv $use"
  export srrid GSE endv

 # read GSE srrid gsmid endv use < <(sed $gsmid'!d' $gseinfo)

 # echo "Processing $GSE $srrid $gsmid $endv $use"
 # export srrid GSE endv

  srr_url="https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?filetype=run&location-type=forced&location=s3.us-east-1&accept-charges=aws&acc="
  down_url="https://sra-download.ncbi.nlm.nih.gov/traces/sra62/SRR"
  base="./rawdata_RNA"
  dir="${base}/${GSE}/SRA"

  mkdir -p ${dir}
# URL에서 JSON 데이터 가져오기
  curl "${srr_url}${srrid}" -o ${dir}/response.${srrid}.json

# JSON 데이터에서 MD5 체크섬 추출
  MD5_CHECKSUM=$(jq -r '.result[0].files[0].md5' ${dir}/response.${srrid}.json)
  echo "Expected MD5 checksum for SRA file: $MD5_CHECKSUM"

#SRA_FILE="${dir}/${srrid}"

#curl -L --fail --retry 5 --retry-delay 2 \
#  -o "$SRA_FILE" "${down_url}/00${srrid:3:4}/${srrid}"

#CALCULATED_MD5=$(md5sum "$SRA_FILE" | awk '{print $1}')

#if [ "$MD5_CHECKSUM" == "$CALCULATED_MD5" ]; then
#  fastq-dump --split-files --outdir "$dir" "$SRA_FILE"
#else
#  echo "MD5 checksum verification failed."
#  ls -lh "$SRA_FILE"
#  file "$SRA_FILE"
 # head -c 200 "$SRA_FILE"; echo
#fi


# Name of the downloaded SRA file
  SRA_FILE=$srrid
  SRA_URL="https://sra-pub-run-odp.s3.amazonaws.com/sra/${srrid}/${srrid}"
# Download the file
  curl -O "${down_url}/00${srrid:3:4}/${srrid}" > ${dir}/$srrid

# Calculate the MD5 checksum of the downloaded SRA file
  CALCULATED_MD5=$(md5sum ${dir}/$SRA_FILE | awk '{ print $1 }')
  echo "Calculated MD5 checksum for SRA file: $CALCULATED_MD5"

# Compare the calculated MD5 checksum with the expected checksum
  if [ "$MD5_CHECKSUM" == "$CALCULATED_MD5" ]; then
    echo "MD5 checksum verification passed for SRA file."
    echo "split SRA file into fastq file."
    fastq-dump --split-files --outdir $dir $SRA_FILE
  else
    echo "MD5 checksum verification failed for SRA file."
  fi

# Convert the SRA file to FASTQ format
#  fastq-dump --split-files --outdir $dir $SRA_FILE

done < "$CSV_FILE"

