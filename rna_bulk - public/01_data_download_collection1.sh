#!/bin/bash


#---------------------------------------------------------------------------
######### 1. [Collect1] 
#---------------------------------------------------------------------------

# metadata.list.all.txt - metadata for all GSE data with srr_id, gsm_id, pair/single condition, use condition
# CSV file path
CSV_FILE="./metadata.list.all.txt"

# URL for downloading 
BASE_URL="ftp://ftp.sra.ebi.ac.uk/vol1/fastq"


# read CSV file by line
while IFS=',' read -r col0 col1 col2 col3 col4 col5 ; do
        gseid=$col1
        srrid=$col2
        pair="PAIRED"

        # formation of gseid directory 
       # mkdir -p "${gseid:1:9}"

     # URL download depending on PAIRED condition
    if [[ "${#srrid}" == 10 ]] && [[ "${$gseid}" == 9 ]]; then
          if [[ "${col4:1:6}" == "$pair" ]]; then
              # URL formation of PAIRED file
              file_url_1="${BASE_URL}/${srrid:1:6}/00${srrid: -2:1}/${srrid:1:10}/${srrid:1:10}_1.fastq.gz"
              file_url_2="${BASE_URL}/${srrid:1:6}/00${srrid: -2:1}/${srrid:1:10}/${srrid:1:10}_2.fastq.gz"
              file_1="${gseid:1:9}/${srrid:1:10}_1.fastq.gz"
              file_2="${gseid:1:9}/${srrid:1:10}_2.fastq.gz"

              # conduct download 
              wget -O "$file_1" -r -N -c "$file_url_1"
              wget -O "$file_2" -r -N -c "$file_url_2"
          else
              # URL formation of SINGLE file
              file_url_s="${BASE_URL}/${srrid:1:6}/00${srrid: -2:1}/${srrid:1:10}/${srrid:1:10}.fastq.gz"
              file_s="${gseid:1:9}/${srrid:1:10}.fastq.gz"
              wget -O "$file_s" -r -N -c "$file_url_s"
          fi
    elif [[ "${#srrid}" == 10 ]] && [[ "${$gseid}" == 8 ]]; then
          if [[ "${col4:1:6}" == "$pair" ]]; then
              file_url_1="${BASE_URL}/${srrid:1:6}/00${srrid: -2:1}/${srrid:1:10}/${srrid:1:10}_1.fastq.gz"
              file_url_2="${BASE_URL}/${srrid:1:6}/00${srrid: -2:1}/${srrid:1:10}/${srrid:1:10}_2.fastq.gz"
              file_1="${gseid:1:8}/${srrid:1:10}_1.fastq.gz"
              file_2="${gseid:1:8}/${srrid:1:10}_2.fastq.gz"

              wget -O "$file_1" -r -N -c "$file_url_1"
              wget -O "$file_2" -r -N -c "$file_url_2"
          else
              file_url_s="${BASE_URL}/${srrid:1:6}/00${srrid: -2:1}/${srrid:1:10}/${srrid:1:10}.fastq.gz"
              file_s="${gseid:1:8}/${srrid:1:10}.fastq.gz"
              wget -O "$file_s" -r -N -c "$file_url_s"
          fi
    else
      if [[ "${col4:1:6}" == "$pair" ]]; then
          # URL formation of PAIRED file
          file_url_1="${BASE_URL}/${srrid:1:6}/0${srrid: -3:2}/${srrid:1:11}/${srrid:1:11}_1.fastq.gz"
          file_url_2="${BASE_URL}/${srrid:1:6}/0${srrid: -3:2}/${srrid:1:11}/${srrid:1:11}_2.fastq.gz"

          file_1="${gseid:1:9}/${srrid:1:11}_1.fastq.gz"
          file_2="${gseid:1:9}/${srrid:1:11}_2.fastq.gz"

          # conduct download
          wget -O "$file_1" -r -N -c "$file_url_1"
          wget -O "$file_2" -r -N -c "$file_url_2"
      else
          # URL formation of SINGLE file
          file_url_s="${BASE_URL}/${srrid:1:6}/0${srrid: -3:2}/${srrid:1:11}/${srrid:1:11}.fastq.gz"
          file_s="${gseid:1:9}/${srrid:1:11}.fastq.gz"
          wget -O "$file_s" -r -N -c "$file_url_s"
      fi
    fi


done < "$CSV_FILE"
