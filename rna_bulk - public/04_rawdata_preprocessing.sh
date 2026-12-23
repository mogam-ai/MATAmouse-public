#!/bin/bash

# main processing codes to align fastq file from FASTQC to RSEM quantification_2025.04_Baek yoomi

if [ -f "${outdrsem}/${srrid}.genes.results" ];then
        echo "$srrid is already done"
        continue
fi


######################################################################
### FASTQC
######################################################################
# option info
# http://manpages.ubuntu.com/manpages/xenial/man1/fastqc.1.html
#if [ -s "${outqc}/${srrid}_fastqc.zip" ];then
#    echo "${srrid}_fastqc.zip is already made"
#elif [ -s "${outtrim}/${srrid}_1_fastqc.zip" ] && [ -s "${outtrim}/${srrid}_2_fastqc.zip" ];then
#    echo "${srrid}_1_fastqc.zip and ${srrid}_2_fastqc.zip are already made"
#else
    if [ "${endv}" == 'SINGLE' ];then
        file=$ind/${srrid}.fastq.gz
        echo ${file}
        ${qc_dir}/fastqc -f fastq --threads 15 -o ${outqc} ${file}
    else
        file_1=$ind/${srrid}_1.fastq.gz
        file_2=$ind/${srrid}_2.fastq.gz
        echo ${file_1}
        echo ${file_2}
        ${qc_dir}/fastqc -f fastq --threads 15 -o ${outqc} ${file_1}
        ${qc_dir}/fastqc -f fastq --threads 15 -o ${outqc} ${file_2}

        echo "***************${srrid} done 1 fastqc***************"
     fi


######################################################################
### Trim Galore
######################################################################

# single end

#if [ -s "${outtrim}/${srrid}_trimmed.fq.gz" ];then
#   echo "${srrid}_trimmed.fq.gz is already made"
#else 
if [ "${endv}" == 'SINGLE' ];then
        echo $endv
        sample=$ind/${srrid}.fastq.gz
        echo "$sample"
        name=$(basename "$sample")
        filename="${name%.*}"
        echo "$filename"
        ${tgar_dir}/trim_galore --phred33 --quality 20 --length 50 --output_dir $outtrim $sample
fi


# paired end
#if [ -s "${outtrim}/${srrid}_1_val_1.fq.gz" ] && [ -s "${outtrim}/${srrid}_2_val_2.fq.gz" ];then
#   echo "${srrid}_1_val_1.fq.gz and ${srrid}_2_val_2.fq.gz are already made"
#else 
if [ "${endv}" == 'PAIRED' ];then
        echo $endv
        sample=$ind/${srrid}_1.fastq.gz
        echo "$sample"
        name=$(basename "$sample")
        filename="${name%_1*}"
        echo "$filename"
        inf1=${ind}/${filename}"_1.fastq.gz"
        inf2=${ind}/${filename}"_2.fastq.gz"
        echo "$inf1"
        echo "$inf2"
        ${tgar_dir}/trim_galore --paired --phred33 --quality 20 --length 50 --output_dir $outtrim $inf1 $inf2

fi
wait
echo "***************${srrid} done 2 trimgalore***************"

######################################################################
### FASTQC
######################################################################
# option info
# http://manpages.ubuntu.com/manpages/xenial/man1/fastqc.1.html
#if [ -s "${outqc}/${srrid}_trimmed_fastqc.zip" ];then
#     echo "${srrid}_trimmed_fastqc.zip is already made"
#elif [ -s "${outtrim}/${srrid}_1_val_1_fastqc.zip" ] && [ -s "${outtrim}/${srrid}_2_val_2_fastqc.zip" ];then
#     echo "${srrid}_1_val_1_fastqc.zip and ${srrid}_2_val_2_fastqc.zip are already made"
#else
if [ "${endv}" == 'SINGLE' ];then
         file=$outtrim/${srrid}_trimmed.fq.gz
         echo ${file} 
         ${qc_dir}/fastqc -f fastq --threads 15 -o ${outqc} ${file}
else
         file_1=$outtrim/${srrid}_1_val_1.fq.gz
         file_2=$outtrim/${srrid}_2_val_2.fq.gz
         echo ${file_1} 
         echo ${file_2}
         ${qc_dir}/fastqc -f fastq --threads 15 -o ${outqc} ${file_1}
         ${qc_dir}/fastqc -f fastq --threads 15 -o ${outqc} ${file_2}

         echo "***************${srrid} done 2 trimmed fastqc***************"
fi


#####################################################################
### Run STAR
#####################################################################

#num_threads_star=5

# single end
star_file="$outtrim/${srrid}.star/Aligned.toTranscriptome.out.bam"
#if [ -s "$star_file" ]; then
#    echo "$star_file is alreadly exist"
#else 
if [ "${endv}" == 'SINGLE' ];then
        echo $endv
        sample=$outtrim/${srrid}_trimmed.fq.gz
        echo "$sample"
        name=$(basename "$sample")
        filename=${outtrim}/"${name%_*}"
        echo "$filename"
        mkdir -p ${filename}.star
        STAR --genomeDir ${star_index} \
        --sjdbGTFfile ${gtffile} \
        --runThreadN 10 \
        --readFilesIn ${sample} \
        --readFilesCommand zcat \
        --quantMode TranscriptomeSAM \
        --twopassMode Basic \
        --genomeLoad NoSharedMemory \
        --outFilterMatchNminOverLread 0.33 \
        --outFilterScoreMinOverLread 0.33 \
        --outSAMtype BAM Unsorted \
        --outSAMunmapped None \
        --outFileNamePrefix ${filename}.star/
        # --runThreadN 15 \
        # --outFilterMultimapNmax 10 \
        # --outFilterMismatchNmax 10 \
        # --outSAMtype BAM Unsorted \
        # --quantMode TranscriptomeSAM \
        # --genomeLoad NoSharedMemory \
        # --outFilterMatchNminOverLread 0.33 \
        # --outFilterScoreMinOverLread 0 \
else
        echo $endv
        sample=$outtrim/${srrid}_1_val_1.fq.gz
        echo "$sample"
        name=$(basename "$sample")
        filename=${outtrim}/"${name%_1_val*}"
        echo "$filename"
        mkdir -p ${filename}.star
        STAR --genomeDir ${star_index} \
        --runThreadN 10 \
        --sjdbGTFfile ${gtffile} \
        --readFilesIn ${filename}_1_val_1.fq.gz ${filename}_2_val_2.fq.gz \
        --readFilesCommand zcat \
        --quantMode TranscriptomeSAM \
        --twopassMode Basic \
        --genomeLoad NoSharedMemory \
        --outFilterMatchNminOverLread 0.33 \
        --outFilterScoreMinOverLread 0.33 \
        --outSAMtype BAM Unsorted \
        --outSAMunmapped None \
        --outFileNamePrefix ${filename}.star/
fi


######################################################################
### RSEM Quantification
######################################################################
###  RSEM : toTranscriptome !!

num_threads_rsem=5

# single end

if [ "${endv}" == 'SINGLE' ];then
  echo $endv
  sample=$outtrim/${srrid}.star/Aligned.toTranscriptome.out.bam
  echo ${sample}
  dir1="$(dirname $sample)"
  dir1="${dir1%.*}"
  filename="${outdrsem}/$(basename $dir1)"
  #if [ -s "$filename.genes.results" ];then
  #     echo "$(basename $dir1) is already done"
  #     continue
  #fi 
  echo ${filename}
  mkdir $filename
  ${rsem_dir}/rsem-calculate-expression --num-threads ${num_threads_rsem} --time --alignments --no-bam-output \
  ${sample} ${rsem_index}/index ${filename}
fi

if [ "${endv}" == 'PAIRED' ];then
  echo $endv
  sample=$outtrim/${srrid}.star/Aligned.toTranscriptome.out.bam
  echo ${sample}
  dir1="$(dirname $sample)"
  dir1="${dir1%.*}"
  filename="${outdrsem}/$(basename $dir1)"
  #if [ -s "$filename.genes.results" ];then
  #     echo "$(basename $dir1) is already done"
  #     continue
  #fi
  echo ${filename}
  mkdir $filename
  ${rsem_dir}/rsem-calculate-expression --num-threads ${num_threads_rsem} --time --alignments --paired-end --no-bam-output \
  ${sample} ${rsem_index}/index ${filename}
fi

echo "***************${srrid} done 5 rsem***************"
