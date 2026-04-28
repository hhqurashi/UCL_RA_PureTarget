#!/bin/bash

TARGET_COORDS=/home/nchai/NiuzhengChai/pure-target/data/hmmster_repeat_genotyping/gag.bed
CHR_SIZES=/home/nchai/NiuzhengChai/pure-target/data/hmmster_repeat_genotyping/chr_sizes.txt
REF=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/hg38.fa
OUT=/home/nchai/NiuzhengChai/pure-target/data/hmmster_repeat_genotyping/2_genotyping_results
INFILE=/home/nchai/NiuzhengChai/pure-target/data/hmmster_repeat_genotyping/1_tcf4_reads


for file in ${INFILE}/*.bam;
    do
        sample=$(basename ${file} | cut -d_ -f1 )
        echo "Genotyping ${sample}"

        hmmstr coordinates ${TARGET_COORDS} ${CHR_SIZES} ${REF} ${OUT}/${sample}_gag ${file} \
            --mapq_cutoff 60 \
            --cpus 16 \
            --flanking_size 30 \
            --mode pb \
            --peakcalling_method kde_throw_outliers

    done
