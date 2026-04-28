#!/bin/bash

# to merge all the EXP HiFi bams together for methylation analysis
TISSUE=Blood # Either 'Blood' or 'CEC'
PATHS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/exp${TISSUE}_jasmine_and_trgt_filenames.csv
# col1 = sample name
# col2 = TRGT files
# col3 = Jasmine files

OUT=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_exp${TISSUE}
TRGT_READS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/read_ids
PHASING=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/${TISSUE}
SUBSET_BAMS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/${TISSUE}_phased/merged


### merge all the TRGT files 
samtools merge $(cut ${PATHS} -f 2 -d "," | tail -n+2) -o ${OUT}/merged_hifi_exp${TISSUE}_trgt.bam
samtools index ${OUT}/merged_hifi_exp${TISSUE}_trgt.bam


### get the read names from above
samtools view ${OUT}/merged_hifi_exp${TISSUE}_trgt.bam | cut -f1 > ${TRGT_READS}/merged_hifi_exp${TISSUE}_trgt_spanning_reads.txt


### merge all the Jasmine files and then subset out the TRGT spanning reads to get full-length reads that span the entire repeat
samtools merge $(cut ${PATHS} -f 3 -d "," | tail -n+2) -o ${OUT}/merged_hifi_exp${TISSUE}_jasmine.bam
samtools index ${OUT}/merged_hifi_exp${TISSUE}_jasmine.bam

samtools view -h -N ${TRGT_READS}/merged_hifi_exp${TISSUE}_trgt_spanning_reads.txt -b -o ${OUT}/merged_hifi_exp${TISSUE}_trgt_jasmine.bam ${OUT}/merged_hifi_exp${TISSUE}_jasmine.bam
samtools index ${OUT}/merged_hifi_exp${TISSUE}_trgt_jasmine.bam


## extract sequences to make a FASTA file
samtools view ${OUT}/merged_hifi_exp${TISSUE}_trgt.bam | awk -F "\t" '{print $1","$10}' > ${OUT}/merged_hifi_exp${TISSUE}_trgt.csv


#======================================================================================================================================#
#= From here you need to pass the "${OUT}/merged_hifi_exp${TISSUE}_trgt.csv" into make_fasta.R to make the FASTA file before resuming =#
#======================================================================================================================================#


### extract CGG interrupted reads from fasta file
source /home/nchai/miniconda3/etc/profile.d/conda.sh
conda activate bbtools 

bbduk.sh in=${OUT}/merged_hifi_exp${TISSUE}_trgt.fasta out=${OUT}/uninterrupted.fa outm=${OUT}/interrupted.fa literal=CGG k=3 mm=f rcomp=f mcf=0.05

### Split by TRGT phasing
conda activate pacbio

# allele 1
samtools view -d AL:1 ${OUT}/merged_hifi_exp${TISSUE}_trgt.bam | \
    awk -F "\t" '{print $1}' > ${PHASING}/merged_hifi_exp${TISSUE}_reads_1.txt

samtools view \
    -h \
    -N ${PHASING}/merged_hifi_exp${TISSUE}_reads_1.txt \
    -b \
    -o ${SUBSET_BAMS}/merged_hifi_exp${TISSUE}_trgt_jasmine_1.bam \
    ${OUT}/merged_hifi_exp${TISSUE}_trgt_jasmine.bam

samtools index ${SUBSET_BAMS}/merged_hifi_exp${TISSUE}_trgt_jasmine_1.bam

# allele 0
samtools view -d AL:0 ${OUT}/merged_hifi_exp${TISSUE}_trgt.bam | \
    awk -F "\t" '{print $1}' > ${PHASING}/merged_hifi_exp${TISSUE}_reads_0.txt

samtools view \
    -h \
    -N ${PHASING}/merged_hifi_exp${TISSUE}_reads_0.txt \
    -b \
    -o ${SUBSET_BAMS}/merged_hifi_exp${TISSUE}_trgt_jasmine_0.bam \
    ${OUT}/merged_hifi_exp${TISSUE}_trgt_jasmine.bam

samtools index ${SUBSET_BAMS}/merged_hifi_exp${TISSUE}_trgt_jasmine_0.bam

# interrupted
samtools view \
    -h \
    -N ${OUT}/interrupted_read_ids.txt \
    -b \
    -o ${SUBSET_BAMS}/merged_hifi_exp${TISSUE}_trgt_jasmine_interrupted.bam \
    ${OUT}/merged_hifi_exp${TISSUE}_trgt_jasmine.bam

samtools index ${SUBSET_BAMS}/merged_hifi_exp${TISSUE}_trgt_jasmine_interrupted.bam