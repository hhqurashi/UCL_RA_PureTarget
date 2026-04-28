#!/bin/bash

### to extract TRGT-spanning reads from Jasmine outputs on a per-sample basis

SUBSET_BAMS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/cec_phased/per-sample
ALLELE=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/cec
CSV=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/f35t.csv


## 1. Split TRGT reads by allele (this part might need manual correction)

while read p;
    do
        sample=$(echo ${p} | cut -f 1 -d ",")
        trgt=$(echo ${p} | cut -f 2 -d ",")
        jasmine=$(echo ${p} | cut -f 3 -d ",")
        
        # Separate reads based on TRGT phasing
        samtools view -d AL:0 ${trgt} | \
            awk -F "\t" '{print $1}' > ${ALLELE}/${sample}_reads_0.txt

        samtools view -d AL:1 ${trgt} | \
            awk -F "\t" '{print $1}' > ${ALLELE}/${sample}_reads_1.txt

        # allele 1
        samtools view \
            -N ${ALLELE}/${sample}_reads_1.txt \
            -b \
            -o ${SUBSET_BAMS}/${sample}_1.bam \
            ${jasmine}

        samtools index ${SUBSET_BAMS}/${sample}_1.bam

        # allele 0
        samtools view \
            -N ${ALLELE}/${sample}_reads_0.txt \
            -b \
            -o ${SUBSET_BAMS}/${sample}_0.bam \
            ${jasmine} 

        samtools index ${SUBSET_BAMS}/${sample}_0.bam

        # expanded reads with interruptions
        # samtools view \
        #     -N ${MERGED}/interrupted_read_ids.txt \
        #     -b \
        #     -o ${SUBSET_BAMS}/${sample}_expInt.bam \
        #     ${jasmine} 

        # samtools index ${SUBSET_BAMS}/${sample}_expInt.bam

    done <${CSV}
