#!/bin/bash

# for calling methylation scores from mapped bams

jasmine=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/methylation
cpg_out=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4_cpgtools/ref_sites_only/cec
ref=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/hg38.fa
subset_jasmine_bams=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/cec_phased/per-sample
dmr_results=/home/nchai/NiuzhengChai/pure-target/output/methbat_dmr
dmr_data=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/5_dmr


### 1. Skip the Jasmine calling since Anita has done it already


### 2. CpGtools to convert Jasmine output to Bed files
for bam in ${subset_jasmine_bams}/*.bam;
    do   
    
        sample=$(basename "${bam}" | cut -d "." -f 1)

        echo "${sample}"
        mkdir -p ${cpg_out}/${sample}

        aligned_bam_to_cpg_scores \
            --bam ${bam} \
            --pileup-mode model \
            --modsites-mode reference \
            --min-coverage 4 \
            --min-mapq 1 \
            --output-prefix ${cpg_out}/${sample}/${sample}_cpg \
            --threads 4 \
            --ref ${ref}
        
        gunzip ${cpg_out}/${sample}/*.combined.bed.gz

    done


### 3a. Differential methylation analysis with MethBat signature
methbat signature \
    --threads 8 \
    --baseline-category control \
    --compare-category case \
    --input-collection ${dmr_data}/methbat_collection_nEXP_vs_EXP.csv \
    --output-prefix ${dmr_results}/signature/minCpG-5_maxGap-500_targetConf-0.9/meth_sig_expCEC_nexp_vs_exp \
    --min-cpgs 5 \
    --max-gap 500 \
    --min-delta 0.2 \
    --min-sample-frac 0.8 \
    --min-zscore 5 \
    --target-confidence 0.90