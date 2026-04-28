#!/usr/bin/env bash
set -euo pipefail

BAM=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/mapped_bam
OUT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/methylation
REF=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/refs/hg38.fa

JASMINE=/home/aszabo/bin/jasmine
GATK=/home/aszabo/bin/gatk-4.2.4.1/gatk
WHATSHAP=whatshap
CPG_TOOLS=/home/aszabo/bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/bin/aligned_bam_to_cpg_scores
CPG_MODEL=/home/aszabo/bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/models/pileup_calling_model.v1.tflite
METHBAT=/home/aszabo/bin/methbat-v0.13.3-x86_64-unknown-linux-gnu/methbat

for bam in ${BAM}/*/*.bam
do
    sample_name=$( basename "$bam" | cut -f1 -d'.' | cut -f2- -d'_' )
    sample_dir=$( echo "$bam" | cut -f9 -d'/' )

    mkdir -p ${OUT}/${sample_dir}/{jasmine,CpGtools,vcf,phased_bam,haplo_Methbat}

    echo -e "Processing ${sample_name}"

    # jasmine
    ${JASMINE} "$bam" "${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam" -j 0
    samtools index "${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam"

    # phasing prerequisites + variant calls from 5mC BAM
    ${GATK} HaplotypeCaller \
        -R ${REF} \
        -I ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam \
        -O ${OUT}/${sample_dir}/vcf/${sample_name}.5mc.vcf

    # phase SNPs and tag reads by haplotype
    ${WHATSHAP} phase \
        -o ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf \
        --reference=${REF} \
        ${OUT}/${sample_dir}/vcf/${sample_name}.5mc.vcf \
        ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam

    bgzip -f ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf
    tabix -f -p vcf ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf.gz

    ${WHATSHAP} haplotag \
        -o ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam \
        --reference=${REF} \
        ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf.gz \
        ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam

    samtools index ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam

    # CpG-tools (count mode, on phased BAM)
    ${CPG_TOOLS} \
        --bam ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam \
        --output-prefix ${OUT}/${sample_dir}/CpGtools/count_${sample_name} \
        --model ${CPG_MODEL} \
        --pileup-mode 'count'

    # MethBat segmentation with haplotype mode
    ${METHBAT} segment \
        --enable-haplotype-segmentation \
        --enable-nodata-segments \
        --input-prefix  ${OUT}/${sample_dir}/CpGtools/count_${sample_name} \
        --output-prefix ${OUT}/${sample_dir}/haplo_Methbat/count_${sample_name}

done