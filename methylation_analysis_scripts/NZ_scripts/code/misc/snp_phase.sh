#!/bin/bash

# for phasing mapped bams with HiPhase (mapped_bams -> jasmine -> HaplotypeCaller -> HiPhase -> CpGtools)

mapped_bams=/home/nchai/NiuzhengChai/pure-target/data/tmp_dmpk
jasmineOut=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/1_jasmine
phased=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3-chr18_hiphase
ref=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/hg38.fa
# ref=/home/nchai/NiuzhengChai/pure-target/data/sarah_dmpk_methylation_pipeline/human_GRCh38_no_alt_analysis_set/human_GRCh38_no_alt_analysis_set.fasta
hapOut=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/2_haplotypecaller
# snps=/home/nchai/NiuzhengChai/pure-target/data/phasing_snps.tsv
paths=/home/nchai/projects/pure-target/vcfs.txt
all_snps=/home/nchai/NiuzhengChai/pure-target/data/all_snps.vcf.gz
csv=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3-chr18_hiphase/tmp/cleaned.csv

### 1. Jasmine moved to another file

### 2. HaplotypeCaller

for file in ${jasmineOut}/*/*.bam;
    do
        sample=$(basename ${file} | cut -d. -f1 )
        
        if [ -e ${file}.bai ];
            then 
                echo "Bam file already indexed"
            else
                samtools index ${file}
        fi

        if [ -e ${hapOut}/${sample} ];
            then
                echo "skip"
            else                
                mkdir ${hapOut}/${sample}
                
                docker run --rm -v /home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline:/gatk/my_data broadinstitute/gatk:4.6.1.0 ./gatk --java-options "-Xms6G -Xmx16G" HaplotypeCaller  \
                -R my_data/hg38.fa \
                -I my_data/1_jasmine/${sample}/${sample}.5mc.bam \
                -O my_data/2_haplotypecaller/${sample}/${sample}.HaplotypeCaller.vcf \
                --adaptive-pruning \
                --native-pair-hmm-threads 16
        fi
        
    done


# 2b. Zip and index haplotypecaller files
for vcf in ${hapOut}/mapped_blood_sample_35_TS_37932_UCL_June_2025/*.vcf;
    do
        echo "${vcf}"
        bgzip -@ 8 ${vcf}
        tabix -p vcf ${vcf}.gz
    done

# rm -rf ${mapped_bams}
## check if Christina's 7 snps are picked up by HaplotypeCaller
# for vcf in ${hapOut}/*/*.vcf.gz;
#     do
#         bcftools view -R ${snps} ${vcf} -Ov -o ${vcf}.phasing_snps.vcf
#     done

# for vcf in /home/nchai/NiuzhengChai/pure-target/data/tmp/check_known_snps/vcf/*;
#     do
#         sample=$(basename ${vcf} | cut -d. -f1 )
#         bcftools norm -m + ${vcf} -Ou | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%AD\t%GQ\n]' > /home/nchai/NiuzhengChai/pure-target/data/tmp/check_known_snps/txt/${sample}_snps.txt
#     done



while read p;
    do
        sample=$(echo ${p} | cut -f 1 -d "," | cut -d/ -f11 | cut -d. -f1 )
        bam=$(echo ${p} | cut -f 1 -d ",")

        samtools view -h ${bam} chr18:55584812-55589725 | samtools addreplacerg -r "ID:${sample}" -o ${phased}/tmp/chr18_bams/${sample}.bam - 

        samtools index ${phased}/tmp/chr18_bams/${sample}.bam

    done <${csv}




bcftools merge -r chr18:55584812-55589725 -Oz -o ${all_snps} --force-samples --file-list ${paths} -m none --threads 16
bcftools index ${all_snps}

# bcftools view -v snps -s CZ_PureTRGT_1 ${all_snps} -Oz -o ${phased}/tmp/tmp.vcf.gz
# bcftools index -f ${phased}/tmp/tmp.vcf.gz

# 3 HiPhase

# while read p;
#     do
#         sample=$(echo ${p} | cut -f 1 -d "," | cut -d/ -f11 | cut -d. -f1 )
#         bam=$(echo ${p} | cut -f 1 -d ",")
#         vcf=$(echo ${p} | cut -f 2 -d ",") # trgt vcf
#         label=$(samtools samples ${bam} | awk -F "\t" '{print $1}')

#         echo "${label}" > ${phased}/tmp/name.txt

#         bcftools view -v snps -s noAMP76JA_UCL_8plex_2 ${all_snps} -Oz -o ${phased}/tmp/tmp.vcf.gz
#         bcftools index -f ${phased}/tmp/tmp.vcf.gz
 
#         # bcftools reheader -s ${phased}/tmp/name.txt ${phased}/tmp/template.vcf.gz > ${phased}/tmp/tmp.vcf.gz # snp vcf
#         # bcftools index -f ${phased}/tmp/tmp.vcf.gz

#         if [ -e ${phased}/${sample} ];
#             then
#                 echo "skip"
#             else                
#                 mkdir ${phased}/${sample}
                
#                 hiphase \
#                     --bam ${bam} \
#                     --output-bam ${phased}/${sample}/${sample}.haptag_chr18.bam \
#                     --vcf ${phased}/tmp/tmp.vcf.gz \
#                     --vcf ${vcf} \
#                     --reference ${ref} \
#                     --output-vcf ${phased}/${sample}/${sample}.haptag_chr18_1.vcf.gz \
#                     --output-vcf ${phased}/${sample}/${sample}.haptag_chr18_2.vcf.gz \
#                     --summary-file ${phased}/${sample}/${sample}_summary_chr18.csv \
#                     --haplotag-file ${phased}/${sample}/${sample}_haplotag_chr18.csv \
#                     --threads 16 \
#                     --min-mapq 5 \
#                     --min-matched-alleles 2 \
#                     --min-spanning-reads 1 \
#                     --phase-singletons 
#         fi

#     done <${csv}




# for file in ${jasmineOut}/*/*.bam;
#     do
#         echo "$file"
#         sample=$(basename ${file} | cut -d. -f1 )
#         label=$(samtools samples ${file} | awk -F "\t" '{print $1}')        

#         bcftools view -v snps -s ${label} ${all_snps} -Oz -o ${phased}/tmp/${sample}.vcf.gz
#         bcftools index -f ${phased}/tmp/${sample}.vcf.gz

#         if [ -e ${phased}/${sample} ];
#             then
#                 echo "skip"
#             else                
#                 mkdir ${phased}/${sample}
                
#                 hiphase \
#                     --bam ${file} \
#                     --output-bam ${phased}/${sample}/${sample}.haptag_chr18.bam \
#                     --vcf ${phased}/tmp/${sample}.vcf.gz \
#                     --reference ${ref} \
#                     --output-vcf ${phased}/${sample}/${sample}.haptag_chr18.vcf.gz \
#                     --summary-file ${phased}/${sample}/${sample}_summary_chr18.csv \
#                     --haplotag-file ${phased}/${sample}/${sample}_haplotag_chr18.csv \
#                     --threads 16 \
#                     --min-mapq 5 \
#                     --min-matched-alleles 2 \
#                     --min-spanning-reads 1 \
#                     --phase-singletons 
#         fi
#     done



# hiphase \
#     --bam /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/c15_chr18_captureRegion.bam \
#     --output-bam /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/test_phased.bam \
#     --vcf /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/all_snps.vcf.gz \
#     --vcf /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/sorted_trgt_sample_4_CH_2199_PB_Oct.vcf.gz \
#     --reference ${ref} \
#     --output-vcf /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/out.test.vcf.gz \
#     --output-vcf /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/out2.test.vcf.gz\
#     --summary-file /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/test_phase.summmary.csv \
#     --haplotag-file /home/nchai/NiuzhengChai/pure-target/data/phaseChr18/test_phase.haplotag_gq20.csv \
#     --threads 16 \
#     --min-mapq 5 \
#     --min-matched-alleles 2 \
#     --min-spanning-reads 1 \
#     --phase-singletons 



# # make master-list of snps from all samples:
# paths=/home/nchai/projects/pure-target/vcfs.txt
# tmp=/home/nchai/NiuzhengChai/pure-target/data/phaseChr18/tmp.vcf.gz
# output=/home/nchai/NiuzhengChai/pure-target/data/phaseChr18/all_snps.vcf.gz

# bcftools merge -r chr18:55584812-55589725 -Oz -o ${tmp} --force-samples --file-list ${paths} -m none --threads 16

# bcftools view -v snps -s noAMP76JA_UCL_8plex_2 ${tmp} -Oz -o ${output}

# bcftools index -f ${output}

# rm ${tmp}