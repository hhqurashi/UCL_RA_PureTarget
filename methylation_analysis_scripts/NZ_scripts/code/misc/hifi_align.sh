#!/bin/bash

### To align HiFi reads and visualise repeats

### some paths
rdss=/home/nchai/rdss/pure-target/nz-dirs/tmp_copy_mapped_bams/jan25_bc2057
mmi=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/hg38.fa.mmi
fasta=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/hg38.fa
nas=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline
out=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams
repeat=/home/nchai/NiuzhengChai/pure-target/data/cgg.bed


### Create index (optional)
# pbmm2 index \
#        ${ref} \
#        ${indir}/trgt_consensus/pb_dec_repeat_consensus.mmi \
#        --preset CCS

### align & sort
# for file in ${indir}/*/sorted_f35t_ccs.bam;
#        do if [[ "${file##*/}" != *unbarcoded.bam ]]; 
#               then   
#                      sample=$(basename ${file} | cut -d- -f1 )
#                      # sample=${sample/25.bc/25_bc}

#                      echo "${sample}"
#                      # mkdir ${outdir}/${sample}
                     
#                      pbmm2 align \
#                             ${ref} \
#                             ${file} \
#                             ${outdir}/${sample}_ccs_aligned_sorted.bam \
#                             --log-level DEBUG \
#                             --log-file ${outdir}/${sample}_ccs_aligned_sorted.log \
#                             --preset CCS \
#                             --sort \
#                             -j 8 \
#                             -J 4 # j = alignment threads, J = sort threads
                     
#               fi
#        done

# ### genotype repeat
# trgt genotype \
#        --genome ${fasta} \
#        --repeats ${repeat} \
#        --reads ${out}/cec_nonHifi/clustering_test/hifi_EXP.bam \
#        --output-prefix ${out}/hifi-exp \
#        --threads 16 \
#        -vv \
#        --preset targeted \
#        --genotyper cluster \
#        --max-depth 10000   #(default is 250, which might be too low - use 10,000)

# # for bam in /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/mapped_bam/*/*PB_Dec.bam;
# #        do
# #               sample=$(basename ${bam} | cut -d. -f1 )
# #               trgt genotype \
# #                      --genome /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/hg38.fa \
# #                      --repeats /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/trgt_TCF4_repeat_hg38.bed \
# #                      --reads ${bam} \
# #                      --output-prefix ${outdir}/trgt/${sample}_ \
# #                      --max-depth 10000 \
# #                      --threads 16
# #        done

# ## Sort vcf file

# bcftools sort -Ob -o ${out}/sorted_hifi-exp.vcf.gz ${out}/hifi-exp.vcf.gz
# bcftools index ${out}/sorted_hifi-exp.vcf.gz

# ### Sort BAM file

# samtools view -h -N /home/nchai/projects/pure-target/reads.txt ${out}/hifi-exp.spanning.bam > ${out}/int_hifi-exp.spanning.bam
# samtools sort -o ${out}/sorted_int_hifi-exp.spanning.bam ${out}/int_hifi-exp.spanning.bam
# samtools index ${out}/sorted_int_hifi-exp.spanning.bam

samtools sort -o ${out}/sorted_hifi-exp.spanning.bam ${out}/hifi-exp.spanning.bam
samtools index ${out}/sorted_hifi-exp.spanning.bam

# Visualise
trgt plot --genome ${fasta} \
       --repeats ${repeat} \
       --vcf ${out}/sorted_hifi-exp.vcf.gz \
       --spanning-reads ${out}/sorted_hifi-exp.spanning.bam \
       --repeat-id TCF4 \
       --image ${out}/all_sorted.svg \
       --plot-type waterfall \
       --show motifs \
       -vvv 
