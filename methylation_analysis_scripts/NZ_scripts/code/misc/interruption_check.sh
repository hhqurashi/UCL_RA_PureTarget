#!/bin/bash

### To check interrruption in subreads

### some paths
indir=/home/nchai/NiuzhengChai/pure-target/data/interruption_check/pb_dec/phased_bams
pb_dec=/home/nchai/NiuzhengChai/pure-target/data/interruption_check/pb_dec
outdir=/home/nchai/NiuzhengChai/pure-target/output/interruption_check/pb_dec/phased_ccs_to_trgt_alt_ref
trgt=/home/nchai/NiuzhengChai/pure-target/data/interruption_check/pb_dec/trgt
rdss=/home/nchai/rdss/pure-target/nz-dirs


### actc (originally recommended, align CLR to CCS)
# samtools sort -@ 8 ${rdss}/subreads_demux/bc2057--bc2057/jan25_subreads.bc2057--bc2057.bam -o ${rdss}/subreads_demux/bc2057--bc2057/sorted_f35t_subreads.bam
# pbindex ${rdss}/subreads_demux/bc2057--bc2057/sorted_f35t_subreads.bam

# samtools sort -@8 ${rdss}/jan25_demux/bc2057--bc2057/jan25.bc2057--bc2057.bam -o ${rdss}/jan25_demux/bc2057--bc2057/sorted_f35t.bam
# pbindex ${rdss}/jan25_demux/bc2057--bc2057/sorted_f35t.bam

actc \
    ${rdss}/subreads_demux/bc2058--bc2058/jan25_subreads.bc2058--bc2058.bam \
    ${rdss}/jan25_demux/bc2058--bc2058/jan25.bc2058--bc2058.bam \
    ${rdss}/ccs_interruption_check/test2_subread_ccs_aligned.bam \
    --log-level INFO \
    -j 8








### Create index (optional)
# pbmm2 index \
#        ${ref} \
#        ${indir}/trgt_consensus/pb_dec_repeat_consensus.mmi \
#        --preset CCS

# split spanning.bam file by AL tags
# for file in ${trgt}/*_PB_Dec.spanning.bam;
#        do
#               sample=$(basename ${file} | cut -d. -f1 )
#               samtools view -bd AL:0 ${file} > ${indir}/${sample}_A0.bam
#               samtools view -bd AL:1 ${file} > ${indir}/${sample}_A1.bam
#        done

# extract just the sequences
# for bam in ${indir}/*/*.bam
#      do
#           sample=$(basename ${bam} | cut -d. -f1 )
#           samtools view ${bam} | awk '{print $1","$10}' > ${seqs}/${sample}_seqs.csv
#      done

# Replace CAGs with x
# for seqs in ${pb_dec}/phased_bams_seqs_only/*.csv;
#      do   
#           sample=$(basename ${seqs} | cut -d. -f1 )
#           sed 's/CAG/x/g' ${seqs} > ${pb_dec}/seqs_no_cag/${sample}_noCAG.csv
#      done

# Get alt alleles
# for vcfs in ${trgt}/*/*PB_Dec*.vcf.gz;
#      do   
#           sample=$(basename ${vcfs} | cut -d. -f1 )
#           bcftools query -f '%ALT\n' ${vcfs} > ${pb_dec}/phased_alleles/${sample}_phased_alleles.csv
#      done


# align & sort
# for dir in ${indir}/*;
#        do  
#             cd ${dir}
#             sample=$(basename ${dir} | cut -d/ -f10 )
#             mkdir ${outdir}/${sample}
            
#             samtools fastq *A0.bam > ${sample}_A0.fastq
#             samtools fastq *A1.bam > ${sample}_A1.fastq

#             pbmm2 align \
#                 *A0.fasta \
#                 *A0.fastq \
#                 ${outdir}/${sample}/${sample}_spanning_ccs_A0_aligned_sorted.bam \
#                 --log-level DEBUG \
#                 --log-file ${outdir}/${sample}/${sample}_spanning_ccs_A0_aligned_sorted.log \
#                 --sort \
#                 --unmapped \
#                 -j 8 \
#                 -J 4 # j = alignment threads, J = sort threads

#             # align A1

#             pbmm2 align \
#                 *A1.fasta \
#                 *A1.fastq \
#                 ${outdir}/${sample}/${sample}_spanning_ccs_A1_aligned_sorted.bam \
#                 --log-level DEBUG \
#                 --log-file ${outdir}/${sample}/${sample}_spanning_ccs_A1_aligned_sorted.log \
#                 --sort \
#                 --unmapped \
#                 -j 8 \
#                 -J 4 # j = alignment threads, J = sort threads
                     
#        done


# # samtools flagstats
# for dir in ${outdir}/*;
#         do
#             cd ${dir}

#             samtools flagstats *A0*.bam > A0_flagstats.txt
#             samtools flagstats *A1*.bam > A1_flagstats.txt

#         done