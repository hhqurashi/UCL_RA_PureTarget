#!/bin/bash

### to cluster sequences by methylation (cvlr) or sequence


########
# CVLR #
########

# INDIR=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3_hiphase
# OUTDIR=/home/nchai/NiuzhengChai/pure-target/output/cvlr
# FASTA=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/hg38.fa
# REPEAT=/home/nchai/NiuzhengChai/pure-target/data/trgt_tcf4_def.bed

# repeat loci = chr18:55586153-55586229
# capture loci = chr18:55584812-55589725

# declare -a cec=("mapped_cornea_sample_35_CEC-1082_UCL_June_2025"
                # "mapped_cornea_sample_36_CEC-875_UCL_June_2025")

              #   "mapped_cornea_sample_15_CEC-919_PB_Dec" 
              #   "mapped_cornea_sample_16_CEC-941_PB_Dec"
              #   "mapped_cornea_sample_17_CEC-847_PB_Dec"
              #   "mapped_cornea_sample_20_CEC-854_PB_Dec"
              #   "mapped_cornea_sample_21_CEC-840_PB_Dec"
              #   "mapped_cornea_sample_24_CEC-933_PB_Dec"
                

# for SAMPLE in "${cec[@]}";
#        do 
#               mkdir -p ${OUTDIR}/${SAMPLE}

#               # 1. create the matrix from the BAM file with
#               cvlr-meth-of-bam ${INDIR}/${SAMPLE}/${SAMPLE}.hifi.bam chr18:55584812-55589725 > ${OUTDIR}/${SAMPLE}/hifi_TCF4-matrix.txt

#               # 2. cluster the reads (cvlr-cluster <file> <number of clusters> <seed> <number of iterations>)
#               cvlr-cluster ${OUTDIR}/${SAMPLE}/hifi_TCF4-matrix.txt 2 1 150 > ${OUTDIR}/${SAMPLE}/hifi_TCF4-clusters.txt

#               # 3. Allele statistics
#               cvlr-stats.py haplo ${OUTDIR}/${SAMPLE}/hifi_TCF4-clusters.txt ${OUTDIR}/${SAMPLE}/hifi_TCF4-matrix.txt > ${OUTDIR}/${SAMPLE}/hifi_TCF4-stats.txt
#        done

# positional arguments:
#   {haplo,cluster,mean,cov,randomize,pval}
#                         sub-command help
#     haplo               compute methylation on whatshap haplotypes
#     cluster             compute methylation on clusters
#     mean                extracts the mean per cluster as inferred by cvlr-cluster
#     cov                 computes the covariance matrix from the output of cvlr-cluster
#     randomize           computes stats over randomized (binary) clusters
#     pval                computes pval of median abs diff (k=2) 


###############################################
# Harmonise TRGT phasing with Jasmine outputs #
###############################################

MERGED=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC
SUBSET_BAMS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/cec_phased/per-sample
ALLELE=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/cec
SEQS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/expReads
CSV=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/expCEC_jasmine_and_trgt_filenames.csv


# sample_15_Czech_MJ
# sample_16_AI
# sample_17_AE
# sample_20_GA
# sample_21_Czech_OP
# sample_24_Czech_MC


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
        samtools view \
            -N ${MERGED}/interrupted_read_ids.txt \
            -b \
            -o ${SUBSET_BAMS}/${sample}_expInt.bam \
            ${jasmine} 

        samtools index ${SUBSET_BAMS}/${sample}_expInt.bam

    done <${CSV}





#########################################
# MAFFT / mmseqs2 - cluster by sequence #
#########################################

#------------------------------------------------------------------------------
#   MAFFT v7.526 (2024/Apr/26)
#   https://mafft.cbrc.jp/alignment/software/
#   MBE 30:772-780 (2013), NAR 30:3059-3066 (2002)
# ------------------------------------------------------------------------------
# High speed:
#   % mafft in > out
#   % mafft --retree 1 in > out (fast)

# High accuracy (for <~200 sequences x <~2,000 aa/nt):
#   % mafft --maxiterate 1000 --localpair  in > out (% linsi in > out is also ok)
#   % mafft --maxiterate 1000 --genafpair  in > out (% einsi in > out)
#   % mafft --maxiterate 1000 --globalpair in > out (% ginsi in > out)

# If unsure which option to use:
#   % mafft --auto in > out

# --op # :         Gap opening penalty, default: 1.53
# --ep # :         Offset (works like gap extension penalty), default: 0.0
# --maxiterate # : Maximum number of iterative refinement, default: 0
# --clustalout :   Output: clustal format, default: fasta
# --reorder :      Outorder: aligned, default: input order
# --quiet :        Do not report progress
# --thread # :     Number of threads (if unsure, --thread -1)
# --dash :         Add structural information (Rozewicki et al, submitted)


# export MAFFT_TMPDIR=/home/nchai/NiuzhengChai/pure-target/output/mafft/tmp

# mafft \
#     --genafpair \
#     --maxiterate 1000 \
#     --thread 16 \
#     /home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/all_cecEXP_reads.fasta > /home/nchai/NiuzhengChai/pure-target/output/mafft/cecEXP_msa.fasta
    

# mafft --auto \
#     --thread 16 \
#     /home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/expReads.fasta > /home/nchai/NiuzhengChai/pure-target/output/mafft/exp_msa.fasta
    
# grep -f ./mmseqs2/seed_reads.txt -w -A 1 all_cec_reads.fasta --no-group-separator > skeleton.fasta

# mmseqs easy-cluster all_cecEXP_reads.fasta ./mmseqs2/cecEXP /mnt/fast_storage/nchai/tmp --threads 16

# mmseqs cluster /home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/mmseqs2/cec_db /home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/mmseqs2/clusterDB /home/nchai/rdss/pure-target/nz-dirs/tmp \
#   --min-seq-id 0.7 \
#   -c 0.3 \
#   --cov-mode 1 \
#   --alignment-mode 3 \
#   --threads 16 \
#   --similarity-type 1 \
#   --gap-open 3 \
#   --gap-extend 1



#######################################################
# Extra bits to filter TRGT files for various reasons #
#######################################################

# extract all CEC mapped reads + read ID
# while read p;
#     do

#         sample=$(echo ${p} | cut -d/ -f9 )
#         echo "${sample}"
#         samtools view -F 2048,2064 ${p} | awk -F "\t" '{print $1","$10}' > /home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/cecEXP_reads/${sample}_cecEXP_reads.csv

#     done < bamsEXP.txt


# 4. extract reads from different clusters into their respective TRGT spanning.bam files
# samtools view -h -N ${OUTDIR}/cluster_0.txt -b -o ${OUTDIR}/cluster0.spanning.bam ${OUTDIR}/sorted_trgt_sample_16_CEC-941_PB_Dec.spanning.bam

# samtools view -h -N ${OUTDIR}/cluster_1.txt -b -o ${OUTDIR}/cluster1.spanning.bam ${OUTDIR}/sorted_trgt_sample_16_CEC-941_PB_Dec.spanning.bam

# samtools index -M ${OUTDIR}/cluster*.bam

# trgt plot --genome ${FASTA} \
#        --repeats ${REPEAT} \
#        --vcf ${OUTDIR}/sorted_trgt_sample_16_CEC-941_PB_Dec.vcf.gz \
#        --spanning-reads ${OUTDIR}/cluster1.spanning.bam \
#        --repeat-id TCF4 \
#        --image ${OUTDIR}/1_meth.svg \
#        --plot-type waterfall \
#        --show meth \
#        -vvv 