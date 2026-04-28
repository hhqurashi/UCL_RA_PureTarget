#!/bin/bash

name=mapped_cornea_sample_21_CEC-840_PB_Dec
SAMPLE=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq/${name}.tcf4.cpg.tsv
bam=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3_hiphase/${name}/${name}.hifi.bam 
dir=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases
ref=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/hg38.fa

# 0. Filter out reads with 0 total_5mC_bp (col 14)
cat ${SAMPLE} | tail -n+2 | awk -F'\t' '$14!="0"' > fbseq.tmp

# 1. Extract target positions from existing TSV
positions_file="${dir}/bam-readcounts/${name}_tcf4_target_positions.txt"

cat fbseq.tmp | tail -n+2 | awk -F'\t' 'NF>1 && $16 !~ /-1/ && $1 == "chr18" {split($16, arr, ","); for (i in arr) print arr[i]}' | sed 's/\.//g' | grep -v '^$' | sort -nu | sed 's/^/chr18\t/g'> $positions_file



# 2. Create read filter from processed fibers
read_list="${dir}/bam-readcounts/${name}_target_reads.txt"
cat fbseq.tmp |awk -F'\t' '$16 !~ /-1/ && $1 == "chr18"'| cut -f4 | sort -u > $read_list


# 3. Generate base calls using samtools
# samtools view -N $read_list $bam chr18:55584812-55589725 -u | samtools mpileup - --positions $positions_file -o ${dir}/1-call_methyl_bases/pileup.sam


samtools view -N $read_list $bam chr18:55584812-55589725 -o ${dir}/bam-readcounts/${name}_tmp_reads.bam

samtools index ${dir}/bam-readcounts/${name}_tmp_reads.bam

bam-readcount -f ${ref} ${dir}/bam-readcounts/${name}_tmp_reads.bam chr18:55584812-55589725 > ${dir}/bam-readcounts/${name}_readcounts.txt


rm ${dir}/bam-readcounts/${name}_tmp_reads.bam* fbseq.tmp