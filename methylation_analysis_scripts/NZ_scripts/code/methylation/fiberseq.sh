#!/bin/bash

### to extract per-read ML information from phased bam files, discarding all the columns pertaining to m6A or nucleosomes modification (because not applicable or relevant)
## whether to include the supplementary alignments or not depends (-F 2048,2064) on the purpose of running fiberseq - if using the output to make the within-sample line graphs then supp. alignments should be included; if using the output for correlating number of CpGs with number of interruption motifs then supp. alignments should be excluded to avoid double-counting

## for multiple files
bams=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/methylation
out=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq

for bam in ${bams}/*/jasmine/*.5mc.bam;
    do
        sample=$(basename ${bam} | cut -d. -f1 )

        samtools view -@ 8 -u ${bam} chr18 | \
            ft extract -sv --ml 125 --all - | \
            awk -v cols="HP,total_m6a_bp,total_nuc_bp,total_msp_bp,nuc_starts,nuc_lengths,ref_nuc_starts,ref_nuc_lengths,msp_starts,msp_lengths,ref_msp_starts,ref_msp_lengths,m6a,ref_m6a,m6a_qual,fire" '
                BEGIN {
                    FS=OFS="\t"; split(cols, colarr, ",");
                }
                NR==1 {
                    for (i=1; i<=NF; i++) {
                        for (j in colarr) if ($i == colarr[j]) colnum[i]=1;
                    }
                }
                {
                    for (i=1; i<=NF; i++) if (!(i in colnum)) printf "%s%s", $i, (i==NF?"\n":OFS);
                }' | \
            bgzip -@ 8 > ${out}/${sample}.tcf4.cpg.tsv.gz

    done



## for just one file
bam=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC/merged_hifi_expCEC_trgt_jasmine.bam
fbseq=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq/merged_hifi_expCEC_trgt_jasmine_notSimplified_noSupp.tcf4.cpg.tsv

samtools view -F 2048,2064 -@ 8 -u ${bam} chr18 | \

    ft extract -v --ml 125 -t 12 --all - | \
                awk -v cols="HP,total_m6a_bp,total_nuc_bp,total_msp_bp,nuc_starts,nuc_lengths,ref_nuc_starts,ref_nuc_lengths,msp_starts,msp_lengths,ref_msp_starts,ref_msp_lengths,m6a,ref_m6a,m6a_qual,fire" '
                    BEGIN {
                        FS=OFS="\t"; split(cols, colarr, ",");
                    }
                    NR==1 {
                        for (i=1; i<=NF; i++) {
                            for (j in colarr) if ($i == colarr[j]) colnum[i]=1;
                        }
                    }
                    {
                        for (i=1; i<=NF; i++) if (!(i in colnum)) printf "%s%s", $i, (i==NF?"\n":OFS);
                    }' > ${fbseq}