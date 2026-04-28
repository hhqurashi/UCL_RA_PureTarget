#!/bin/bash
set -euo pipefail

### to extract per-read ML information from phased bam files, discarding all the columns pertaining to m6A or nucleosomes modification
## whether to include the supplementary alignments or not depends (-F 2048,2064) on the purpose of running fiberseq - if using the output
## to make the within-sample line graphs then supp. alignments should be included; if using the output for correlating number of CpGs with
## number of interruption motifs then supp. alignments should be excluded to avoid double-counting

PRJ=${1:-/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD}

bams="${PRJ}/outputs/methylation"
out="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq"

mkdir -p "${out}"

for bam in "${bams}"/*/jasmine/*.5mc.bam; do
    sample=$(basename "${bam}" | cut -d. -f1)

    samtools view -@ 8 -u "${bam}" chr18 | \
        ft extract -sv --min-ml-score 125 --all - | \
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
        bgzip -@ 8 > "${out}/${sample}.tcf4.cpg.tsv.gz"
done