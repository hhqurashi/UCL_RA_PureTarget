#!/bin/bash

### To demultiplex CCS or CLR files

### Some paths
indir=/home/nchai/rdss/pure-target/CZ_PureTarget_run1/1_A01
ref=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/hg38.fa.mmi
outdir=/home/nchai/rdss/pure-target/nz-dirs/jan25_demux
barcodes=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/SMRTbell_Barcoded_Adapter_Plate_3.0_bc2001-bc2096.fasta

### generate ccs
# ccs ${dir}/m64385e_230602_191640.subreads.bam ${dir}/ccs/test_ccs.bam --log-file ${dir}/ccs/ccs.log --log-level INFO -j 24

### demultiplex (CLR)
# lima --store-unbarcoded \
#     --split-named \
#     --split-subdirs \
#     --log-level INFO \
#     --log-file ${outdir}/lima_subreads.log \
#     --num-threads 8 \
#     --same \
#     --peek-guess \
#     ${indir}/*.subreads.bam \
#     ${barcodes} \
#     ${outdir}/jan25_subreads.bam
# lima docs reccommends minscore 26 for CLR - but we skip because want to see all reads

### demultiplex (CCS)
lima --store-unbarcoded \
    --split-named \
    --split-subdirs \
    --log-level INFO \
    --log-file ${outdir}/jan25_lima.log \
    --num-threads 8 \
    --hifi-preset SYMMETRIC-ADAPTERS \
    --peek-guess \
    /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/ccs/UCL_Jan_2025.ccs.bam \
    ${barcodes} \
    ${outdir}/jan25.bam

