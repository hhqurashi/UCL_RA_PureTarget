# PB_June, PB_Oct
INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
# OUTPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/mapped_bam
OUTPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/mapped_bam
REF=${INPUT_DIR}/hg38.fa
REF_INDEX=${INPUT_DIR}/hg38.fa.mmi
README=${INPUT_DIR}/updated_README_all_samples.csv
PB_June_PB_Oct=/media/pontikos_nas2/CorneaGenetics/Pacbio_noAMP
HIFI_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/hifi_bam


# PB_Dec
PB_Dec_CCS=/media/pontikos_nas2/CorneaGenetics/Pacbio_noAMP/PB_Dec
BARCODES=${INPUT_DIR}/SMRTbell_Barcoded_Adapter_Plate_3.0_bc2001-bc2096.fasta
OUTPUT_DEMULTIPLEX=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/demultiplexed_PB_Dec


# PB_Feb
PB_Feb=/media/pontikos_nas2/CorneaGenetics/Pacbio_noAMP/PB_Feb

# UCL_Jan_2025
UCL_Jan_2025=/media/pontikos_nas2/CorneaGenetics/Pacbio_noAMP/UCL_Jan_2025
OUT=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data

# mount rds to countzero
# sshfs smgxasz@rds:/rdss/rd01/ritd-ag-project-rd01wl-nchai91 rds

# UCL June 2025 batch
UCL_June_2025=/home/aszabo/rds/CZ_PureTarget_run2/r64045e_20250602_135316/1_B01

# UCL_August_2025
UCL_August_2025=/home/aszabo/rds/CZ_PureTarget_run3/m64045e_250722_153735.subreads.bam


# adding the extract hifi step after lima, before alignment
mkdir -p ${HIFI_DIR}
mkdir -p ${OUTPUT_DIR}

# TRID=TCF4;END=55586227;MOTIFS=CAG,GAG;STRUC=<TCF4>
# TRID=DMPK;END=45770264;MOTIFS=CAG;STRUC=(CAG)n
# TRID=ATN1;END=6936773;MOTIFS=CAG;STRUC=(CAG)n
# TRID=HTT;END=3074966;MOTIFS=CAG,CAA,CCG,CCA;STRUC=<HTT>

# TRID=ATXN7;END=63912726;MOTIFS=GCA,GCC;STRUC=<ATXN7>
# TRID=ATXN10;END=45795424;MOTIFS=ATTCT;STRUC=(ATTCT)n
# TRID=ATXN1;END=16327723;MOTIFS=CTG,CTA;STRUC=<ATXN1>
# TRID=ATXN3;END=92071042;MOTIFS=GCT;STRUC=(GCT)n
# TRID=ATXN8;END=70139428;MOTIFS=CTA,CTG;STRUC=<ATXN8>
# TRID=ATXN2;END=111599018;MOTIFS=GCT;STRUC=(GCT)n




# # START OF ANALYSIS

# # samples from PB_June and PB_Oct have the same naming structure and file type: demultiplexed CCS bam file
# find ${PB_June_PB_Oct} -name "*bc*.bam" > ${INPUT_DIR}/PB_June_PB_Oct_bam_locations.txt

# # indexing reference
# # pbmm2 index ${REF} ${REF_INDEX} --preset CCS 

# while read bam; do

#     echo ${bam}

#     # extracting sample name 
#     barcode=$( basename $bam | cut -f 3 -d "-" | cut -f 1 -d "." |  tr -d bc)
#     # as 2025
#     echo ${barcode}

#     # 2041-2044 barcdes are used in PB_Oct ( for pacbio controls) and PB_Dec -> specifying the batch in the README file
#     sample_dir=$(grep $barcode <( grep -E 'PB_June|PB_Oct' ${README} )|  cut -f 1,3 -d "," | sed -e 's/,/_/g')
#     sample_name=$(grep $barcode <( grep -E 'PB_June|PB_Oct' ${README} ) |  awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

#     mkdir -p ${OUTPUT_DIR}/${sample_dir}
#     mkdir -p ${HIFI_DIR}/${sample_dir}


#     # extracthifi
#     extracthifi ${bam} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam

#     # alignment
#     echo "Aligning ${sample_name}"
#     pbmm2 align ${REF_INDEX} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam --preset CCS --sort

#     # Indexing
#     echo "Indexing ${sample_name}"
#     samtools index ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai

# done <${INPUT_DIR}/PB_June_PB_Oct_bam_locations.txt



# # # PB_Dec has no been multiplexed yet -> demultiplexing 3 bam files

# # for bam in ${PB_Dec_CCS}/*/*/*.bam

# #     do  
# #         # echo ${bam}
# #         name=$( echo ${bam} | cut -f 7 -d "/" )
# #         # full_name=$( basename ${bam} )
# #         # loc=$(dirname ${bam})
# #         echo "Demultiplexing ${name}"

# #         lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess ${bam} ${BARCODES} ${OUTPUT_DEMULTIPLEX}/${name}.bam

# #     done


# for bam in ${OUTPUT_DEMULTIPLEX}/*.bam

#     do

#         echo ${bam}

#         # extracting sample name 
#         barcode=$( basename $bam | cut -f 3 -d "-" | cut -f 1 -d "." |  tr -d bc)
#         # as 2025
#         echo ${barcode}

#         # 2041-2044 barcdes are used in PB_Oct ( for pacbio controls) and PB_Dec -> specifying the batch in the README file
#         sample_dir=$(grep $barcode <( grep 'PB_Dec' ${README} )|  cut -f 1,3 -d "," | sed -e 's/,/_/g')
#         sample_name=$(grep $barcode <( grep 'PB_Dec' ${README} ) |  awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

#         mkdir -p ${OUTPUT_DIR}/${sample_dir}
#         mkdir -p ${HIFI_DIR}/${sample_dir}

#         extracthifi ${bam} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam


#         # alignment
#         echo "Aligning ${sample_name}"
#         pbmm2 align ${REF_INDEX} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam --preset CCS --sort

#         # Indexing
#         echo "Indexing ${sample_name}"
#         samtools index ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai

#     done

# rerun it for 2042 - Czech_MC


# PB_Feb was processed by itself, with no multiplexing ( there is no barcode)

# for bam in ${PB_Feb}/*.bam
#     do

#         echo ${bam}
#         mkdir -p ${OUTPUT_DIR}/sample_24_Czech_MC
#         mkdir -p ${HIFI_DIR}/sample_24_Czech_MC

#         extracthifi ${bam} ${HIFI_DIR}/sample_24_Czech_MC/mapped_blood_sample_24_Czech_MC_PB_Feb.bam

#         # alignment
#         pbmm2 align ${REF_INDEX} ${HIFI_DIR}/sample_24_Czech_MC/mapped_blood_sample_24_Czech_MC_PB_Feb.bam ${OUTPUT_DIR}/sample_24_Czech_MC/mapped_blood_sample_24_Czech_MC_PB_Feb.bam --preset CCS --sort

#         # Indexing
#         samtools index ${OUTPUT_DIR}/sample_24_Czech_MC/mapped_blood_sample_24_Czech_MC_PB_Feb.bam ${OUTPUT_DIR}/sample_24_Czech_MC/mapped_blood_sample_24_Czech_MC_PB_Feb.bam.bai

#     done






# UCL Jan 2025

# sshfs smgxasz@rdp-ssh.arc.ucl.ac.uk:/rdss/rd01/ritd-ag-project-rd01wl-nchai91/CZ_PureTarget_run1/1_A01 /media/pontikos_nas2/CorneaGenetics/Pacbio_noAMP/UCL_Jan_2025

# mkdir -p ${OUT}/ccs

# ccs
# ccs --hifi-kinetics  ${UCL_Jan_2025}/m64045e_241213_090825.subreads.bam ${OUT}/ccs/UCL_Jan_2025.ccs.bam

# mkdir -p ${OUT}/demultiplexed_UCL_Jan_2025

# demultiplex
# lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess ${OUT}/ccs/UCL_Jan_2025.ccs.bam ${BARCODES} ${OUT}/demultiplexed_UCL_Jan_2025/UCL_Jan_2025.bam


# rerunning it as one sample has failed

# ccs --hifi-kinetics  /home/aszabo/rds/CZ_PureTarget_run1/1_A01/m64045e_241213_090825.subreads.bam ${OUT}/ccs/UCL_Jan_2025_2.ccs.bam

# lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess ${OUT}/ccs/UCL_Jan_2025_2.ccs.bam ${BARCODES} ${OUT}/demultiplexed_UCL_Jan_2025/UCL_Jan_2025_2.bam


# for bam in ${OUT}/demultiplexed_UCL_Jan_2025/*.bam

# # # for bam in ${OUT}/demultiplexed_UCL_Jan_2025/UCL_Jan_2025.bc2058--bc2058.bam
# # for bam in ${OUT}/demultiplexed_UCL_Jan_2025/UCL_Jan_2025_2.bc2058--bc2058.bam

#     do

#         echo ${bam}

#         # extracting sample name 
#         barcode=$( basename $bam | cut -f 3 -d "-" | cut -f 1 -d "." |  tr -d bc)
#         # as 2025
#         echo ${barcode}

#         # 2041-2044 barcdes are used in PB_Oct ( for pacbio controls) and PB_Dec -> specifying the batch in the README file
#         sample_dir=$(grep $barcode <( grep 'UCL_Jan_2025' ${README} )|  cut -f 1,3 -d "," | sed -e 's/,/_/g')
#         sample_name=$(grep $barcode <( grep 'UCL_Jan_2025' ${README} ) |  awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

#         mkdir -p ${OUTPUT_DIR}/${sample_dir}
#         mkdir -p ${HIFI_DIR}/${sample_dir}

#         extracthifi ${bam} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam

#         # alignment
#         echo "Aligning ${sample_name}"
#         pbmm2 align ${REF_INDEX} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam --preset CCS --sort



#         # # trying to preserve the kinetics
#         # mkdir -p /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test_meth/${sample_dir}

#         # /home/aszabo/overdrive_condabin/pbmm2 align ${REF_INDEX} ${bam} /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test_meth/${sample_dir}/mapped_${sample_name}.bam --preset SUBREAD --sort

#         # Indexing
#         echo "Indexing ${sample_name}"
#         samtools index ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai

#     done





# UCL June 2025


mkdir -p ${OUT}/ccs

# ccs
# ccs --hifi-kinetics  ${UCL_June_2025}/m64045e_250602_141124.subreads.bam ${OUT}/ccs/UCL_June_2025.ccs.bam

mkdir -p ${OUT}/demultiplexed_UCL_June_2025

# demultiplex
# lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess ${OUT}/ccs/UCL_June_2025.ccs.bam ${BARCODES} ${OUT}/demultiplexed_UCL_June_2025/UCL_June_2025.bam


# rerunning it as one sample has failed

# ccs --hifi-kinetics  /home/aszabo/rds/CZ_PureTarget_run1/1_A01/m64045e_241213_090825.subreads.bam ${OUT}/ccs/UCL_June_2025_2.ccs.bam

# lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess ${OUT}/ccs/UCL_June_2025_2.ccs.bam ${BARCODES} ${OUT}/demultiplexed_UCL_June_2025/UCL_June_2025_2.bam


for bam in ${OUT}/demultiplexed_UCL_June_2025/*.bam

# # for bam in ${OUT}/demultiplexed_UCL_June_2025/UCL_June_2025.bc2058--bc2058.bam
# for bam in ${OUT}/demultiplexed_UCL_June_2025/UCL_June_2025_2.bc2058--bc2058.bam

    do

        echo ${bam}

        # extracting sample name 
        barcode=$( basename $bam | cut -f 3 -d "-" | cut -f 1 -d "." |  tr -d bc)
        # as 2025
        echo ${barcode}

        # 2041-2044 barcdes are used in PB_Oct ( for pacbio controls) and PB_Dec -> specifying the batch in the README file
        sample_dir=$(grep $barcode <( grep 'UCL_June_2025' ${README} )|  cut -f 1,3 -d "," | sed -e 's/,/_/g')
        sample_name=$(grep $barcode <( grep 'UCL_June_2025' ${README} ) |  awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

        mkdir -p ${OUTPUT_DIR}/${sample_dir}
        mkdir -p ${HIFI_DIR}/${sample_dir}

        extracthifi ${bam} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam



        # alignment
        echo "Aligning ${sample_name}"
        pbmm2 align ${REF_INDEX} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam --preset CCS --sort



        # # trying to preserve the kinetics
        # mkdir -p /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test_meth/${sample_dir}

        # /home/aszabo/overdrive_condabin/pbmm2 align ${REF_INDEX} ${bam} /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test_meth/${sample_dir}/mapped_${sample_name}.bam --preset SUBREAD --sort

        # Indexing
        echo "Indexing ${sample_name}"
        samtools index ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai

    done



# ################################################################################
# # UCL August 2025
# ################################################################################

# # ccs
# # ccs --all-kinetics  ${UCL_August_2025} ${OUT}/ccs/UCL_August_2025.ccs.bam

# # mkdir -p ${OUT}/demultiplexed_UCL_August_2025

# # # demultiplex
# # lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess ${OUT}/ccs/UCL_August_2025.ccs.bam ${BARCODES} ${OUT}/demultiplexed_UCL_August_2025/UCL_August_2025.bam


# for bam in ${OUT}/demultiplexed_UCL_August_2025/*.bam

#     do

#         echo ${bam}

#         # extracting sample name 
#         barcode=$( basename $bam | cut -f 3 -d "-" | cut -f 1 -d "." |  tr -d bc)
#         # as 2025
#         echo ${barcode}

#         # # 2041-2044 barcdes are used in PB_Oct ( for pacbio controls) and PB_Dec -> specifying the batch in the README file
#         # sample_dir=$(grep $barcode <( grep 'UCL_August_2025' ${README} )|  cut -f 1,3 -d "," | sed -e 's/,/_/g')
#         # sample_name=$(grep $barcode <( grep 'UCL_August_2025' ${README} ) |  awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

#         # mkdir -p ${OUTPUT_DIR}/${sample_dir}
#         # mkdir -p ${HIFI_DIR}/${sample_dir}
#         mkdir -p ${OUT}/mapped_UCL_August_2025

#         # haven't run hifi yet
#         # extracthifi ${bam} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam
#         # alignment
#         # echo "Aligning ${sample_name}"
#         # pbmm2 align ${REF_INDEX} ${HIFI_DIR}/${sample_dir}/${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam --preset CCS --sort

#         # alignment
#         # echo "Aligning ${sample_name}"
#         pbmm2 align ${REF_INDEX} ${bam} ${OUT}/mapped_UCL_August_2025/${barcode}.bam --preset CCS --sort
#         samtools index ${OUT}/mapped_UCL_August_2025/${barcode}.bam ${OUT}/mapped_UCL_August_2025/${barcode}.bam.bai

#         # # trying to preserve the kinetics
#         # mkdir -p /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test_meth/${sample_dir}

#         # /home/aszabo/overdrive_condabin/pbmm2 align ${REF_INDEX} ${bam} /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test_meth/${sample_dir}/mapped_${sample_name}.bam --preset SUBREAD --sort

#         # Indexing
#         # echo "Indexing ${sample_name}"
#         # samtools index ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam ${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai

#     done











