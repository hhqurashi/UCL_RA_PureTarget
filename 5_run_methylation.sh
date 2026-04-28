BAM=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/mapped_bam
OUT=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/methylation
REF=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/hg38.fa

for bam in ${BAM}/*/*.bam  

    do

        sample_name=$( basename $bam | cut -f 1 -d "." | cut --complement -f 1 -d "_")

        sample_dir=$( echo $bam | cut -f 9 -d "/")

        mkdir -p ${OUT}/${sample_dir}/{jasmine,CpGtools,Methbat,vcf,phased_bam}

        echo -e "Processing ${sample_name}"
        
        # jasmine
        # /home/aszabo/overdrive_bin/jasmine ${bam} ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam -j 0

        # samtools index ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam


        # # phasing the bam file (needed for MethBat's segmentation)

        # # create the .dict file
        # /home/aszabo/overdrive_bin/gatk-4.2.4.1/gatk CreateSequenceDictionary -R ${REF}

        # # Call variants using GATK HaplotypeCaller
        # /home/aszabo/overdrive_bin/gatk-4.2.4.1/gatk HaplotypeCaller -R ${REF} -I ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam -O ${OUT}/${sample_dir}/vcf/${sample_name}.5mc.vcf

        # if [ ! -f ${OUT}/${sample_dir}/Methbat/${sample_name}.meth_regions.bed ]; then

                # echo "Phasing is in process"

                # /home/aszabo/overdrive_bin/whatshap phase -o ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf --reference=${REF} ${OUT}/${sample_dir}/vcf/${sample_name}.5mc.vcf ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam

                # # bgzip
                # bgzip ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf

                # # index
                # tabix -p vcf ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf.gz

                # /home/aszabo/overdrive_bin/whatshap haplotag -o ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam --reference=${REF} ${OUT}/${sample_dir}/vcf/phased_${sample_name}.5mc.vcf.gz ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam

                # # index
                # samtools index ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam


# /home/aszabo/bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/bin/aligned_bam_to_cpg_scores --bam ${OUT}/${sample_dir}/jasmine/${sample_name}.5mc.bam --output-prefix ${OUT}/${sample_dir}/CpGtools/${sample_name} --model /home/aszabo/bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/models/pileup_calling_model.v1.tflite 


# /home/aszabo/bin/methbat-v0.13.0-x86_64-unknown-linux-gnu/methbat segment  --input-prefix sample --output-prefix methbat_

        
#         # CpGtools
                # /home/aszabo/overdrive_bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/bin/aligned_bam_to_cpg_scores \
                # --bam ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam \
                # --output-prefix ${OUT}/${sample_dir}/CpGtools/${sample_name} \
                # --model /home/aszabo/overdrive_bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/models/pileup_calling_model.v1.tflite 


                # setting options
                #         # CpGtools
                /home/aszabo/overdrive_bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/bin/aligned_bam_to_cpg_scores \
                --bam ${OUT}/${sample_dir}/phased_bam/phased_${sample_name}.5mc.bam \
                --output-prefix ${OUT}/${sample_dir}/CpGtools/count_${sample_name} \
                --model /home/aszabo/overdrive_bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/models/pileup_calling_model.v1.tflite \
                --pileup-mode count



        # # methbat
        # # methbat: segmentation mode
        #         /home/aszabo/bin/methbat-v0.13.0-x86_64-unknown-linux-gnu/methbat segment \
        #         --input-prefix ${OUT}/${sample_dir}/CpGtools/${sample_name} \
        #         --output-prefix ${OUT}/${sample_dir}/Methbat/${sample_name}



#     adding options
                mkdir -p ${OUT}/${sample_dir}/{jasmine,CpGtools,Methbat,vcf,phased_bam,haplo_Methbat}

                /home/aszabo/overdrive_bin/methbat-v0.13.3-x86_64-unknown-linux-gnu/methbat segment \
                --enable-haplotype-segmentation \
                --enable-nodata-segments \
                --input-prefix ${OUT}/${sample_dir}/CpGtools/count_${sample_name} \
                --output-prefix ${OUT}/${sample_dir}/haplo_Methbat/count_${sample_name} 
               


                    # methbat: segmentation mode

                
        # fi



    done


