# 25/11/2024 updated the script to add max read depth 10000 and use most recent TRGT
INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
OUTPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/CTC_visualising

# REPEAT=${INPUT_DIR}/trgt_TCF4_repeat_hg38.bed
REPEAT=${INPUT_DIR}/trgt_TCF4_CTC_repeat_hg38.bed
REPEAT_ID=TCF4
REF=${INPUT_DIR}/hg38.fa

# TRGT=/home/aszabo/bin/trgt-v1.4.0-x86_64-unknown-linux-gnu/trgt
# new release!
TRGT=/home/aszabo/overdrive_bin/trgt-v3.0.0-x86_64-unknown-linux-gnu/trgt


for bam in /media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/methylation/*/jasmine/*.bam 

    do
        echo $bam

        sample_name=$( basename $bam | cut -f 1 -d "." | cut --complement -f 1 -d "_")
        sample_dir=$( echo $bam | cut -f 9 -d "/")
	mkdir -p ${OUTPUT_DIR}/TRGTv3.0_size_wgs/${sample_dir}
        mkdir -p ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}

        echo "TRGT is running on ${sample_name}"

# CHANGED THE GENOTYPER FROM SIZE

        ${TRGT} genotype --genome ${REF} \
        --genotyper size \
        --repeats ${REPEAT} \
        --reads $bam \
        --output-prefix ${OUTPUT_DIR}/TRGTv3.0_size_wgs/${sample_dir}/trgt_${sample_name} \
        --max-depth 10000 \
        --threads 16 \
        --preset wgs
       


        echo "sorting vcf file"


        bcftools sort -Ob -o ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.vcf.gz ${OUTPUT_DIR}/TRGTv3.0_size_wgs/${sample_dir}/trgt_${sample_name}.vcf.gz
        bcftools index ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.vcf.gz

        echo "Sorting bam file"

        samtools sort -o ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.spanning.bam ${OUTPUT_DIR}/TRGTv3.0_size_wgs/${sample_dir}/trgt_${sample_name}.spanning.bam

        samtools index ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.spanning.bam


        mkdir -p ${OUTPUT_DIR}/TRGTv3.0_size_wgs_plots/${sample_dir}

        echo "TRGT is running on ${sample_dir}"

        ${TRGT} plot \
            --genome ${REF} \
            --repeats ${REPEAT} \
            --vcf ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.vcf.gz \
            --spanning-reads ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.spanning.bam \
            --repeat-id TCF4 \
            --image ${OUTPUT_DIR}/TRGTv3.0_size_wgs_plots/${sample_dir}/allele_${sample_name}.png \
            --plot-type allele


        ${TRGT} plot \
            --genome ${REF} \
            --repeats ${REPEAT} \
            --vcf ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.vcf.gz \
            --spanning-reads ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.spanning.bam \
            --repeat-id TCF4 \
            --image ${OUTPUT_DIR}/TRGTv3.0_size_wgs_plots/${sample_dir}/waterfall_${sample_name}.png \
            --plot-type waterfall


        # ${TRGT} plot \
        #     --genome ${REF} \
        #     --repeats ${REPEAT} \
        #     --vcf ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.vcf.gz \
        #     --spanning-reads ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.spanning.bam \
        #     --repeat-id TCF4 \
        #     --image ${OUTPUT_DIR}/TRGTv3.0_size_wgs_plots/${sample_dir}/meth_allele_${sample_name}.png \
        #     --show meth \
        #     --plot-type allele


        # ${TRGT} plot \
        #     --genome ${REF} \
        #     --repeats ${REPEAT} \
        #     --vcf ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.vcf.gz \
        #     --spanning-reads ${OUTPUT_DIR}/sorted_TRGTv3.0_size_wgs/${sample_dir}/sorted_trgt_${sample_name}.spanning.bam \
        #     --repeat-id TCF4 \
        #     --image ${OUTPUT_DIR}/TRGTv3.0_size_wgs_plots/${sample_dir}/meth_waterfall_${sample_name}.png \
        #     --show meth \
        #     --plot-type waterfall


    done