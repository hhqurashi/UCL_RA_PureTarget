INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
# OUTPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data
# using the extract hifi output
OUTPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi

REPEAT=${INPUT_DIR}/trgt_TCF4_repeat_hg38.bed
REPEAT_ID=TCF4
REF=${INPUT_DIR}/hg38.fa

TRGT=/home/aszabo/bin/trgt-v3.0.0-x86_64-unknown-linux-gnu/trgt
# TRGT=/home/aszabo/overdrive_bin/trgt-v3.0.0-x86_64-unknown-linux-gnu/trgt

# # # call methylation values with jasmine
# for bam in ${OUTPUT_DIR}/mapped_bam/*/*.bam  

#     do

#        sample_name=$( basename $bam | cut -f 1 -d "." | cut --complement -f 1 -d "_")
#        sample_dir=$( echo $bam | cut -f 9 -d "/")
#        mkdir -p ${OUTPUT_DIR}/methylation/${sample_dir}/jasmine

#        if [ ! -f ${OUTPUT_DIR}/methylation/${sample_dir}/jasmine/${sample_name}.5mc.bam ]
#             then 
                

#                 echo -e "Processing ${sample_name}"
                
#                 # jasmine
#                 /home/aszabo/bin/jasmine ${bam} ${OUTPUT_DIR}/methylation/${sample_dir}/jasmine/${sample_name}.5mc.bam -j 0

#                 samtools index ${OUTPUT_DIR}/methylation/${sample_dir}/jasmine/${sample_name}.5mc.bam
#             else
#                 echo -e "Jasmine has been ran on ${sample_name}"
#         fi
#     done



# Run TRGT on jasmine bam files

# Define all combinations to process
combinations=(
    "size targeted"
    "cluster targeted" 
    "size wgs"
    "cluster wgs"
)

# for bam in ${OUTPUT_DIR}/methylation/*/jasmine/*.bam; do
#     echo $bam
#     sample_name=$(basename $bam | cut -f1 -d"." | cut --complement -f1 -d"_")
#     sample_dir=$(echo $bam | cut -f9 -d"/")

#     # Process each combination
#     for combo in "${combinations[@]}"; do
#         genotyper=$(echo $combo | cut -d' ' -f1)
#         preset=$(echo $combo | cut -d' ' -f2)
        
#         # Create combination-specific directories
#         output_subdir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/TRGTv3.0_${genotyper}_${preset}/${sample_dir}"
#         sorted_subdir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}/${sample_dir}"
#         plot_subdir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/TRGTv3.0_plots_${genotyper}_${preset}/${sample_dir}"
        
#         mkdir -p "${output_subdir}" "${sorted_subdir}" "${plot_subdir}"

#         echo "Processing ${sample_name} with ${genotyper} genotyper and ${preset} preset"
        
#         # Genotyping command
#         ${TRGT} genotype --genome "${REF}" \
#             --genotyper "${genotyper}" \
#             --repeats "${REPEAT}" \
#             --reads "$bam" \
#             --output-prefix "${output_subdir}/trgt_${sample_name}" \
#             --max-depth 10000 \
#             --threads 40 \
#             --preset "${preset}"

#         # VCF sorting and indexing
#         bcftools sort -Ob -o "${sorted_subdir}/sorted_trgt_${sample_name}.vcf.gz" \
#             "${output_subdir}/trgt_${sample_name}.vcf.gz"
#         bcftools index "${sorted_subdir}/sorted_trgt_${sample_name}.vcf.gz"

#         # BAM sorting and indexing
#         samtools sort -o "${sorted_subdir}/sorted_trgt_${sample_name}.spanning.bam" \
#             "${output_subdir}/trgt_${sample_name}.spanning.bam"
#         samtools index "${sorted_subdir}/sorted_trgt_${sample_name}.spanning.bam"

# #         # Generate all plot types
#         for plot_type in allele waterfall meth_allele meth_waterfall; do
#             base_type=${plot_type#meth_}
#             [ "$plot_type" != "$base_type" ] && meth_flag="--show meth" || meth_flag=""
            
#             ${TRGT} plot \
#                 --genome "${REF}" \
#                 --repeats "${REPEAT}" \
#                 --vcf "${sorted_subdir}/sorted_trgt_${sample_name}.vcf.gz" \
#                 --spanning-reads "${sorted_subdir}/sorted_trgt_${sample_name}.spanning.bam" \
#                 --repeat-id "${REPEAT_ID}" \
#                 --image "${plot_subdir}/${plot_type}_${sample_name}.svg" \
#                 ${meth_flag} \
#                 --plot-type "${base_type}"
#         done
#     done
# done


# creating allele data_base

# for combo in "${combinations[@]}"; do
#     genotyper=$(echo "$combo" | cut -d' ' -f1)
#     preset=$(echo "$combo" | cut -d' ' -f2)
    
#     gene="TCF4"
#     trgt_bam="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}"
#     output="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/allele_db_TRGTv3.0_${genotyper}_${preset}"

#     # ls ${trgt_bam}
    
#     mkdir -p "${output}"
#     rm -f "${output}/FECD_alleles.txt"  # -f prevents error if file doesn't exist
    
#     declare -a allele_flag=("AL:i:0" "AL:i:1")

#         for bam in "${trgt_bam}"/*/*.spanning.bam

#             do
#                 echo $bam
#                 sample_name=$(basename ${bam} | sed 's/\.spanning\.bam$//')
#                 echo $sample_name

#                 for allele in "${allele_flag[@]}"

#                     do

#                         echo $allele
                
#                         all_alleles=$(samtools view ${bam} | grep ${allele} | cut -f 10 | grep -o "CAG.*CAG")

#                         # echo $all_alleles

#                         # Reset the associative array and temporary file for each allele
#                         declare -A sequence_counts=()
#                         temp_file=$(mktemp)
                        
#                         # Process each line
#                         while IFS= read -r line; do
#                             # Increment count for the sequence
#                             sequence_counts["$line"]=$((sequence_counts["$line"] + 1))
#                         done <<< "$all_alleles"
                        
#                         # Create a temporary file to store sequences and their counts
#                         temp_file=$(mktemp)
                        
#                         # Populate the temporary file with sequences and their counts
#                         for sequence in "${!sequence_counts[@]}"
#                             do
#                                 echo "${sequence_counts[$sequence]} $sequence" >> "$temp_file"
#                             done
                        
#                         # Sort the sequences by count in descending order and alphabetically for ties
#                         sorted_output=$(sort -k1,1nr -k2,2 "$temp_file")
                        
#                         # Extract sorted sequences and counts into arrays
#                         unique_sequences=()
#                         read_counts=()
#                         while IFS= read -r line; do
#                             count=$(echo "$line" | awk '{print $1}')
#                             sequence=$(echo "$line" | awk '{print $2}')
#                             unique_sequences+=("$sequence")
#                             read_counts+=("$count")
#                         done <<< "$sorted_output"
                        
#                         # Clean up the temporary file
#                         rm "$temp_file"
                        
#                         # Print unique sequences and read counts in a single line
#                         column_sequences=$(echo "${unique_sequences[*]}" | tr ' ' ',' | sed 's/,$//')
                        
#                         column_counts=$(echo "${read_counts[*]}" | tr ' ' ',')
                        
#                         consensus_allele=$(echo "${unique_sequences[0]}")
                        
#                         # echo ${consensus_allele}
                        
#                         # echo ${column_counts}
#                         echo -e "${gene}\t${sample_name}\t${consensus_allele}\t${column_sequences}\t${column_counts}" >> ${output}/FECD_alleles.txt
        
#                     done

#             done
# done


# # # # extract interruptions

# # # Add this AFTER the database creation loop (outside both main loops)
# # # Separate R analysis loop
# for combo in "${combinations[@]}"; do
#     genotyper=$(echo "$combo" | cut -d' ' -f1)
#     preset=$(echo "$combo" | cut -d' ' -f2)
    
#     # Define paths
#     input_db="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/allele_db_TRGTv3.0_${genotyper}_${preset}/FECD_alleles.txt"
#     output_dir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/custom_TRGTv3.0_${genotyper}_${preset}_plots"
#     bam_base="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}"

#     echo "${input_db}"

#     # Create output directory
#     mkdir -p "${output_dir}"

#     echo "Running R analysis for ${genotyper}_${preset}"
#     Rscript --vanilla run_pipeline_extract_interruptions.R \
#         --input "${input_db}" \
#         --output "${output_dir}" \
#         --bambase "${bam_base}"/methylation \
#         --genotyper "${genotyper}" \
#         --preset "${preset}"

    
#     # Error handling
#     if [ $? -ne 0 ]; then
#         echo "ERROR: R analysis failed for ${genotyper}_${preset}"
#         exit 1
#     fi
# done



# # create bed file
# # Add this AFTER the R analysis loop in your bash script
# # Custom BED generation step
# for combo in "${combinations[@]}"; do
#     genotyper=$(echo "$combo" | cut -d' ' -f1)
#     preset=$(echo "$combo" | cut -d' ' -f2)
    
#     # Define paths
#     input_dir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/custom_TRGTv3.0_${genotyper}_${preset}_plots/motifs_per_sample"
#     output_dir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/custom_TRGTv3.0_${genotyper}_${preset}_plots/custom_bed"
    
#     # Create output directory
#     mkdir -p "${output_dir}"
    
#     echo "Generating BED files for ${genotyper}_${preset}"
    
#     Rscript --vanilla run_pipeline_create_bed_file.R \
#         --input-dir "${input_dir}" \
#         --output-dir "${output_dir}" \
#         --chr "chr18" \
#         --pos-start 55586116 \
#         --pos-end 55586227 \
#         --id "TCF4" \
#         --main-motifs "CAG,CGG,CAGCGG,GAG"
# done


# Add this AFTER the R script analysis in your existing pipeline
# for combo in "${combinations[@]}"; do
#     genotyper=$(echo "$combo" | cut -d' ' -f1)
#     preset=$(echo "$combo" | cut -d' ' -f2)
    
#     # Set combination-specific paths
#     INPUT_TRGT_DIR="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}"
#     OUTPUT_DIR_TRGT="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/custom_TRGTv3.0_${genotyper}_${preset}_plots/custom_TRGTv3.0_plot"
#     REPEAT_DIR="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/custom_TRGTv3.0_${genotyper}_${preset}_plots/custom_bed"
    
#     # Create output directory
#     mkdir -p "${OUTPUT_DIR_TRGT}"

#     echo "Generating TRGT plots for ${genotyper}_${preset}"
    

#     for sample_i in ${INPUT_TRGT_DIR}/*/*.spanning.bam


#         do
#             # original 
#             # sample_dir=$(echo $sample_i | cut -f 11 -d "/")
#             # sample=$(basename $sample_i | cut -f 1 -d ".")
#             # short_sample=$( echo ${sample} |  cut -f 3-9 -d "_")

#             # vcf=$(ls ${INPUT_TRGT_DIR}/${sample_dir}/${sample}.vcf.gz)
#             # bam=$(ls ${INPUT_TRGT_DIR}/${sample_dir}/${sample}.spanning.bam)

#             # extracthifi
#             sample=$(basename $sample_i | cut -f 1 -d ".")
#             short_sample=$( echo ${sample} |  cut -f 3-9 -d "_")

#             sample_pacbio=$(echo "$sample" | cut -d"_" -f3)
#             number=$(echo "$sample" | cut -d"_" -f4)
#             initials=$(echo "$sample" | cut -d"_" -f5)
#             sample_dir="${sample_pacbio}_${number}_${initials}"

#             if [[ "$sample_dir" == cornea_* ]]; then
#                 sample_dir=${sample_dir#cornea_}
#             fi

#             if [[ "$short_sample" == cornea_* ]]; then
#                 short_sample=${short_sample#cornea_}
#             fi

#             echo $sample_dir
#             echo $sample
#             echo $short_sample

#             vcf=$(ls ${INPUT_TRGT_DIR}/methylation/${sample}.vcf.gz)
#             bam=$(ls ${INPUT_TRGT_DIR}/methylation/${sample}.spanning.bam)


#             # REPEAT=$(ls ${REPEAT_DIR}/${sample_dir}/motifs_phased_*${short_sample}*.bed)
#             REPEAT=$(ls ${REPEAT_DIR}/*/${short_sample}*.bed)

#             echo $REPEAT


#             mkdir -p ${OUTPUT_DIR_TRGT}/$sample_dir

#             # echo "TRGT is running on ${sample}"

#             ${TRGT} plot \
#                 --genome ${REF} \
#                 --repeats ${REPEAT} \
#                 --vcf ${vcf} \
#                 --spanning-reads ${bam} \
#                 --repeat-id TCF4 \
#                 --image ${OUTPUT_DIR_TRGT}/$sample_dir/allele_${short_sample}.svg \
#                 --plot-type allele


#             ${TRGT} plot \
#                 --genome ${REF} \
#                 --repeats ${REPEAT} \
#                 --vcf ${vcf} \
#                 --spanning-reads ${bam} \
#                 --repeat-id TCF4 \
#                 --image ${OUTPUT_DIR_TRGT}/$sample_dir/waterfall_${short_sample}.svg \
#                 --plot-type waterfall

#         done
# done


# # per allele data
# # # extract interruptions

# # Add this AFTER the database creation loop (outside both main loops)
# # Separate R analysis loop
# for combo in "${combinations[@]}"; do
#     genotyper=$(echo "$combo" | cut -d' ' -f1)
#     preset=$(echo "$combo" | cut -d' ' -f2)
    
#     # Define paths
#     input_db="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/allele_db_TRGTv3.0_${genotyper}_${preset}/FECD_alleles.txt"
#     output_dir="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/per_allele_TRGTv3.0_${genotyper}_${preset}"
#     bam_base="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}"

#     echo "${input_db}"

#     # Create output directory
#     mkdir -p "${output_dir}"

#     echo "Running R analysis for ${genotyper}_${preset}"
#     Rscript --vanilla run_pipeline_per_allele_extract_interruptions.R  \
#         --input "${input_db}" \
#         --output "${output_dir}" \
#         --bambase "${bam_base}" \
#         --genotyper "${genotyper}" \
#         --preset "${preset}"

    
#     # Error handling
#     if [ $? -ne 0 ]; then
#         echo "ERROR: R analysis failed for ${genotyper}_${preset}"
#         exit 1
#     fi
# done


# creating TRGT based graphpad input


# for combo in "${combinations[@]}"; do
#     genotyper=$(echo "$combo" | cut -d' ' -f1)
#     preset=$(echo "$combo" | cut -d' ' -f2)
    
#     # Set combination-specific paths
#     INPUT_TRGT_DIR="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}"
#     OUTPUT_DIR_TRGT="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/graphpad_input_TRGTv3.0_${genotyper}_${preset}"
  
    
#     # Create output director
#     mkdir -p "${OUTPUT_DIR_TRGT}"

#     echo "Generating graphpad input for ${genotyper}_${preset}"
    

#     for sample_i in ${INPUT_TRGT_DIR}/*/*.spanning.bam


#         do
           
#             #  original
#             # sample_dir=$(echo $sample_i | cut -f 11 -d "/")
#             # sample=$(basename $sample_i | cut -f 1 -d ".")
#             # short_sample=$( echo ${sample} |  cut -f 3-9 -d "_")

#             # bam=$(ls ${INPUT_TRGT_DIR}/${sample_dir}/${sample}.spanning.bam)

#             # echo $sample_dir
#             # echo $sample


#             # extracthifi
#             sample=$(basename $sample_i | cut -f 1 -d ".")
#             short_sample=$( echo ${sample} |  cut -f 3-9 -d "_")

#             sample_pacbio=$(echo "$sample" | cut -d"_" -f3)
#             number=$(echo "$sample" | cut -d"_" -f4)
#             initials=$(echo "$sample" | cut -d"_" -f5)
#             sample_dir="${sample_pacbio}_${number}_${initials}"

#             if [[ "$sample_dir" == cornea_* ]]; then
#                 sample_dir=${sample_dir#cornea_}
#             fi

#             if [[ "$short_sample" == cornea_* ]]; then
#                 short_sample=${short_sample#cornea_}
#             fi

#             echo $sample_dir
#             echo $sample
#             echo $short_sample

#             vcf=$(ls ${INPUT_TRGT_DIR}/methylation/${sample}.vcf.gz)
#             bam=$(ls ${INPUT_TRGT_DIR}/methylation/${sample}.spanning.bam)

#             mkdir -p ${OUTPUT_DIR_TRGT}/$sample_dir

#             # Create output file with header
#             output_file="${OUTPUT_DIR_TRGT}/${sample_dir}/TRGT_reads_${short_sample}.txt"
#             echo -e "read_ID\tphase\tallele\tCAG_repeat\tinterruption" > "$output_file"



#             samtools view "$bam" | while IFS=$'\t' read -r -a fields; do
                        
                        
#                         read_ID_part="${fields[0]}"
#                         read_ID=$(echo "$read_ID_part" | cut -d'/' -f2)
                        
#                         # Extract phase from optional fields
#                         phase=""
#                         for field in "${fields[@]:11}"; do
#                             if [[ "$field" == AL:i:* ]]; then
#                                 phase=$(echo "$field" | cut -d':' -f3)
#                                 break
#                             fi
#                         done
                        
#                         allele="${fields[9]}"
                       
                        
#                         # Extract CAG region
#                         if [[ "$allele" == *CAG* ]]; then
#                             allele=$(echo "$allele" | grep -o 'CAG.*CAG')
#                         else
#                             allele=""
#                         fi
                        
#                         if [ -z "$allele" ]; then
#                             continue
#                         fi
                        
#                         CAG_repeat=$(echo "$allele" | grep -o "CAG" | wc -l)
#                         interruption=$(echo "$allele" | sed 's/CAG/:/g' | sed 's/^:*//;s/:*$//;s/:*:/:/g')
                        
#                         echo -e "${read_ID}\t${phase}\t${allele}\t${CAG_repeat}\t${interruption}" >> "$output_file"
#                     done
#                 done
#             done


# creating SNP based phasing with all combinations



ALL_SNP=(55587510 55586850 55586797 55585658 55585157 55585054 55586153)

EXCLUDE=("pacbio_1_Control" "pacbio_2_Control" "pacbio_3_Control" "pacbio_4_Control" "sample_10_WW")

for bam in ${OUTPUT_DIR}/mapped_bam/*/*.bam 

    do

        trgt_sample_name=$( basename $bam | cut -f 1 -d "." | cut --complement -f 1 -d "_" | sed 's/^blood_//;s/^cornea_//;s/^imm_//')

        sample_name=$( basename $bam | cut -f 1 -d "." | cut --complement -f 1 -d "_" )

        sample_dir=$( echo $bam | cut -f 10 -d "/")


        echo ${sample_name}
        echo ${sample_dir}

        # 🔄 Skip excluded samples
        if [[ " ${EXCLUDE[*]} " =~ " ${sample_dir} " ]]; then
            echo "Skipping excluded sample: ${sample_dir}"
            continue
        fi

        echo "Phasing $sample_name"

        for SNP in ${ALL_SNP[@]}

            do 

                echo "Phasing ${sample_name} with ${SNP}"

                mkdir -p ${OUTPUT_DIR}/Phasing/${sample_dir}/{temporary_bam,read_ID,base,genotype,repeat_genotype,phased_reads}

                base_pos1=$(($SNP-1))
                base_pos2=$(($SNP+1))
                base_range=$( echo "chr18:${base_pos1}-${base_pos2}")

                echo $base_range
        
                samtools view $bam $base_range -b -o ${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam
                
                samtools index ${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam

                samtools view ${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam chr18:${SNP} | grep -o '/[0-9]*/ccs' | grep -o '[0-9]*' > ${OUTPUT_DIR}/Phasing/${sample_dir}/read_ID/chr18_${SNP}_${sample_name}_read_ID.txt

                # there is reference sequence and other information in the first 3 rows
                samtools tview -p chr18:${SNP} -d T ${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam | grep -o '^.' | tail -n+4 > ${OUTPUT_DIR}/Phasing/${sample_dir}/base/chr18_${SNP}_${sample_name}.base.txt

                paste -d "," ${OUTPUT_DIR}/Phasing/${sample_dir}/read_ID/chr18_${SNP}_${sample_name}_read_ID.txt ${OUTPUT_DIR}/Phasing/${sample_dir}/base/chr18_${SNP}_${sample_name}.base.txt > ${OUTPUT_DIR}/Phasing/${sample_dir}/genotype/chr18_${SNP}_${sample_name}.csv


                while IFS= read -r line; do


                for combo in "${combinations[@]}"; do
                    genotyper=$(echo "$combo" | cut -d' ' -f1)
                    preset=$(echo "$combo" | cut -d' ' -f2)
                    
                    # Set combination-specific paths
                    INPUT_TRGT_DIR="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/sorted_TRGTv3.0_${genotyper}_${preset}/methylation"
                    OUTPUT_DIR_TRGT="${OUTPUT_DIR}/TRGTv3.0_combinations/${genotyper}_${preset}/SNP_phased_TRGTv3.0_${genotyper}_${preset}"

                    mkdir -p ${OUTPUT_DIR_TRGT}/${sample_dir}


                    read_ID=$(echo ${line} | cut -f 1 -d ",") 
                    base=$(echo ${line} | cut -f 2 -d ",")
                    allele=$(samtools view  ${INPUT_TRGT_DIR}/sorted_trgt_${trgt_sample_name}.spanning.bam | grep /${read_ID}/ | grep -o CAG.*CAG )
                    CAG_repeat=$( echo ${allele} | grep -o "CAG" | wc -l)
                    interruption=$(echo ${allele} |sed 's/CAG/:/g' | sed 's/^:*//;s/:*$//;s/:*:/:/g')

                    echo "${read_ID},${base},${allele},${CAG_repeat},${interruption}" >> ${OUTPUT_DIR_TRGT}/${sample_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv

                    awk -F, '$4 != 0' ${OUTPUT_DIR_TRGT}/${sample_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv > ${OUTPUT_DIR_TRGT}/${sample_dir}/clean_phased_chr18_${SNP}_${trgt_sample_name}.csv

                    done


                done < ${OUTPUT_DIR}/Phasing/${sample_dir}/genotype/chr18_${SNP}_${sample_name}.csv

            done
        
    done



