#!/bin/bash

# input=/home/nchai/rdss/pure-target/all_data/controls_samples_from_Sarah
prefix=/home/nchai/NiuzhengChai/pure-target/output/mosdepth
panel=/home/nchai/NiuzhengChai/pure-target/output/mosdepth/PureTarget_repeat_expansion_panel_Coordinates.bed
csv=/home/nchai/NiuzhengChai/pure-target/data/sarah_files.csv


tail -n +2 "${csv}" | while IFS=, read -r bam_file output_name; do
    output_name=$(echo "$output_name" | tr -d '\r' | xargs)
    
    # Define output directory
    output_dir="${prefix}/${output_name}"

    if [ -e ${output_dir} ];
        then 
            echo "skip"
        else
        # Run mosdepth
        mkdir -p ${output_dir}

        mosdepth -t4 -x -b ${panel} \
            ${output_dir}/${output_name} \
            ${bam_file}
    fi

done
