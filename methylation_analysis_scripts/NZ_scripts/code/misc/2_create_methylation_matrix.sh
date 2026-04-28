#!/bin/bash

name=mapped_cornea_sample_15_CEC-919_PB_Dec
READS=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases/bam-readcounts/${name}_target_reads.txt
FIBER=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq/${name}.tcf4.cpg.tsv
OUT=/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/2_methylation_matrix
# MATRIx=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test/methylation_matrix_fiberseq_MATRIx_cornea_sample_15_CEC-919_PB_Dec.tsv 


grep -F -f ${READS} ${FIBER} > ${OUT}/fbseq_1pass.tsv

#!/bin/bash

# First pass: Collect absolute reference positions (column 16)
awk -F'\t' '
 $15 != "." && $16 != "." {
    split($16, abs_pos, ",")
    for(i in abs_pos) if(abs_pos[i] != "") print abs_pos[i] + 1
}' "${OUT}/fbseq_1pass.tsv" | sort -nu > abs_positions.tmp

# Create header with absolute positions
{
    printf "fiber"
    while read -r pos; do
        printf "\t%s" "$pos"
    done < abs_positions.tmp
    printf "\n"
} > "${OUT}/${name}_methyl_matrix.tsv"

# Second pass: Generate absolute position matrix
awk -F'\t' -v pos_file="abs_positions.tmp" '
BEGIN {
    # Load absolute positions
    pos_count = 0
    while((getline < pos_file) > 0) {
        abs_positions[++pos_count] = $1
        pos_index[$1] = pos_count
    }
    close(pos_file)
}

 {
    printf "%s", $4  # fiber name
    
    # Create methylation dictionary using absolute positions
    delete current_meth
    if($15 != "." && $16 != ".") {
        split($16, meth_pos, ",")
        for(i in meth_pos) if(meth_pos[i] != "") current_meth[meth_pos[i]]
    }

    # Check against all absolute positions
    for(i=1; i<=pos_count; i++) {
        printf "\t%d", (abs_positions[i] in current_meth ? 1 : 0)
    }
    printf "\n"
}' "${OUT}/fbseq_1pass.tsv" >> "${OUT}/${name}_methyl_matrix.tsv"

rm abs_positions.tmp ${OUT}/fbseq_1pass.tsv











# import pandas as pd
# import numpy as np
# from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
# from scipy.spatial.distance import pdist
# import matplotlib.pyplot as plt

# READS=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test/target_reads.txt
# FIBER=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test/fiberseq_output_cornea_sample_15_CEC-919_PB_Dec.tsv 
# OUT=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test/passed_fiberseq_output_cornea_sample_15_CEC-919_PB_Dec.tsv 

# grep -F -f ${READS} ${FIBER} > ${OUT}


# # Load the data
# df = pd.read_csv('/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test/fiberseq_output_cornea_sample_15_CEC-919_PB_Dec.tsv', sep='\t')

# # Parse ref_5mC positions into lists of integers
# def parse_positions(pos_str):
#     return list(map(int, pos_str.split(','))) if pd.notna(pos_str) else []

# df['ref_5mC_list'] = df['ref_5mC'].apply(parse_positions)

# # Collect all unique genomic positions across all fibers
# all_positions = set()
# for pos_list in df['ref_5mC_list']:
#     all_positions.update(pos_list)
# all_positions = sorted(all_positions)  # Sorted list of unique positions

# # Create binary matrix (rows = fibers, columns = positions)
# methylation_matrix = []
# for _, row in df.iterrows():
#     fiber_positions = set(row['ref_5mC_list'])
#     binary_row = [1 if pos in fiber_positions else 0 for pos in all_positions]
#     methylation_matrix.append(binary_row)

# methylation_matrix = np.array(methylation_matrix)

# # Save matrix with header
# methylation_df = pd.DataFrame(methylation_matrix, columns=all_positions)
# output_matrix_file = '/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/test/methylation_matrix_cornea_sample_15_CEC-919_PB_Dec.tsc'
# methylation_df.to_csv(output_matrix_file, sep='\t', index=False)
# print(f"Matrix saved to {output_matrix_file} with {len(all_positions)} columns")

# # Proceed with clustering (unchanged from your original code)
# distance_matrix = pdist(methylation_matrix, metric='hamming')
# Z = linkage(distance_matrix, method='single')

# # ... [rest of your clustering code] ...
