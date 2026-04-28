#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

# CHANGE THIS to the folder that contains all the directories in your screenshot
BASE="/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/results/mapped_bam"
cd "$BASE"

# 1) sample_*_*  ->  sample_<number>
for d in sample_*_*; do
  [[ -d "$d" ]] || continue
  num=${d#sample_}; num=${num%%_*}
  new="sample_${num}"
  [[ "$d" == "$new" ]] || mv -n -- "$d" "$new"
done

# 2) pacbio* ending with _Control  ->  drop the trailing _Control
for d in pacbio*_Control; do
  [[ -d "$d" ]] || continue
  new="${d%_Control}"
  [[ "$d" == "$new" ]] || mv -n -- "$d" "$new"
done
