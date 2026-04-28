#!/usr/bin/env python3
import re
from pathlib import Path

# >>> set this to your root with the sample_* folders <<<
BASE = Path("/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/results/mapped_bam")

pat = re.compile(r"^mapped_(blood|cornea)_sample_(\d{1,2}).*\.bam$")
already_simple = re.compile(r"^mapped_(blood|cornea)_sample_\d{1,2}\.bam$")

skipped = []

for d in sorted(p for p in BASE.iterdir() if p.is_dir()):
    # collect BAMs by tissue
    bams = {"blood": [], "cornea": []}
    for bam in sorted(d.glob("*.bam")):
        m = pat.match(bam.name)
        if m:
            bams[m.group(1)].append(bam)

    # process each tissue independently
    for tissue, lst in bams.items():
        if len(lst) == 0:
            continue
        if len(lst) > 1:
            skipped.append(f"{d.name}: multiple {tissue} BAMs -> {[p.name for p in lst]}")
            continue

        bam = lst[0]
        m = pat.match(bam.name)
        num = m.group(2)
        new_bam_name = f"mapped_{tissue}_sample_{num}.bam"
        new_bam = bam.with_name(new_bam_name)

        # if already simplified, skip quietly
        if already_simple.match(bam.name):
            continue

        print(f"[RENAME] {bam.name}  ->  {new_bam_name}")
        bam.rename(new_bam)

        # move matching .bam.bai if it exists
        old_bai = d / (bam.name + ".bai")  # e.g., old.bam.bai
        if old_bai.exists():
            new_bai = d / (new_bam_name + ".bai")
            print(f"[RENAME] {old_bai.name} -> {new_bai.name}")
            old_bai.rename(new_bai)

print("\nSkipped (ambiguous) files—handle manually:")
for line in skipped:
    print(" -", line)
