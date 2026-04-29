# PureTarget Long-Read Sequencing

This repository contains analysis scripts used for the PureTarget TCF4 CTG18.1 repeat project.

PureTarget is an amplification-free targeted long-read sequencing approach used to characterise the TCF4 repeat expansion associated with Fuchs endothelial corneal dystrophy (FECD). The workflow supports analysis of repeat size, sequence composition, allele-specific phasing, and CpG methylation from PacBio HiFi reads.

## Repository contents

This repository contains scripts for:

- PacBio HiFi read processing and alignment
- TRGT-based genotyping of the TCF4 CTG18.1 repeat
- Allele/phasing-aware repeat analysis
- CpG methylation calling and summarisation
- Generation of downstream tables and plots for interpretation

## Main workflow

The analysis broadly consists of:

1. Demultiplexing and processing PacBio CCS/HiFi reads
2. Aligning reads to the hg38 reference genome
3. Genotyping the TCF4 repeat using TRGT
4. Separating reads by allele/phase where possible
5. Calling CpG methylation from long-read data
6. Summarising repeat size, interruptions, allele coverage, and methylation patterns

## Notes

Only scripts and lightweight documentation are included in this repository.

The following are intentionally excluded:

- raw sequencing data
- BAM/VCF/FASTQ files
- patient/sample-level sensitive data
- large output directories
- intermediate analysis files
- private configuration files

File paths in the scripts may reflect the original UCL server/NAS environment and may need to be adapted before running elsewhere.

## Project context

This work was carried out as part of a UCL Research Assistant project investigating TCF4 repeat expansions in FECD using targeted long-read sequencing.

## Status

This repository is intended for version control, documentation, and reproducibility of the analysis scripts. It is not a complete standalone analysis package.
