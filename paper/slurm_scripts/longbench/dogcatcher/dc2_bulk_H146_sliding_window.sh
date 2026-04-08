#!/bin/bash
#SBATCH --job-name=dc_H146_slid
#SBATCH --time=16:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/dogcatcher/dc2_bulk_H146_sliding_window_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/dogcatcher/dc2_bulk_H146_sliding_window_%j.err
set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R --bam /scratch/alpine/mame5141/longbench/aligned/H146/H146_Illumina_Aligned.sortedByCoord.out.bam --gtf /projects/mame5141/references/hg38/gencode_genes.gtf --output_dir /scratch/alpine/mame5141/longbench/dogcatcher/bulk_illumina/H146_sliding_window --sample_name H146_bulk_sliding_window --detector sliding_window --window_size 100 --coverage_pct 0.10 --min_dog_length 4000 --threads 8
