#!/bin/bash
#SBATCH --job-name=dc_H197_baye
#SBATCH --time=16:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/dogcatcher/dc2_bulk_H1975_bayesian_changepoint_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/dogcatcher/dc2_bulk_H1975_bayesian_changepoint_%j.err
set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R --bam /scratch/alpine/mame5141/longbench/aligned/H1975/H1975_Illumina_Aligned.sortedByCoord.out.bam --gtf /projects/mame5141/references/hg38/gencode_genes.gtf --output_dir /scratch/alpine/mame5141/longbench/dogcatcher/bulk_illumina/H1975_bayesian_changepoint --sample_name H1975_bulk_bayesian_changepoint --detector bayesian_changepoint --window_size 100 --coverage_pct 0.10 --min_dog_length 4000 --threads 8
