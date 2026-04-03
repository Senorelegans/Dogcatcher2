#!/bin/bash
#SBATCH --job-name=sn_H197
#SBATCH --time=1:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/dogcatcher/dc_sn_ill_H1975_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/dogcatcher/dc_sn_ill_H1975_%j.err
set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R --bam /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_illumina.bam --gtf /projects/mame5141/references/hg38/gencode_genes.gtf --output_dir /scratch/alpine/mame5141/longbench/dogcatcher/snRNA_illumina/H1975 --sample_name H1975_snRNA --detector bayesian_changepoint --window_size 100 --coverage_pct 0.10 --min_dog_length 4000 --threads 8
