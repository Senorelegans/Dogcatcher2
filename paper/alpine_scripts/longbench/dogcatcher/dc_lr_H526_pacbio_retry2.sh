#!/bin/bash
#SBATCH --job-name=lr_H526_pb
#SBATCH --time=2:00:00
#SBATCH --ntasks=16
#SBATCH --mem=0
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/dogcatcher/dc_lr_H526_pacbio_retry2_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/dogcatcher/dc_lr_H526_pacbio_retry2_%j.err
set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R --bam /scratch/alpine/mame5141/longbench/aligned/H526/H526_PacBio_aligned.bam --gtf /projects/mame5141/references/hg38/gencode_genes.gtf --output_dir /scratch/alpine/mame5141/longbench/dogcatcher/longread_truth/H526_pacbio --sample_name H526_pacbio --mode longread --platform pacbio --min_dog_length 4000 --threads 16
