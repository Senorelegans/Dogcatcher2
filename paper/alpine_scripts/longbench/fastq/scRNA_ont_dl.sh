#!/bin/bash
#SBATCH --job-name=dl_sc_ont
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/fastq/scRNA_ont_dl_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/fastq/scRNA_ont_dl_%j.err

echo "Downloading scRNA ONT (88 GB)..."
curl -L -o /scratch/alpine/mame5141/longbench/fastq/scRNA/SC_ONT.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/SC_ONT.fastq.gz
ls -lh /scratch/alpine/mame5141/longbench/fastq/scRNA/SC_ONT.fastq.gz
