#!/bin/bash
#SBATCH --job-name=dl_sc_pb
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/fastq/scRNA/sc_pb_resume_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/fastq/scRNA/sc_pb_resume_%j.err

echo "Resuming SC PacBio download..."
curl -L -C - -o /scratch/alpine/mame5141/longbench/fastq/scRNA/SC_PacBio.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/SC_PB.fastq.gz
echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/fastq/scRNA/SC_PacBio.fastq.gz
