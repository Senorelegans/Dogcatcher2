#!/bin/bash
#SBATCH --job-name=dl_H1975
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=8G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/fastq/H1975_dl_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/fastq/H1975_dl_%j.err

S3="https://longbench-data.s3.amazonaws.com/raw/fastq"
BASE=/scratch/alpine/mame5141/longbench/fastq

echo "Downloading H1975..."
echo "Start: $(date)"

curl -L -o /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_R1.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/H1975_S6_R1_001.fastq.gz &
curl -L -o /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_R2.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/H1975_S6_R2_001.fastq.gz &
curl -L -o /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_PacBio.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/H1975_bulk_PB.fastq.gz &
curl -L -o /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_ONT_dRNA.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/H1975_dRNA_ONT.fastq.gz &
wait

echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/fastq/H1975/
