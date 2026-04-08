#!/bin/bash
#SBATCH --job-name=dl_snRNA
#SBATCH --time=8:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=8G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/fastq/snRNA_dl_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/fastq/snRNA_dl_%j.err

S3="https://longbench-data.s3.amazonaws.com/raw/fastq"
BASE=/scratch/alpine/mame5141/longbench/fastq

echo "Downloading snRNA..."
echo "Start: $(date)"

# 10x Illumina
for LANE in L001 L002; do
  for READ in I1 I2 R1 R2; do
    curl -L -o /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_${LANE}_${READ}.fastq.gz ${S3}/SN_GEX_S13_${LANE}_${READ}_001.fastq.gz &
  done
done
wait

# Long reads
curl -L -o /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_PacBio.fastq.gz ${S3}/SN_PB.fastq.gz &
curl -L -o /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_ONT.fastq.gz ${S3}/SN_ONT.fastq.gz &
wait

echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/fastq/snRNA/
