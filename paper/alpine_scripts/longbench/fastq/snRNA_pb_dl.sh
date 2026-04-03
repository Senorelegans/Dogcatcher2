#!/bin/bash
#SBATCH --job-name=dl_sn_pb
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/fastq/snRNA_pb_dl_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/fastq/snRNA_pb_dl_%j.err

echo "Downloading snRNA PacBio Kinnex (69 GB)..."
echo "Start: $(date)"
curl -L -o /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_PacBio.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/SN_PB.fastq.gz
echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_PacBio.fastq.gz
