#!/bin/bash
#SBATCH --job-name=dl_sn_ill
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=8G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/fastq/snRNA_illumina_dl_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/fastq/snRNA_illumina_dl_%j.err

echo "Downloading snRNA Illumina 10x..."
echo "Start: $(date)"

for LANE in L001 L002; do
  for READ in I1 I2 R1 R2; do
    curl -L -o /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_${LANE}_${READ}.fastq.gz https://longbench-data.s3.amazonaws.com/raw/fastq/SN_GEX_S13_${LANE}_${READ}_001.fastq.gz &
  done
done
wait

echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_*
