#!/bin/bash
#SBATCH --job-name=sn_ont
#SBATCH --time=12:00:00
#SBATCH --ntasks=16
#SBATCH --mem=60G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/aligned/snRNA/sn_ont_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/aligned/snRNA/sn_ont_%j.err
set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
echo "snRNA ONT align — $(date)"
/projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax splice -uf --secondary=no -t 16 /projects/mame5141/references/hg38/hg38.fa /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_ONT.fastq.gz | samtools sort -@ 16 -o /scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_ONT_aligned.bam
samtools index /scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_ONT_aligned.bam
echo "Done: $(date)"
