#!/bin/bash
#SBATCH --job-name=sn_fo_H1975
#SBATCH --time=6:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/aligned/snRNA/sn_flex_ont_H1975_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/aligned/snRNA/sn_flex_ont_H1975_%j.err
set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
echo "snRNA flexiplex ONT H1975 — $(date)"
zcat /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_ONT.fastq.gz | /projects/mame5141/software/flexiplex/flexiplex -k /scratch/alpine/mame5141/longbench/annotations/sn/H1975_BC_list.txt -s false -l true 2>/dev/null | gzip > /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_ONT.fastq.gz
echo "Aligning..."
zcat /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_ONT.fastq.gz | /projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax splice -uf --secondary=no -t 8 /projects/mame5141/references/hg38/hg38.fa - | samtools sort -@ 8 -o /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_ONT.bam
samtools index /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_ONT.bam
echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_ONT.bam
