#!/bin/bash
#SBATCH --job-name=sn_fp_H1975
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/aligned/snRNA/sn_flex_pb_H1975_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/aligned/snRNA/sn_flex_pb_H1975_%j.err
set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
echo "snRNA flexiplex PacBio H1975 — $(date)"
zcat /scratch/alpine/mame5141/longbench/fastq/snRNA/SN_PacBio.fastq.gz | /projects/mame5141/software/flexiplex/flexiplex -k /scratch/alpine/mame5141/longbench/annotations/sn/H1975_BC_list.txt -s false -l true 2>/dev/null | gzip > /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_PacBio.fastq.gz
echo "Aligning..."
zcat /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_PacBio.fastq.gz | /projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax splice:hq -uf --secondary=no -t 8 /projects/mame5141/references/hg38/hg38.fa - | samtools sort -@ 8 -o /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_PacBio.bam
samtools index /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_PacBio.bam
echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/aligned/snRNA/H1975_snRNA_PacBio.bam
