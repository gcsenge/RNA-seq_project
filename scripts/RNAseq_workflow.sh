#!/bin/bash

# Working directory
WORK_DIR="/home/user/OMICS/RNAseq_presentation"

# -----------------
# 1. Download data
# -----------------
mkdir /home/user/OMICS/RNAseq_presentation/0000_fastq

nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158133 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158133.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158133.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158138 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158139 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158139.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158139.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158131 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158131.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158131.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158132 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158132.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158132.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158134 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158134.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158134.err &

# Create symbolic links
ln -s ${WORK_DIR}/0000_fastq/SRR12158133.fastq.gz ${WORK_DIR}/0000_fastq/HS_RNAseq_AD1.fastq
ln -s ${WORK_DIR}/0000_fastq/SRR12158138.fastq.gz ${WORK_DIR}/0000_fastq/HS_RNAseq_AD2.fastq
ln -s ${WORK_DIR}/0000_fastq/SRR12158139.fastq.gz ${WORK_DIR}/0000_fastq/HS_RNAseq_AD3.fastq
ln -s ${WORK_DIR}/0000_fastq/SRR12158131.fastq.gz ${WORK_DIR}/0000_fastq/HS_RNAseq_old1.fastq
ln -s ${WORK_DIR}/0000_fastq/SRR12158132.fastq.gz ${WORK_DIR}/0000_fastq/HS_RNAseq_old2.fastq
ln -s ${WORK_DIR}/0000_fastq/SRR12158134.fastq.gz ${WORK_DIR}/0000_fastq/HS_RNAseq_old3.fastq

# -------------------------------
# 2. Quality Control with FastQC
# -------------------------------

fastqc -o ${WORK_DIR}/0010_fastqc/ ${WORK_DIR}/0000_fastq/HS_RNAseq_AD1.fastq
fastqc -o ${WORK_DIR}/0010_fastqc/ ${WORK_DIR}/0000_fastq/HS_RNAseq_AD2.fastq
fastqc -o ${WORK_DIR}/0010_fastqc/ ${WORK_DIR}/0000_fastq/HS_RNAseq_AD3.fastq
fastqc -o ${WORK_DIR}/0010_fastqc/ ${WORK_DIR}/0000_fastq/HS_RNAseq_old1.fastq
fastqc -o ${WORK_DIR}/0010_fastqc/ ${WORK_DIR}/0000_fastq/HS_RNAseq_old2.fastq
fastqc -o ${WORK_DIR}/0010_fastqc/ ${WORK_DIR}/0000_fastq/HS_RNAseq_old3.fastq

# ------------
# 3. Trimming
# ------------
code in R Studio Server: RNAseq_presentation_01_trimming.R

# ------------
# 4. FastQC after Trimming
# ------------

fastqc -o ${WORK_DIR}/0011_fastqc/ ${WORK_DIR}/0020_trimming/HS_RNAseq_AD1_trimmed.fastq
fastqc -o ${WORK_DIR}/0011_fastqc/ ${WORK_DIR}/0020_trimming/HS_RNAseq_AD2_trimmed.fastq
fastqc -o ${WORK_DIR}/0011_fastqc/ ${WORK_DIR}/0020_trimming/HS_RNAseq_AD3_trimmed.fastq
fastqc -o ${WORK_DIR}/0011_fastqc/ ${WORK_DIR}/0020_trimming/HS_RNAseq_old1_trimmed.fastq
fastqc -o ${WORK_DIR}/0011_fastqc/ ${WORK_DIR}/0020_trimming/HS_RNAseq_old2_trimmed.fastq
fastqc -o ${WORK_DIR}/0011_fastqc/ ${WORK_DIR}/0020_trimming/HS_RNAseq_old3_trimmed.fastq

# --------------
# 5. Alignment
# --------------

nohup hisat2 -p 5 --dta -x /shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/hisat2_index/Homo_sapiens.GRCh38.dna.toplevel \
-U ${WORK_DIR}/0020_trimming/HS_RNAseq_AD1_trimmed.fastq \
-S ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.sam \
> ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.log 2> ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.err &

nohup hisat2 -p 5 --dta -x /shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/hisat2_index/Homo_sapiens.GRCh38.dna.toplevel \
-U ${WORK_DIR}/0020_trimming/HS_RNAseq_AD2_trimmed.fastq \
-S ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.sam \
> ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.log 2> ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.err &

nohup hisat2 -p 5 --dta -x /shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/hisat2_index/Homo_sapiens.GRCh38.dna.toplevel \
-U ${WORK_DIR}/0020_trimming/HS_RNAseq_AD3_trimmed.fastq \
-S ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.sam \
> ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.log 2> ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.err &

nohup hisat2 -p 5 --dta -x /shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/hisat2_index/Homo_sapiens.GRCh38.dna.toplevel \
-U ${WORK_DIR}/0020_trimming/HS_RNAseq_old1_trimmed.fastq \
-S ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.sam \
> ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.log 2> ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.err &

nohup hisat2 -p 5 --dta -x /shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/hisat2_index/Homo_sapiens.GRCh38.dna.toplevel \
-U ${WORK_DIR}/0020_trimming/HS_RNAseq_old2_trimmed.fastq \
-S ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.sam \
> ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.log 2> ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.err &

nohup hisat2 -p 5 --dta -x /shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/hisat2_index/Homo_sapiens.GRCh38.dna.toplevel \
-U ${WORK_DIR}/0020_trimming/HS_RNAseq_old3_trimmed.fastq \
-S ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.sam \
> ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.log 2> ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.err &

rm ${WORK_DIR}/0020_trimming/HS_RNAseq_AD1_trimmed.fastq
rm ${WORK_DIR}/0020_trimming/HS_RNAseq_AD2_trimmed.fastq
rm ${WORK_DIR}/0020_trimming/HS_RNAseq_AD3_trimmed.fastq
rm ${WORK_DIR}/0020_trimming/HS_RNAseq_old1_trimmed.fastq
rm ${WORK_DIR}/0020_trimming/HS_RNAseq_old2_trimmed.fastq
rm ${WORK_DIR}/0020_trimming/HS_RNAseq_old3_trimmed.fastq

# ------------
# 6. Sorting
# ------------

nohup samtools sort ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.sam -o ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.sorted.bam > sort.log 2>&1 &
nohup samtools sort ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.sam -o ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.sorted.bam > sort.log 2>&1 &
nohup samtools sort ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.sam -o ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.sorted.bam > sort.log 2>&1 &
nohup samtools sort ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.sam -o ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.sorted.bam > sort.log 2>&1 &
nohup samtools sort ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.sam -o ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.sorted.bam > sort.log 2>&1 &
nohup samtools sort ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.sam -o ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.sorted.bam > sort.log 2>&1 &

rm ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.sam
rm ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.sam
rm ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.sam
rm ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.sam
rm ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.sam
rm ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.sam

# ------------------------
# 7. QC of the alignment
# ------------------------

bamtools stats -in ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.sorted.bam
bamtools stats -in ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.sorted.bam
bamtools stats -in ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.sorted.bam
bamtools stats -in ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.sorted.bam
bamtools stats -in ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.sorted.bam
bamtools stats -in ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.sorted.bam

# ------------
# 8. Indexing
# ------------

samtools index ${WORK_DIR}/0030_alignment/HS_RNAseq_AD1_hisat2.sorted.bam
samtools index ${WORK_DIR}/0030_alignment/HS_RNAseq_AD2_hisat2.sorted.bam
samtools index ${WORK_DIR}/0030_alignment/HS_RNAseq_AD3_hisat2.sorted.bam
samtools index ${WORK_DIR}/0030_alignment/HS_RNAseq_old1_hisat2.sorted.bam
samtools index ${WORK_DIR}/0030_alignment/HS_RNAseq_old2_hisat2.sorted.bam
samtools index ${WORK_DIR}/0030_alignment/HS_RNAseq_old3_hisat2.sorted.bam

# -----------------------
# 9. Gene quantification
# -----------------------
code in R Studio Server: RNAseq_presentation_02_read_counting.R

# ------------------------------------------------------------------------
# 10. Differential expression analysis and functional enrichment analysis
# ------------------------------------------------------------------------
code in R Studio Server: RNAseq_presentation_03.R and RNAseq_presentation_04.R

