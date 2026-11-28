#!/bin/bash

# Working directory
WORK_DIR="/home/user/OMICS/RNAseq_presentation"

# -----------------
# 1. Download data
# -----------------
mkdir /home/user/OMICS/RNAseq_presentation/0000_fastq

nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158133 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158133.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158133.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158138 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158138 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158138 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158138 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.err &
nohup /usr/local/bin/TELEPITETT/SRAtoolkit/sratoolkit.3.0.1-ubuntu64/bin/fastq-dump --split-files -O ${WORK_DIR}/0000_fastq -gzip SRR12158138 > /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.log 2> /home/user/OMICS/RNAseq_presentation/0000_fastq/SRR12158138.err &
