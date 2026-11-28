#########
#TRIMMING
#########


# Calling the package
library("ShortRead")

# Reading fastq file contains the forward reads
fq_AD1 <- readFastq("/home/lkax7m/OMICS/RNAseq_presentation/0000_fastq/HS_RNAseq_AD1.fastq.gz")
fq_AD2 <- readFastq("/home/lkax7m/OMICS/RNAseq_presentation/0000_fastq/HS_RNAseq_AD2.fastq.gz")
fq_AD3 <- readFastq("/home/lkax7m/OMICS/RNAseq_presentation/0000_fastq/HS_RNAseq_AD3.fastq.gz")
fq_old1 <- readFastq("/home/lkax7m/OMICS/RNAseq_presentation/0000_fastq/HS_RNAseq_old1.fastq.gz")
fq_old2 <- readFastq("/home/lkax7m/OMICS/RNAseq_presentation/0000_fastq/HS_RNAseq_old2.fastq.gz")
fq_old3 <- readFastq("/home/lkax7m/OMICS/RNAseq_presentation/0000_fastq/HS_RNAseq_old3.fastq.gz")

# Checking the the lengths and the quality scores of the first 10 reads
head(quality(fq_AD1), 10)
head(quality(fq_AD2), 10)
head(quality(fq_AD3), 10)
head(quality(fq_old1), 10)
head(quality(fq_old2), 10)
head(quality(fq_old3), 10)

# Checking the ACII codes of the Phred quality scores of the fastq file
encoding(quality(fq_AD1))
encoding(quality(fq_AD2))
encoding(quality(fq_AD3))
encoding(quality(fq_old1))
encoding(quality(fq_old2))
encoding(quality(fq_old3))

# Trimming the last 5 bases of the reads if there is a lower than 20 quality score
fq_AD1_trimmed <- trimTails(fq_AD1, k = 5, a = 5)
fq_AD2_trimmed <- trimTails(fq_AD2, k = 5, a = 5)
fq_AD3_trimmed <- trimTails(fq_AD3, k = 5, a = 5)
fq_old1_trimmed <- trimTails(fq_old1, k = 5, a = 5)
fq_old2_trimmed <- trimTails(fq_old2, k = 5, a = 5)
fq_old3_trimmed <- trimTails(fq_old3, k = 5, a = 5)

# Checking the the lengths and the quality scores of the first 10 trimmed reads
head(quality(fq_AD1_trimmed), 10)
head(quality(fq_AD2_trimmed), 10)
head(quality(fq_AD3_trimmed), 10)
head(quality(fq_old1_trimmed), 10)
head(quality(fq_old2_trimmed), 10)
head(quality(fq_old3_trimmed), 10)

# Creating a new directory
dir.create("/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming")

# Writing out the trimmed fastq file
writeFastq(fq_AD1_trimmed, 
           "/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming/HS_RNAseq_AD1_trimmed.fastq.gz", 
           compress = FALSE)
writeFastq(fq_AD2_trimmed, 
           "/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming/HS_RNAseq_AD2_trimmed.fastq.gz", 
           compress = FALSE)
writeFastq(fq_AD3_trimmed, 
           "/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming/HS_RNAseq_AD3_trimmed.fastq.gz", 
           compress = FALSE)
writeFastq(fq_old1_trimmed, 
           "/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming/HS_RNAseq_old1_trimmed.fastq.gz", 
           compress = FALSE)
writeFastq(fq_old2_trimmed, 
           "/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming/HS_RNAseq_old2_trimmed.fastq.gz", 
           compress = FALSE)
writeFastq(fq_old3_trimmed, 
           "/home/lkax7m/OMICS/RNAseq_presentation/0020_trimming/HS_RNAseq_old3_trimmed.fastq.gz", 
           compress = FALSE)














