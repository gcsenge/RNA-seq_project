library(Rsubread)

counted <- featureCounts(files = "/home/user/OMICS/RNAseq_presentation/0030_alignment/HS_RNAseq_old3_hisat2.sorted.bam",
                         annot.ext = "/shared/omics_data_analysis/DATA/reference_genomes/homo_sapiens/ANNOTATION/Homo_sapiens.GRCh38.113.gtf",
                         isGTFAnnotationFile = T,
                         isPairedEnd = F)

#View(counted$counts)

dir.create("/home/user/OMICS/RNAseq_presentation/0040_counts")

write.table(counted$counts, 
            "/home/user/OMICS/RNAseq_presentation/0040_counts/HS_RNAseq_old3_counts.tsv",
            quote=F, 
            sep="\t")
