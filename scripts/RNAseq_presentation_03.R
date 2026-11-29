library(tidyverse)

#COMBINED COUNTS
################

files <- list.files("/home/lkax7m/OMICS/RNAseq_presentation/0040_counts", pattern = "_counts.tsv$", full.names = TRUE)

counts_list <- lapply(files, function(file) {
  lines <- readLines(file)
  
  sample_name <- lines[1] %>%
    basename() %>%
    gsub("_hisat2.sorted.bam", "", .) %>%
    gsub("HS_RNAseq_", "", .)  # pl. "AD1"
  
  df <- read.table(text = lines[-1], header = FALSE, col.names = c("GeneID", sample_name))
  
  return(df)
})

counts_df <- reduce(counts_list, full_join, by = "GeneID")

rownames(counts_df) <- counts_df$GeneID
counts_df$GeneID <- NULL

write.table(counts_df, file = "/home/lkax7m/OMICS/RNAseq_presentation/0040_counts/combined_counts.tsv", sep = "\t", quote = FALSE, col.names = NA)

head(counts_df)
View(counts_df)


colSums(counts_df)


#READ COUNT DISTRIBUTION
########################

# open a file to save the plot
png("/home/lkax7m/OMICS/RNAseq_presentation/boxplot_output.png", width = 800, height = 600)

boxplot(log2(counts_df + 1),
        col = c(rep("darkred", 3),
                rep("grey", 3)), 
        las = 2,
        main = "Read count distribution per sample",
        ylab = "log2(read count + 1)")                 


# close the file
dev.off()




#CPM (Counts Per Million) normalization
#######################################

cpm <- apply(X = counts_df[, 1:6], 
             MARGIN = 2, 
             FUN = function(x) x/sum(as.numeric(x)) * 10^6)

head(cpm)

colSums(cpm)

# distribution of the log2 CPM normalized counts with boxplot
png("/home/lkax7m/OMICS/RNAseq_presentation/cpm_norm_dist.png", width = 800, height = 600)

boxplot(log2(cpm + 1),
        col = c(rep("darkred", 3),
                rep("grey", 3)), 
        las = 2)                 


# close the file
dev.off()




#GENE LENGTH FROM GTF
#####################

gene_lengths <- read.table("/home/lkax7m/OMICS/RNAseq_presentation/gene_lengths.tsv", header = FALSE, col.names = c("GeneID", "Length"))
View(gene_lengths)
#counts_df$Length <- gene_lengths$Length[match(rownames(counts_df), gene_lengths$GeneID)]
head(gene_lengths)
head(counts_df)

nrow(counts_df)
nrow(gene_lengths)

# 1. Assume:
# - rownames(counts_df) = gene IDs
# - gene_lengths$GeneID = same gene ID (but can be in different order)

# 2. We pair them together:
matching_lengths <- gene_lengths$Length[match(rownames(counts_df), gene_lengths$GeneID)]

# 3. We add it to counts_df as a new column:
counts_df$Length <- matching_lengths
View(counts_df)



#RPKM (Reads Per Kilo base of transcript per Million mapped reads) normalization
################################################################################

geneLengths <- counts_df$Length

rpkm <- apply(counts_df[, 1:6], 2, function(x) {
  1e9 * x / geneLengths / sum(x)
})

rpkm_df <- as.data.frame(rpkm)

head(rpkm_df)

colSums(rpkm)

#boxplot
png("/home/lkax7m/OMICS/RNAseq_presentation/rpkm_norm_distr.png", width = 800, height = 600)

boxplot(x = log2(rpkm_df + 1),                   
        col = c(rep("darkred", 3),               
                rep("gray", 3)),                  
        las = 2)

dev.off()



#HEATMAP
########

V <- apply(rpkm_df, 1, var)

selectedGenes <- names(sort(V, decreasing = TRUE))[1:100]

library(pheatmap)

pheatmap(rpkm_df[selectedGenes, ],
         scale = "row",          # soronként normalizál (gének közti eltérés láthatóbb)
         show_rownames = FALSE, # génnevek elrejtése (helyhiány miatt)
         cluster_cols = TRUE,   # minták automatikus fürtözése
         clustering_distance_cols = "euclidean",
         main = "Top 100 variable genes (RPKM)")
png("/home/lkax7m/OMICS/RNAseq_presentation/rpkm_heatmap_top100.png", width = 900, height = 900)
pheatmap(rpkm_df[selectedGenes, ],
         scale = "row",
         show_rownames = FALSE,
         cluster_cols = TRUE,
         main = "Top 100 variable genes (RPKM)")
dev.off()



# A minták sorrendje a rpkm_df oszlopai alapján
sample_names <- colnames(rpkm_df)

# Csoport hozzárendelés minta szerint
condition <- ifelse(grepl("^AD", sample_names), "AD", "old")

# Annotációs data frame (oszloponkénti metaadat)
annotation_col <- data.frame(Group = condition)
rownames(annotation_col) <- sample_names

# Csoport színek (AD = szürke, old = piros)
annotation_colors <- list(Group = c("AD" = "darkred", "old" = "grey"))

pheatmap(rpkm_df[selectedGenes, ],
         scale = "row",
         show_rownames = FALSE,
         cluster_cols = TRUE,
         annotation_col = annotation_col,
         annotation_colors = annotation_colors,
         main = "Top 100 variable genes with sample annotation")

png("/home/lkax7m/OMICS/RNAseq_presentation/rpkm_heatmap_annotated.png", width = 900, height = 900)
pheatmap(rpkm_df[selectedGenes, ],
         scale = "row",
         show_rownames = FALSE,
         cluster_cols = TRUE,
         annotation_col = annotation_col,
         annotation_colors = annotation_colors,
         main = "Top 100 variable genes with annotation")
dev.off()



#PCA (Principal Component Analysis) of the samples based on the RPKM normalized counts of the top 100 most variable genes
#########################################################################################################################

#colData
sample_names <- colnames(rpkm_df)

group <- ifelse(grepl("^AD", sample_names), "AD", "old")

colData <- data.frame(
  sample = sample_names,
  group = group
)
rownames(colData) <- sample_names


#PCA
library(stats)
library(ggplot2)
library(ggfortify)

M <- t(rpkm_df[selectedGenes, ])

M <- log2(M + 1)

pcaResults <- prcomp(M)

png("/home/lkax7m/OMICS/RNAseq_presentation/pca_plot_rpkm.png", width = 800, height = 600)

autoplot(pcaResults, 
         data = colData, 
         colour = "group",
         size = 4) +        
  theme_minimal() +
  ggtitle("PCA plot of top 100 variable genes (RPKM)")

dev.off()




#DESeq2
#######

# Only the first 6 columns (sample columns), without 'Length'
countData <- as.matrix(counts_df[, 1:6])

all(colnames(countData) == rownames(colData))

library(DESeq2)

dds <- DESeqDataSetFromMatrix(countData = countData,
                              colData = colData,
                              design = ~ group)

dds <- dds[rowSums(counts(dds)) > 1, ]

dds <- DESeq(dds)

res <- results(dds)
head(res)

sig_res <- res[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1), ]















