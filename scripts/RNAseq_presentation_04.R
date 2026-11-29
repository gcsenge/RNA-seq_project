counts_df <- read.table("/home/lkax7m/OMICS/RNAseq_presentation/0040_counts/combined_counts.tsv", 
                        header = TRUE, 
                        row.names = 1)
View(counts_df)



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
        las = 2, 
        main = "CPM (Counts Per Million) normalization",
        ylab = "log2(CPM + 1)",
        cex.main = 1.5,
        cex.lab = 1.4, 
        cex.axis = 1.2)                 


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
View(rpkm_df)

colSums(rpkm)

#boxplot
png("/home/lkax7m/OMICS/RNAseq_presentation/rpkm_norm_distr.png", width = 800, height = 600)

boxplot(x = log2(rpkm_df + 1),                   
        col = c(rep("darkred", 3),               
                rep("gray", 3)),                  
        las = 2, 
        main = "RPKM (Reads Per Kilo base of transcript per Million mapped reads) normalization",
        ylab = "log2(RPKM + 1)",
        cex.main = 1.5,
        cex.lab = 1.4,
        cex.axis = 1.2)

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

print(dds)

dds <- dds[rowSums(counts(dds)) > 1, ]

dds <- DESeq(dds)


#results(dds)
#sig_res <- res[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1), ]



#Rlog transformation and PCA
############################

rld <- rlog(dds)

png("/home/lkax7m/OMICS/RNAseq_presentation/rlog_pca_plot.png", width = 800, height = 600)

plotPCA(rld,
        ntop = 500,
        intgroup = "group")

dev.off()




#RLE (Relative Log Expression) plot
###################################

library(EDASeq)

png("/home/lkax7m/OMICS/RNAseq_presentation/RLE_plots.png", width = 1200, height = 600)

par(mfrow = c(1, 2))

plotRLE(countData, 
        outline = FALSE, 
        ylim = c(-4, 4), 
        col = c(rep("darkred", 3), rep("gray", 3)),
        main = "Raw Counts", 
        las = 2)

plotRLE(counts(dds, normalized = TRUE),
        outline = FALSE, 
        ylim = c(-4, 4),
        col = c(rep("darkred", 3), rep("gray", 3)),
        main = "Normalized Counts", 
        las = 2)

dev.off()



# Compare groups (contrast)
###########################

DEresults <- results(dds, contrast = c("group", "AD", "old"))

# Sorting by P-value
####################

DEresults <- DEresults[order(DEresults$pvalue), ]


# shows a summary of the results
print(DEresults)

summary(DEresults)




# Visualization of DE results
#############################

# MA plot
#########

png("/home/lkax7m/OMICS/RNAseq_presentation/MA_plot.png", width = 800, height = 600)

plotMA(object = dds, ylim = c(-5, 5))

dev.off()



# Volcano plot
##############
library(EnhancedVolcano)
png("/home/lkax7m/OMICS/RNAseq_presentation/volcano_plot.png", width = 1000, height = 900)

EnhancedVolcano(DEresults,
                lab = rownames(DEresults),
                x = "log2FoldChange",
                y = "pvalue",
                pCutoff = 0.05,
                FCcutoff = 1,
                title = "Differential Expression: AD vs old",
                pointSize = 2,
                labSize = 3)

dev.off()


#Save significant genes to file
###############################

write.table(DEresults, 
            file = "/home/lkax7m/OMICS/RNAseq_presentation/DESeq2_all_results.tsv", 
            sep = "\t", 
            quote = FALSE)

write.table(subset(DEresults, padj < 0.05 & abs(log2FoldChange) > 1),
            file = "/home/lkax7m/OMICS/RNAseq_presentation/DESeq2_significant.tsv",
            sep = "\t",
            quote = FALSE)




# Functional enrichment analysis
################################

write.csv(DEresults, "/home/lkax7m/OMICS/RNAseq_presentation/DEresults.csv")

# read in the differential expression results
DEresults <- read.csv("/home/lkax7m/OMICS/RNAseq_presentation/DEresults.csv", 
                      row.names = 1)

# remove genes with NA values 
DEresults <- DEresults[!is.na(DEresults$padj), ]

# create the vector of all expressed genes
# as the background gene set
background_set <- rownames(DEresults)

# select genes with adjusted p-values below 0.05
DE <- DEresults[DEresults$padj < 0.05, ]

# select genes with positive log2 fold change
DE <- DE[DE$log2FoldChange > 1, ]

# create the vector of differentially expressed genes
# as the target gene set
target_set <- rownames(DE)


library(mulea)

go_ontology <- read_gmt("/home/lkax7m/OMICS/RNAseq_presentation/GO_BP_Homo_sapiens_GeneSymbol.gmt")
# for technical reasons, change the content of column ontology_id and ontology_name
colnames(go_ontology)[1:2] <- c("ontology_name", "ontology_id")
go_ontology <- go_ontology[,c(2,1,3)]

# Filtering the ontology
go_ontology_filtered <- filter_ontology(gmt = go_ontology,
                                        min_nr_of_elements = 3,
                                        max_nr_of_elements = 400)

ora_model <- ora(gmt = go_ontology_filtered, 
                 element_names = target_set, 
                 background_element_names = background_set, 
                 p_value_adjustment_method = "eFDR", 
                 number_of_permutations = 1000,
                 nthreads = 2,
                 random_seed = 1)

ora_results <- run_test(ora_model)

library(dplyr)

sign_ora_results <- ora_results %>%
  # Arrange the rows by the eFDR values
  arrange(eFDR) %>% 
  # Rows where the eFDR < 0.05
  filter(eFDR < 0.05)

# Reshapeing the ORA results for visualisation
ora_reshaped_results <- reshape_results(model = ora_model, 
                                        model_results = ora_results, 
                                        # Choosing which column to use for the
                                        #     indication of significance
                                        p_value_type_colname = "eFDR")

png("/home/lkax7m/OMICS/RNAseq_presentation/ORA_lollipop_plot.png", width = 1000, height = 800)
plot_lollipop(reshaped_results = ora_reshaped_results,
              # Upper threshold for the value indicating the significance
              p_value_max_threshold = 0.05,
              # Column that indicates the significance values
              p_value_type_colname = "eFDR")
dev.off()


