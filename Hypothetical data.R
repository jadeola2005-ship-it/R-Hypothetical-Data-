# Hypothetical DESeq2 results showing expected patterns
res_R620W <- data.frame(
  gene = c("BECN1","ATG5","ATG7","SOD2","PINK1","IL6","IL8","CCL2","MMP1","MMP3"),
  log2FoldChange = c(1.5,1.8,1.3,2.0,1.6,2.5,3.1,2.2,1.9,2.3),
  padj = c(0.001,0.002,0.004,0.0005,0.003,0.0001,0.0001,0.0004,0.002,0.001)
)
GO_results <- data.frame(
  term = c("Autophagy","Response to oxidative stress","Cytokine-mediated signalling"),
  p.adjust = c(0.0008,0.0012,0.0021),
  gene_count = c(3,3,4)
)
PPI <- data.frame(
  protein1 = c("BECN1","ATG5","IL6","MMP1"),
  protein2 = c("ATG7","LC3B","IL8","MMP3"),
  combined_score = c(0.94,0.89,0.82,0.91)
)
pcaData <- data.frame(
  PC1 = c(-2.1,-2.3,-2.0, 2.8,3.0,2.6, 0.5,0.8,0.6),
  PC2 = c(0.4,0.5,0.3, -0.2,-0.3,-0.1, 3.1,2.9,3.0),
  condition = rep(c("WT","R620W","KO"), each=3)
)
ggplot(pcaData, aes(PC1, PC2, colour=condition)) +
  geom_point(size=3) +
  ggtitle("Hypothetical PCA Plot Showing Distinct Clustering by PTPN22 Genotype")

ggplot(GO_results, aes(x=term, y=-log10(p.adjust))) +
  geom_col() +
  ggtitle("Key Pathways Enriched in R620W Fibroblasts")


