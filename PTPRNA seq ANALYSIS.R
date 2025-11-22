# analysis_pipeline.R

library(tximport)
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(STRINGdb)
library(ggplot2)

# 1. Import quant data
txi <- tximport(files, type="salmon", txOut=FALSE)

# 2. Metadata
coldata <- data.frame(
  row.names = colnames(txi$counts),
  condition = factor(c(rep("WT",3), rep("R620W",3), rep("KO",3)))
)

# 3. DESeq2 analysis
dds <- DESeqDataSetFromTximport(txi, coldata, design=~condition)
dds <- DESeq(dds)
res_R620W <- results(dds, contrast=c("condition","R620W","WT"))

# 4. Significant genes
sig <- rownames(res_R620W)[res_R620W$padj < 0.05]

# 5. Pathway enrichment
GO <- enrichGO(
  gene = sig,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP"
)

# 6. STRING PPI
string_db <- STRINGdb$new(version="12", species=9606)
mapped <- string_db$map(data.frame(gene = sig), "gene")
PPI <- string_db$get_interactions(mapped$STRING_id)
