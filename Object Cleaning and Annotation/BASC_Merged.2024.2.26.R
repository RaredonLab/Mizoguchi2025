### MERGING of the BSL1 and BDL1 datasets, performed on February 26th, 2024.
install.packages('Seurat')
library(Seurat)


load("~/Satoshi_Data/BASC_Filtered/bascSimple_annotated.2024.2.19.Robj")
load("~/Satoshi_Data/BASC_Vent_Filtered/BDL1_annotated.2024.2.19.Robj")


bascSimple$orig.ident <- "BSL1"
BDL1$orig.ident <-"BDL1"
basc.merged <- merge(bascSimple, y = BDL1, add.cell.ids = c("BSL1", "BDL1"), project = "BASC_LUNG")

basc.merged
###objects appear to have merged successfully
  
head(colnames(basc.merged))
table(basc.merged$orig.ident)

basc.merged <- NormalizeData(basc.merged, verbose = FALSE)
basc.merged <- FindVariableFeatures(basc.merged, verbose = FALSE, nfeatures = 2000)
basc.merged <- ScaleData(basc.merged, features = VariableFeatures(basc.merged))

basc.merged <- RunPCA(basc.merged)
DimHeatmap(basc.merged, dims = 1:9)
ElbowPlot(basc.merged, ndims = 50)
basc.merged <- RunUMAP(basc.merged, dims = 1:50)
basc.merged <- FindNeighbors(basc.merged, dims = 1:50)
DimPlot(basc.merged, label = T, group.by = "orig.ident", repel = T)
basc.merged <- FindClusters(basc.merged, resolution = .5)

DimPlot(basc.merged, label = T, split.by = "orig.ident")

setwd("/home/hk738/Satoshi_Data/BASC_Integration/BASC_Merged/")
png("BASC_merged_sbs.2024.2.26.png", res=300, unit="in", height=8, width=11)
DimPlot(basc.merged, label = T, split.by = "orig.ident")
dev.off()

png("BASC_merged.2024.2.26.png", res=300, unit="in", height=8, width=11)
DimPlot(basc.merged, group.by = "orig.ident", label = T, repel = T)
dev.off()