setwd("/home/hk738/Satoshi_Data//EFL_Filtered/EFL_2023_10_30/EFL_GRAPHS/")



#### CONTEXT: efl is a dataset derived from an experiment where a rat lung was recellularized with 
#### rat lung microvascular endothelial cells, and cultured in Endothelial Cell optimized medium

library(dplyr)
library(Seurat)
library(patchwork)

### Creating the actual Seurat object (this is using the efl filtered data)
efl.data <- Read10X(data.dir = "/home/hk738/Satoshi_Data/EFL_Filtered/Raw_Data")

efl <- CreateSeuratObject(counts = efl.data)

##just to double-check what we're looking at 

efl[["percent.mt"]] <- PercentageFeatureSet(efl, pattern = "^Mt")

png("efl_VlnPlot.png", res=200, unit="in", height=8, width=11)
VlnPlot(efl, features = c("nCount_RNA", "nFeature_RNA"), log = TRUE)
VlnPlot(efl, features = c("nCount_RNA", "nFeature_RNA"))
dev.off()
## Quickly looking at what the object is made of. 
plot1 <- FeatureScatter(efl, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(efl, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2
efl <-subset(efl, subset = nCount_RNA > 800)


efl <- NormalizeData(efl, verbose=FALSE)
# Find variable genes across cells
efl <- FindVariableFeatures(efl, verbose=FALSE, nfeatures=2000)

# Scale the data
all.genes <- rownames(efl)
efl <- ScaleData(efl, features = VariableFeatures(efl))

# Run PCA
efl <- RunPCA(efl, features = VariableFeatures(efl))

png("efl_PCA1.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("efl_PCA2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA3.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA4.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA5.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()


dims.use <- c(1:4, 7:9, 11, 13:15, 21:24)
#c(1:20, 22:27, 28:30, 34, 37, 44)
efl <- RunUMAP(efl, 
               dims=dims.use,
               min.dist = .2
)

DimPlot(efl, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)

efl  <- FindNeighbors(efl,
                      reduction="pca",
                      k.param = 20,
                      dims=dims.use
                      
)

efl  <- FindClusters(efl,
                     resolution= .6
                     
)

png("efl_UMAP_presubset.png", res=200, unit="in", height=8, width=11)
DimPlot(efl, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE) + NoLegend()
dev.off()

png("efl_cluster_VlnPlot.png", res=200, unit="in", height=8, width=11)
vplot1 <- VlnPlot(efl, features = "nCount_RNA", split.by = "seurat_clusters")
vplot2  <- VlnPlot(efl, features = "nFeature_RNA", split.by = "seurat_clusters")
cowplot::plot_grid(vplot1, vplot2, nrow = 2)
dev.off()

png("efl_presubset_featureplot.png", res = 200, unit = "in", height=8, width=11)
FeaturePlot(efl, features = c("nCount_RNA", "nFeature_RNA"), label = TRUE)
dev.off()

###based on the above image, clusters 0 and 5 need to go. the others will tentatively be kept

efl <- subset(efl, idents = c("0", "5"), invert = T)

efl <- NormalizeData(efl, verbose=FALSE)
# Find variable genes across cells
efl <- FindVariableFeatures(efl, verbose=FALSE, nfeatures=2000)

# Scale the data
all.genes <- rownames(efl)
efl <- ScaleData(efl, features = VariableFeatures(efl))

# Run PCA
efl <- RunPCA(efl, features = VariableFeatures(efl))

setwd("/home/hk738/Satoshi_Data//EFL_Filtered/EFL_2023_10_30/EFL_PCA/EFL_SUBSET1/")

png("efl_PCA1_subset.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("efl_PCA2_subset.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA3_subset.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA4_subset.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA5_subset.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

dims.use <- c(1:4, 6:9, 11:14, 16, 18, 19, 21, 23:25, 29:32)
#c(1:20, 22:27, 28:30, 34, 37, 44)
efl <- RunUMAP(efl, 
               dims=dims.use,
               min.dist = .2
)

DimPlot(efl, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)

efl  <- FindNeighbors(efl,
                      reduction="pca",
                      k.param = 20,
                      dims=dims.use
                      
)

efl  <- FindClusters(efl,
                     resolution= .6
                     
)
setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_UMAP/")

png("efl_UMAP_SUBSET1.png", res=200, unit="in", height=8, width=11)
DimPlot(efl, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE) + NoLegend()
dev.off()

setwd("/home/hk738/Satoshi_Data//EFL_Filtered/EFL_2023_10_30/EFL_GRAPHS/")

png("efl_cluster_SUBSET1_VlnPlot.png", res=200, unit="in", height=8, width=11)
vplot1 <- VlnPlot(efl, features = "nCount_RNA", split.by = "seurat_clusters")
vplot2  <- VlnPlot(efl, features = "nFeature_RNA", split.by = "seurat_clusters")
cowplot::plot_grid(vplot1, vplot2, nrow = 2)
dev.off()

png("efl_subset1_featureplot.png", res = 200, unit = "in", height=8, width=11)
FeaturePlot(efl, features = c("nCount_RNA", "nFeature_RNA"), label = TRUE, min.cutoff = )
FeaturePlot(efl, features = "nCount_RNA", label = TRUE, max.cutoff = 100000)
FeaturePlot(efl, features =  "nFeature_RNA", label = TRUE, max.cutoff = 7000)


dev.off()

## Clusters 1, 5, 10 must be taken out. The rest appear to be adequate

efl <- subset(efl, idents = c("1", "5", "10"), invert = T)

efl <- NormalizeData(efl, verbose=FALSE)
# Find variable genes across cells
efl <- FindVariableFeatures(efl, verbose=FALSE, nfeatures=2000)

# Scale the data
all.genes <- rownames(efl)
efl <- ScaleData(efl, features = VariableFeatures(efl))

# Run PCA
efl <- RunPCA(efl, features = VariableFeatures(efl))

setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_PCA/EFL_SUBSET2/")

png("efl_PCA1_subset2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("efl_PCA2_subset2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA3_subset2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA4_subset2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("efl_PCA5_subset2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(efl, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

dims.use <- c(1:4, 6:15, 17, 20:22, 24, 25, 29:31)
#c(1:20, 22:27, 28:30, 34, 37, 44)
efl <- RunUMAP(efl, 
               dims=dims.use,
               min.dist = .2
)

DimPlot(efl, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)

efl  <- FindNeighbors(efl,
                      reduction="pca",
                      k.param = 20,
                      dims=dims.use
                      
)

efl  <- FindClusters(efl,
                     resolution= .6
                     
)

setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_UMAP/")

png("efl_UMAP_SUBSET2.png", res=200, unit="in", height=8, width=11)
DimPlot(efl, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE) + NoLegend()
dev.off()

setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_GRAPHS/")

png("efl_cluster_SUBSET2_VlnPlot.png", res=200, unit="in", height=8, width=11)
vplot1 <- VlnPlot(efl, features = "nCount_RNA", split.by = "seurat_clusters")
vplot2  <- VlnPlot(efl, features = "nFeature_RNA", split.by = "seurat_clusters")
cowplot::plot_grid(vplot1, vplot2, nrow = 2)
dev.off()

png("efl_subset2_featureplot.png", res = 200, unit = "in", height=8, width=11)
FeaturePlot(efl, features = c("nCount_RNA", "nFeature_RNA"), label = TRUE)
#FeaturePlot(efl, features = "nCount_RNA", label = TRUE, max.cutoff = 100000)
#FeaturePlot(efl, features =  "nFeature_RNA", label = TRUE, max.cutoff = 7000)

dev.off()

setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_MARKERS/")

efl.markers <- FindAllMarkers(efl, only.pos=TRUE, logfc.threshold=0.5)
efl.markers$ratio <-efl.markers$pct.1/efl.markers$pct.2
efl.markers$power <- efl.markers$avg_log2FC*efl.markers$ratio
write.table(efl.markers, file="efl.markers", sep="\t", row.names=FALSE)

setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/")

save(efl, file = "efl_clustering_2023_10_31.Robj")

FeaturePlot(efl, features = "Tspan18")
