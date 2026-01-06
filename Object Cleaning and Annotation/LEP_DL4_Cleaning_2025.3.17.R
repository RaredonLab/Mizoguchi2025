
#####LEP_DL4


library(dplyr)
library(Seurat)
library(patchwork)

LEP_DL4.data <- Read10X(data.dir = "/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Raw_Data")
# Initialize the Seurat object with the raw (non-normalized data).
LEP_DL4 <- CreateSeuratObject(counts = LEP_DL4.data)
LEP_DL4
# An object of class Seurat 
# 32883 features across 1882348 samples within 1 assay 
# Active assay: RNA (32883 features, 0 variable features)
# 1 layer present: counts
LEP_DL4[["percent.mt"]] <- PercentageFeatureSet(LEP_DL4, pattern = "^Mt-")
VlnPlot(LEP_DL4, features = "Mt-nd1")

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots")
png(filename = 'Satoshi.VLN.QC.PreThreshold.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), raster = FALSE)
dev.off()

png(filename = 'Satoshi.VLN.QC.PreThreshold.LogTrue.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), log = TRUE, raster = FALSE)
dev.off()

LEP_DL4 <- subset(LEP_DL4, subset = nCount_RNA > 500 & percent.mt < 25)

# An object of class Seurat 
# 32883 features across 82566 samples within 1 assay 
# Active assay: RNA (32883 features, 0 variable features)
# 1 layer present: counts

png(filename = 'Satoshi.VLN.QC.PostThreshold.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), raster = FALSE)
dev.off()

png(filename = 'Satoshi.VLN.QC.PostThreshold.LogTrue.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), log = TRUE, raster = FALSE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/PCA/Iteration_1")
LEP_DL4<- NormalizeData(LEP_DL4, verbose=FALSE)
LEP_DL4<- FindVariableFeatures(LEP_DL4, verbose=FALSE, nfeatures=2000)
LEP_DL4<- ScaleData(LEP_DL4, features = VariableFeatures(LEP_DL4))
LEP_DL4<- RunPCA(LEP_DL4, features = VariableFeatures(LEP_DL4), npcs = 100)

png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL4, ndims = 100)
dev.off()

dims.use <- c(1:45)

LEP_DL4 <- FindNeighbors(LEP_DL4,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL4 <- FindClusters(LEP_DL4,
                        resolution= .1
                        
)

LEP_DL4<- RunUMAP(LEP_DL4, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/UMAP/Iteration_1")
png(filename = 'LEP_DL4.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL4, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/VlnPlot/Iteration_1")

png("LEP_DL4.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nFeature_RNA")
dev.off()

png("LEP_DL4.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nCount_RNA")
dev.off()
FeaturePlot(LEP_DL4,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE, max.cutoff = 6000)

####SECOND ITERATION
LEP_DL4<- subset(LEP_DL4, idents = c(0:6, 8, 12, 14, 16, 22:44), invert = T)
# An object of class Seurat 
# 32883 features across 9343 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/PCA/Iteration_2")
LEP_DL4<- FindVariableFeatures(LEP_DL4, verbose=FALSE, nfeatures=2000)
LEP_DL4<- ScaleData(LEP_DL4, features = VariableFeatures(LEP_DL4))
LEP_DL4<- RunPCA(LEP_DL4, features = VariableFeatures(LEP_DL4), npcs = 100)


png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL4, ndims = 100)
dev.off()


dims.use <- c(1:38)


LEP_DL4 <- FindNeighbors(LEP_DL4,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL4 <- FindClusters(LEP_DL4,
                        resolution= 1.5
                        
)

LEP_DL4<- RunUMAP(LEP_DL4, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/UMAP/Iteration_2")
png(filename = 'LEP_DL4.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL4, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/VlnPlot/Iteration_2")

png("LEP_DL4.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nFeature_RNA")
dev.off()

png("LEP_DL4.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nCount_RNA")
dev.off()

LEP_DL4.Markers <- FindAllMarkers(LEP_DL4, logfc.threshold = 0.25, only.pos = T)
LEP_DL4.Markers$ratio <- LEP_DL4.Markers$pct.1/LEP_DL4.Markers$pct.2
LEP_DL4.Markers$power <- LEP_DL4.Markers$ratio*LEP_DL4.Markers$avg_log2FC

#ITERATION 3
LEP_DL4<- subset(LEP_DL4, idents = c(0, 1, 2, 15), invert = T)
# An object of class Seurat 
# 32883 features across 5602 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/PCA/Iteration_3")

LEP_DL4<- FindVariableFeatures(LEP_DL4, verbose=FALSE, nfeatures=2000)
LEP_DL4<- ScaleData(LEP_DL4, features = VariableFeatures(LEP_DL4))
LEP_DL4<- RunPCA(LEP_DL4, features = VariableFeatures(LEP_DL4), npcs = 100)


png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL4, ndims = 100)
dev.off()

dims.use <- c(1:34, 36:38)


LEP_DL4 <- FindNeighbors(LEP_DL4,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL4 <- FindClusters(LEP_DL4,
                        resolution= 3
                        
)

LEP_DL4<- RunUMAP(LEP_DL4, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/UMAP/Iteration_3")
png(filename = 'LEP_DL4.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL4, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/VlnPlot/Iteration_3")

png("LEP_DL4.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nFeature_RNA")
dev.off()

png("LEP_DL4.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nCount_RNA")
dev.off()

LEP_DL4.Markers <- FindAllMarkers(LEP_DL4, logfc.threshold = 0.25, only.pos = T)
LEP_DL4.Markers$ratio <- LEP_DL4.Markers$pct.1/LEP_DL4.Markers$pct.2
LEP_DL4.Markers$power <- LEP_DL4.Markers$ratio*LEP_DL4.Markers$avg_log2FC
FeaturePlot(LEP_DL4, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE, max.cutoff = 6000)

#ITERATION 4
LEP_DL4<- subset(LEP_DL4, idents = c(0, 11, 13, 23, 17), invert = T)
# An object of class Seurat 
# 32883 features across 4476 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap
save(LEP_DL4, file = "LEP_DL4.WIP.2025.1.13.Robj")

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/PCA/Iteration_4")

LEP_DL4<- FindVariableFeatures(LEP_DL4, verbose=FALSE, nfeatures=2000)
LEP_DL4<- ScaleData(LEP_DL4, features = VariableFeatures(LEP_DL4))
LEP_DL4<- RunPCA(LEP_DL4, features = VariableFeatures(LEP_DL4), npcs = 100)


png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL4, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL4, ndims = 100)
dev.off()


dims.use <- c(1:30, 32, 36, 37)


LEP_DL4 <- FindNeighbors(LEP_DL4,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL4 <- FindClusters(LEP_DL4,
                        resolution= 4
                        
)

LEP_DL4<- RunUMAP(LEP_DL4, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/UMAP/Iteration_4")
png(filename = 'LEP_DL4.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL4, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL4.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL4,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL4/Plots/VlnPlot/Iteration_4")

png("LEP_DL4.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nFeature_RNA")
dev.off()

png("LEP_DL4.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL4, features = "nCount_RNA")
dev.off()

LEP_DL4.Markers <- FindAllMarkers(LEP_DL4, logfc.threshold = 0.25, only.pos = T)
LEP_DL4.Markers$ratio <- LEP_DL4.Markers$pct.1/LEP_DL4.Markers$pct.2
LEP_DL4.Markers$power <- LEP_DL4.Markers$ratio*LEP_DL4.Markers$avg_log2FC

save(LEP_DL4, file = "LEP_DL4.cleaned.2025.1.13.Robj")


LEP_DL4 <- FindNeighbors(LEP_DL4,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL4 <- FindClusters(LEP_DL4,
                        resolution= .25
                        
)

LEP_DL4<- RunUMAP(LEP_DL4, 
                  dims=dims.use,
                  min.dist = .2
)

DimPlot(LEP_DL4)


LEP_DL4.Markers <- FindAllMarkers(LEP_DL4, logfc.threshold = 0.25, only.pos = T)
LEP_DL4.Markers$ratio <- LEP_DL4.Markers$pct.1/LEP_DL4.Markers$pct.2
LEP_DL4.Markers$power <- LEP_DL4.Markers$ratio*LEP_DL4.Markers$avg_log2FC

LEP_DL4$Sample <- "LEP_DL4"
LEP_DL4$CellClass <- "Epithelial"
LEP_DL4$ClusterNumbers <- LEP_DL4$cluster.numbers



##Cluster 3 is definitely our cell cycle genes, lol
FeaturePlot(LEP_DL4, features = "Dclk1")
FeaturePlot(LEP_DL4, features = "Sema3a")
FeaturePlot(LEP_DL4, features = "Sox6")
FeaturePlot(LEP_DL4, features = "Mx2")
FeaturePlot(LEP_DL4, features = "Mctp1")
FeaturePlot(LEP_DL4, features = "")
FeaturePlot(LEP_DL4, features = "")
FeaturePlot(LEP_DL4, features = "")
