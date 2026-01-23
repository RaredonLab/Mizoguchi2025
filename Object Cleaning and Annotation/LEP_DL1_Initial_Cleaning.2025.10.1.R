
#####Satoshi's New Sample

library(dplyr)
library(Seurat)
library(patchwork)

# Load the PBMC dataset
LEP_DL1.data <- Read10X(data.dir = "/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Raw_Data")
# Initialize the Seurat object with the raw (non-normalized data).
LEP_DL1 <- CreateSeuratObject(counts = LEP_DL1.data)
LEP_DL1
# An object of class Seurat 
# 32883 features across 2194757 samples within 1 assay 
# Active assay: RNA (32883 features, 0 variable features)
# 1 layer present: counts
LEP_DL1[["percent.mt"]] <- PercentageFeatureSet(LEP_DL1, pattern = "^Mt-")
VlnPlot(LEP_DL1, features = "Mt-nd1")


###Something is funky with our work

# ##Credit to Nuoya for her help with this
# LEP_Counts <- as.numeric(LEP_DL1@meta.data[["nCount_RNA"]])
# hist(LEP_Counts, plot = TRUE)
# LEP_Counts[LEP_Counts > 20000] <- 20000 
# hist(LEP_Counts, plot = TRUE)
# LEP_Counts[LEP_Counts > 2000] <- 2000 
# hist(LEP_Counts, plot = TRUE)
# LEP_Counts[LEP_Counts > 1000] <- 1000 
# hist(LEP_Counts, plot = TRUE)
# 
# pbmc_Counts <- as.numeric(pbmc@meta.data[["nCount_RNA"]])
# hist(pbmc_Counts, plot = TRUE)
# 
# LEP_Feat <- as.numeric(LEP_DL1@meta.data[["nFeature_RNA"]])
# hist(LEP_Feat, plot = TRUE)
# 
# pbmc_Feat <- as.numeric(pbmc@meta.data[["nFeature_RNA"]])
# hist(pbmc_Feat, plot = TRUE)
# 
# 
# Merged_Feat <- as.numeric(Satoshi.Rachel.Embryo.Start.P0.P3@meta.data[["nFeature_RNA"]])
# hist(Merged_Feat, plot = TRUE)
# 
# LEP_Counts <- as.numeric(LEP_DL1@meta.data[["nCount_RNA"]])
# hist(LEP_Counts, plot = TRUE)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots")
png(filename = 'Satoshi.VLN.QC.PreThreshold.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = c("nCount_RNA", "nFeature_RNA"), ncol = 2, raster = FALSE)
dev.off()

png(filename = 'Satoshi.VLN.QC.PreThreshold.LogTrue.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = c("nCount_RNA", "nFeature_RNA"), log = TRUE, raster = FALSE)
dev.off()

LEP_DL1 <- subset(LEP_DL1, subset = nCount_RNA > 500 & percent.mt < 25)

# An object of class Seurat 
# 32883 features across 89711 samples within 1 assay 
# Active assay: RNA (32883 features, 0 variable features)
# 1 layer present: counts

png(filename = 'Satoshi.VLN.QC.PostThreshold.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = c("nCount_RNA", "nFeature_RNA"), ncol = 2, raster = FALSE)
dev.off()

png(filename = 'Satoshi.VLN.QC.PostThreshold.LogTrue.2025.1.10.png',width = 20,height = 20,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = c("nCount_RNA", "nFeature_RNA"), log = TRUE, raster = FALSE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/PCA/Iteration_1")
LEP_DL1<- NormalizeData(LEP_DL1, verbose=FALSE)
LEP_DL1<- FindVariableFeatures(LEP_DL1, verbose=FALSE, nfeatures=2000)
LEP_DL1<- ScaleData(LEP_DL1, features = VariableFeatures(LEP_DL1))
LEP_DL1<- RunPCA(LEP_DL1, features = VariableFeatures(LEP_DL1), npcs = 100)

png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL1, ndims = 100)
dev.off()

dims.use <- c(1:30)

LEP_DL1 <- FindNeighbors(LEP_DL1,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL1 <- FindClusters(LEP_DL1,
                        resolution= 2
                        
)

LEP_DL1<- RunUMAP(LEP_DL1, 
               dims=dims.use,
               min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/UMAP/Iteration_1")
png(filename = 'LEP_DL1.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL1, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/VlnPlot/Iteration_1")

png("LEP_DL1.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nFeature_RNA")
dev.off()

png("LEP_DL1.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nCount_RNA")
dev.off()
FeaturePlot(LEP_DL1,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE, max.cutoff = 6000)

####SECOND ITERATION
LEP_DL1<- subset(LEP_DL1, idents = c(0:6, 8, 12, 14, 16, 22:44), invert = T)
# An object of class Seurat 
# 32883 features across 9343 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/PCA/Iteration_2")
LEP_DL1<- FindVariableFeatures(LEP_DL1, verbose=FALSE, nfeatures=2000)
LEP_DL1<- ScaleData(LEP_DL1, features = VariableFeatures(LEP_DL1))
LEP_DL1<- RunPCA(LEP_DL1, features = VariableFeatures(LEP_DL1), npcs = 100)


png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL1, ndims = 100)
dev.off()


dims.use <- c(1:38)


LEP_DL1 <- FindNeighbors(LEP_DL1,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL1 <- FindClusters(LEP_DL1,
                        resolution= 2
                        
)

LEP_DL1<- RunUMAP(LEP_DL1, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/UMAP/Iteration_2")
png(filename = 'LEP_DL1.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL1, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/VlnPlot/Iteration_2")

png("LEP_DL1.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nFeature_RNA")
dev.off()

png("LEP_DL1.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nCount_RNA")
dev.off()

LEP_DL1.Markers <- FindAllMarkers(LEP_DL1, logfc.threshold = 0.25, only.pos = T)
LEP_DL1.Markers$ratio <- LEP_DL1.Markers$pct.1/LEP_DL1.Markers$pct.2
LEP_DL1.Markers$power <- LEP_DL1.Markers$ratio*LEP_DL1.Markers$avg_log2FC

#ITERATION 3
LEP_DL1<- subset(LEP_DL1, idents = c(0, 1, 2, 15), invert = T)
# An object of class Seurat 
# 32883 features across 5602 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/PCA/Iteration_3")

LEP_DL1<- FindVariableFeatures(LEP_DL1, verbose=FALSE, nfeatures=2000)
LEP_DL1<- ScaleData(LEP_DL1, features = VariableFeatures(LEP_DL1))
LEP_DL1<- RunPCA(LEP_DL1, features = VariableFeatures(LEP_DL1), npcs = 100)


png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL1, ndims = 100)
dev.off()

dims.use <- c(1:34, 36:38)


LEP_DL1 <- FindNeighbors(LEP_DL1,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL1 <- FindClusters(LEP_DL1,
                        resolution= 3
                        
)

LEP_DL1<- RunUMAP(LEP_DL1, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/UMAP/Iteration_3")
png(filename = 'LEP_DL1.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL1, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/VlnPlot/Iteration_3")

png("LEP_DL1.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nFeature_RNA")
dev.off()

png("LEP_DL1.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nCount_RNA")
dev.off()

LEP_DL1.Markers <- FindAllMarkers(LEP_DL1, logfc.threshold = 0.25, only.pos = T)
LEP_DL1.Markers$ratio <- LEP_DL1.Markers$pct.1/LEP_DL1.Markers$pct.2
LEP_DL1.Markers$power <- LEP_DL1.Markers$ratio*LEP_DL1.Markers$avg_log2FC
FeaturePlot(LEP_DL1, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE, max.cutoff = 6000)

#ITERATION 4
LEP_DL1<- subset(LEP_DL1, idents = c(0, 11, 13, 23, 17), invert = T)
# An object of class Seurat 
# 32883 features across 4476 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap
save(LEP_DL1, file = "LEP_DL1.WIP.2025.1.13.Robj")

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/PCA/Iteration_4")

LEP_DL1<- FindVariableFeatures(LEP_DL1, verbose=FALSE, nfeatures=2000)
LEP_DL1<- ScaleData(LEP_DL1, features = VariableFeatures(LEP_DL1))
LEP_DL1<- RunPCA(LEP_DL1, features = VariableFeatures(LEP_DL1), npcs = 100)


png(filename = 'Satoshi.PCA_1.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_2.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_3.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_4.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_5.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.PCA_6.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
DimHeatmap(LEP_DL1, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'Satoshi.ElbowPlot.2025.1.10.png',width = 15,height = 15,units = 'in',res=300, type = 'cairo')
ElbowPlot(LEP_DL1, ndims = 100)
dev.off()


dims.use <- c(1:30, 32, 36, 37)


LEP_DL1 <- FindNeighbors(LEP_DL1,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL1 <- FindClusters(LEP_DL1,
                        resolution= 4
                        
)

LEP_DL1<- RunUMAP(LEP_DL1, 
                  dims=dims.use,
                  min.dist = .2
)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/UMAP/Iteration_4")
png(filename = 'LEP_DL1.UMAP.Clusters.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
DimPlot(LEP_DL1, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nFeature_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1, features = "nFeature_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()
png(filename = 'LEP_DL1.UMAP.nCount_RNA.2025.1.10.png',width = 20,height = 15,units = 'in',res=300, type = 'cairo')
FeaturePlot(LEP_DL1,  features = "nCount_RNA", raster=FALSE, pt.size=1, label=TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/LEP_DL1/Plots/VlnPlot/Iteration_4")

png("LEP_DL1.VlnPlot.nFeature_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nFeature_RNA")
dev.off()

png("LEP_DL1.VlnPlot.nCount_RNA.2025.1.10.png", width = 15,height = 15,units = 'in',res=300, type = 'cairo')
VlnPlot(LEP_DL1, features = "nCount_RNA")
dev.off()

LEP_DL1.Markers <- FindAllMarkers(LEP_DL1, logfc.threshold = 0.25, only.pos = T)
LEP_DL1.Markers$ratio <- LEP_DL1.Markers$pct.1/LEP_DL1.Markers$pct.2
LEP_DL1.Markers$power <- LEP_DL1.Markers$ratio*LEP_DL1.Markers$avg_log2FC

save(LEP_DL1, file = "LEP_DL1.cleaned.2025.1.13.Robj")


LEP_DL1 <- FindNeighbors(LEP_DL1,
                         reduction="pca",
                         k.param = 20,
                         dims=dims.use
                         
)

LEP_DL1 <- FindClusters(LEP_DL1,
                        resolution= .25
                        
)

LEP_DL1<- RunUMAP(LEP_DL1, 
                  dims=dims.use,
                  min.dist = .2
)

DimPlot(LEP_DL1)


LEP_DL1.Markers <- FindAllMarkers(LEP_DL1, logfc.threshold = 0.25, only.pos = T)
LEP_DL1.Markers$ratio <- LEP_DL1.Markers$pct.1/LEP_DL1.Markers$pct.2
LEP_DL1.Markers$power <- LEP_DL1.Markers$ratio*LEP_DL1.Markers$avg_log2FC

LEP_DL1$Sample <- "LEP_DL1"
LEP_DL1$CellClass <- "Epithelial"
LEP_DL1$ClusterNumbers <- LEP_DL1$cluster.numbers



##Cluster 3 is definitely our cell cycle genes, lol
FeaturePlot(LEP_DL1, features = "Dclk1")
FeaturePlot(LEP_DL1, features = "Sema3a")
FeaturePlot(LEP_DL1, features = "Sox6")
FeaturePlot(LEP_DL1, features = "Mx2")
FeaturePlot(LEP_DL1, features = "Mctp1")
FeaturePlot(LEP_DL1, features = "")
FeaturePlot(LEP_DL1, features = "")
FeaturePlot(LEP_DL1, features = "")

