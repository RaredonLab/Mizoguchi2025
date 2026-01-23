##Our approach to cleaning objects consists of several "cycles" of
##repetitive principal component generation and selection, overclustering in embedding, and 
##selective subsetting of said clusters. We also take note of the features and samples of
##each iteration, to keep track of how many cells we are removing per cycle.

##Our approach is based off of the Seurat data cleaning vignette with some modifications.
##Refer to said vignette here: https://satijalab.org/seurat/articles/pbmc3k_tutorial

# Generation of the Seurat Object.

# Set our working directory for saving objects, and load our required R packages
setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27")

library(dplyr)
library(Seurat)
library(patchwork)

# Create a starting Seurat object, loading and using the provided raw data.  
BDL3.2025.1.27.data <- Read10X(data.dir = "/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Raw_Data/")
BDL3.2025.1.27 <- CreateSeuratObject(counts = BDL3.2025.1.27.data)

# STATS FOR OUR FIRST ITERATION
# An object of class Seurat 
# 32883 features across 2440680 samples within 1 assay 
# Active assay: RNA (32883 features, 0 variable features)
# 1 layer present: counts

# Create a slot in the object's metadata called "percent.mt". This gives us a number 
# detailing what percent of a cell's features are mitochondrial data. As a high concentration
# of mitochondrial genes indicates dying or low quality cells, we would like to take note of 
# any cells with a high percent.mt for possible removal.

BDL3.2025.1.27[["percent.mt"]] <- PercentageFeatureSet(BDL3.2025.1.27, pattern = "^Mt-")

# Create violin plots that show nCount_RNA (the total number of molecules in a cell),
# nFeature_RNA (the total number of genes expressed in a cell), and percent.mt. 
# For ease of visualization, I create a log scaled variant of the plot.

# We will use this to determine where to set our thresholds for nCount_RNA and percent.mt
setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/")
png("BDL3.2025.1.27_Pre_Thresholding.VlnPlot.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), raster = FALSE)
dev.off()

png("BDL3.2025.1.27_Pre_Thresholding.VlnPlot_Log.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), log = TRUE, raster = FALSE)
dev.off()

# In thresholding, we aim to ease the cleaning process by removing
# easily subsettable low-information cells. In the case of our objects,
# we are looking out for cells that have too low an nCount_RNA value
# and a very high percent.mt (indicating a damaged, dying, or otherwise low-information cell)
# We will eliminate any nCount below 500. We will also get rid of any mt percent above 25.
# Ultimately however, this is left to personal preference and may differ depending on the sample
# you work with.
BDL3.2025.1.27<-subset(BDL3.2025.1.27, subset = nCount_RNA > 500 & percent.mt < 25)

# Again, check the features and samples of your thresholded object by entering the object name
# into the console

# STATS FOR OUR FIRST ITERATION AFTER THRESHOLDING
# An object of class Seurat 
# 32883 features across 13406 samples within 1 assay 
# Active assay: RNA (32883 features, 0 variable features)
# 1 layer present: counts

# Again, create a separate set of Vln Plot images for our newly thresholded object
png("BDL3.2025.1.27_VlnPlotPostSubset.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"))
dev.off()

png("BDL3.2025.1.27_VlnPlot_LogPostSubset.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), log = TRUE)
dev.off()

## Now proceed to the rest of the cleaning--normalize, scale, and run PCA. Normalization will 
# help reduce any technical variation caused by the single cell RNA sequencing process. This process only has
# to be done once. By default, the normalization method used is LogNormalize.

# Finding variable features and scaling data however must be done after any subsetting step.
# We, by default, aim to find the top 2000 most variable features 
# (features highly expreessed in one group of cells while low in another group)
# We scale data in order to ensure that highly expressed features (that may otherwise not be expressed in many cells) 
# within the normalized dataset do not shift the variance. Mean expression is now 0, and variance across cells becomes 1.

BDL3.2025.1.27<- NormalizeData(BDL3.2025.1.27, verbose=FALSE)

BDL3.2025.1.27<- FindVariableFeatures(BDL3.2025.1.27, verbose=FALSE, nfeatures=2000)
BDL3.2025.1.27<- ScaleData(BDL3.2025.1.27, features = VariableFeatures(BDL3.2025.1.27))
BDL3.2025.1.27<- RunPCA(BDL3.2025.1.27, features = VariableFeatures(BDL3.2025.1.27), npcs =100)


# We generate 54 DimHeatmaps total showing features ranked by their PCA score. Each PC has 500 cells 
# with the greatest variability for fifteen features.
# Additionally, we create an ElbowPlot with an ndims set to 100, which gives us a quick means of estimating
# where the majority of variance in the PCs is located based on when the "elbow" (bend) touches the "ground". 

#Using both of these methods, we can pick our desired number of features for later embedding.
==
setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/PCA/Iteration_1")

png("BDL3.2025.1.27_PCA1.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("BDL3.2025.1.27_PCA2.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA3.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA4.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA5.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA6.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'BDL3.2025.1.27.ElbowPlot.png', res=300, unit="in", height=8, width=11)
ElbowPlot(BDL3.2025.1.27, ndims = 100)
dev.off()

## We will use PCs 1 through 36 for our first embedding.

dims.use <- c(1:36)


# We generate the embeddings used to create our UMAPs. The key variable here is resolution
# in findclusters. Increasing this value will increase the number of clusters
# (although it does not change the overall shape of the data). When starting out, we tend to set this to
# a value between 2 and 3, to ensure that we have more clusters than what will realistically be needed


BDL3.2025.1.27 <- FindNeighbors(BDL3.2025.1.27,
                                reduction="pca",
                                k.param = 20,
                                dims=dims.use
                                
)

BDL3.2025.1.27 <- FindClusters(BDL3.2025.1.27,
                               resolution= 2.5
                               
)

BDL3.2025.1.27<- RunUMAP(BDL3.2025.1.27, 
                         dims=dims.use,
                         min.dist = .2
)
# We create a DimPlot to show our resulting UMAP.
DimPlot(BDL3.2025.1.27, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE)


# Next, create a series of feature plots and violin plots 
# to visualize the distribution of nCount_RNA, nFeature_RNA, and percent.mt across our clusters.
# Identify which clusters are low in nFeature_RNA, and note them down for possible removal.
# Two other characteristics to note are clusters that have high percent.mt, or high nCount_RNA,
# but low nFeature_RNA. These clusters are likely low-information.

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/UMAP/Iteration_1/")

png("BDL3.2025.1.27_UMAP_1.png", res=300, unit="in", height=8, width=11)
DimPlot(BDL3.2025.1.27, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE) + NoLegend()
dev.off()

png("BDL3.2025.1.27_nCount_RNA.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27, features = "nCount_RNA", label = TRUE, repel = TRUE)
dev.off()

png("BDL3.2025.1.27_nFeature_RNA.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27, features = "nFeature_RNA", label = TRUE, repel = TRUE)
dev.off()

png("BDL3.2025.1.27_percent.mt.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27, features = "percent.mt", label = TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/Iteration_1/")

png("BDL3.2025.1.27_cluster_VlnPlot.nCount_RNA.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = "nCount_RNA", split.by = "seurat_clusters")
dev.off()

png("BDL3.2025.1.27_cluster_VlnPlot.nFeature_RNA.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = "nFeature_RNA", split.by = "seurat_clusters")
dev.off()

png("BDL3.2025.1.27_cluster_VlnPlot.percent.mt.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27, features = "percent.mt", split.by = "seurat_clusters")
dev.off()

# To be very specific in our subsetting, we create a MarkerList that show the features found in each cluster, 
# We are looking to remove clusters that contain most, if not all, features that show a low avg_log2FC 
# (low overall expression in a cluster, less than 1.0), or a pct.1 that is lower than 0.1 with a high pct.2 in comparison
# (the feature is expressed in very few cells in the cluster)

BDL3.2025.1.27.Markers <- FindAllMarkers(BDL3.2025.1.27, logfc.threshold = 0.25, only.pos = T)
BDL3.2025.1.27.Markers$ratio <- BDL3.2025.1.27.Markers$pct.1/BDL3.2025.1.27.Markers$pct.2
BDL3.2025.1.27.Markers$power <- BDL3.2025.1.27.Markers$ratio*BDL3.2025.1.27.Markers$avg_log2FC


# Now that we have determined whichever clusters we want to eliminate, we remove them from our overall dataset via subsetting.
# Note: To remove undesired clusters FROM our object, set invert = T, otherwise we are instead replacing everything in our 
# object with the unwanted clusters!

# We have decided to remove 0, 2, 11, 19, and 27. In case we need to go back, we create a new object to put our new subset 
# into so it does not overwrite our old dataset. 

#From here, we will repeat finding variable features, scaling, finding and selecting principal components, 
#embedding, and cluster selection
#As many times as we feel is necessary in order to obtain the cleanest, high-information dataset possible.

BDL3.2025.1.27.IT2<- subset(BDL3.2025.1.27, idents = c(0, 2, 11, 19, 27), invert = T)

# Remember to check the new sample count after subsetting by entering the object name into the console!

# An object of class Seurat 
# 32883 features across 10687 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

# Rinse and repeat: run FindVariableFeatures, ScaleData, and RunPCA once again.
BDL3.2025.1.27.IT2<- FindVariableFeatures(BDL3.2025.1.27.IT2, verbose=FALSE, nfeatures=2000)
BDL3.2025.1.27.IT2<- ScaleData(BDL3.2025.1.27.IT2, features = VariableFeatures(BDL3.2025.1.27.IT2))
BDL3.2025.1.27.IT2<- RunPCA(BDL3.2025.1.27.IT2, features = VariableFeatures(BDL3.2025.1.27.IT2), npcs = 100)

# Create a second set of PCA heatmaps in a separate folder to prevent overlap. Use the new heatmaps and elbowplot  to 
# select your new list of PC dimensions to use in embedding.

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/PCA/Iteration_2")

png("BDL3.2025.1.27_PCA1.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT2, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("BDL3.2025.1.27_PCA2.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT2, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA3.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT2, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA4.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT2, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA5.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT2, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA6.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT2, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'BDL3.2025.1.27.ElbowPlot.png', res=300, unit="in", height=8, width=11)
ElbowPlot(BDL3.2025.1.27.IT2, ndims = 100)
dev.off()

## We will use dimensions 1:36
dims.use <- c(1:36)

# Again, manipulate the resolution value as needed. Don't hesitate to overcluster

BDL3.2025.1.27.IT2 <- FindNeighbors(BDL3.2025.1.27.IT2,
                                    reduction="pca",
                                    k.param = 20,
                                    dims=dims.use
                                    
)

BDL3.2025.1.27.IT2 <- FindClusters(BDL3.2025.1.27.IT2,
                                   resolution= 2
                                   
)
BDL3.2025.1.27.IT2<- RunUMAP(BDL3.2025.1.27.IT2, 
                             dims=dims.use,
                             min.dist = .2
)
DimPlot(BDL3.2025.1.27.IT2, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)

#Create another set of featureplots and violinplots that show the nCount_RNA, nFeature_RNA, and percent.mt for your new object

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/UMAP/Iteration_2/")

png("BDL3.2025.1.27_UMAP_1.png", res=300, unit="in", height=8, width=11)
DimPlot(BDL3.2025.1.27.IT2, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE) + NoLegend()
dev.off()

png("BDL3.2025.1.27_nCount_RNA.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27.IT2, features = "nCount_RNA", label = TRUE, repel = TRUE)
dev.off()

png("BDL3.2025.1.27_nFeature_RNA.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27.IT2, features = "nFeature_RNA", label = TRUE, repel = TRUE)
dev.off()

png("BDL3.2025.1.27_percent.mt.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27.IT2, features = "percent.mt", label = TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/Iteration_2/")

png("BDL3.2025.1.27_cluster_VlnPlot.nCount_RNA.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27.IT2, features = "nCount_RNA", split.by = "seurat_clusters")
dev.off()

png("BDL3.2025.1.27_cluster_VlnPlot.nFeature_RNA.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27.IT2, features = "nFeature_RNA", split.by = "seurat_clusters")
dev.off()

png("BDL3.2025.1.27_cluster_VlnPlot.percent.mt.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27.IT2, features = "percent.mt", split.by = "seurat_clusters")
dev.off()

# Run FindAllMarkers again to pick out whichever specific clusters need removal.

BDL3.2025.1.27.IT2.Markers <- FindAllMarkers(BDL3.2025.1.27.IT2, logfc.threshold = 0.25, only.pos = T)
BDL3.2025.1.27.IT2.Markers$ratio <- BDL3.2025.1.27.IT2.Markers$pct.1/BDL3.2025.1.27.IT2.Markers$pct.2
BDL3.2025.1.27.IT2.Markers$power <- BDL3.2025.1.27.IT2.Markers$ratio*BDL3.2025.1.27.IT2.Markers$avg_log2FC

# After review, we have decided to remove the clusters 15 and 19

# Iteration 3

BDL3.2025.1.27.IT3<- subset(BDL3.2025.1.27.IT2, idents = c(15, 19), invert = T)

# An object of class Seurat 
# 32883 features across 10128 samples within 1 assay 
# Active assay: RNA (32883 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

BDL3.2025.1.27.IT3<- FindVariableFeatures(BDL3.2025.1.27.IT3, verbose=FALSE, nfeatures=2000)
BDL3.2025.1.27.IT3<- ScaleData(BDL3.2025.1.27.IT3, features = VariableFeatures(BDL3.2025.1.27.IT3))
BDL3.2025.1.27.IT3<- RunPCA(BDL3.2025.1.27.IT3, features = VariableFeatures(BDL3.2025.1.27.IT3), npcs = 100)

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/PCA/Iteration_3")

png("BDL3.2025.1.27_PCA1.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT3, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("BDL3.2025.1.27_PCA2.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT3, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA3.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT3, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA4.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT3, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA5.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT3, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

png("BDL3.2025.1.27_PCA6.png", res=300, unit="in", height=8, width=11)
DimHeatmap(BDL3.2025.1.27.IT3, dims = 46:54, cells = 500, balanced = TRUE)
dev.off()

png(filename = 'BDL3.2025.1.27.ElbowPlot.png', res=300, unit="in", height=8, width=11)
ElbowPlot(BDL3.2025.1.27.IT3, ndims = 100)
dev.off()

dims.use <- c(1:36)


BDL3.2025.1.27.IT3 <- FindNeighbors(BDL3.2025.1.27.IT3,
                                    reduction="pca",
                                    k.param = 20,
                                    dims=dims.use
                                    
)

BDL3.2025.1.27.IT3 <- FindClusters(BDL3.2025.1.27.IT3,
                                   resolution= 2
                                   
)

BDL3.2025.1.27.IT3<- RunUMAP(BDL3.2025.1.27.IT3, 
                             dims=dims.use,
                             min.dist = .2
)

DimPlot(BDL3.2025.1.27.IT3, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)


setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/UMAP/Iteration_3/")

png("BDL3.2025.1.27_UMAP_1.png", res=300, unit="in", height=8, width=11)
DimPlot(BDL3.2025.1.27.IT3, shuffle=TRUE, raster=FALSE, pt.size=1, label=TRUE, repel = TRUE) + NoLegend()
dev.off()

png("BDL3.2025.1.27_nCount_RNA.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27.IT3, features = "nCount_RNA", label = TRUE, repel = TRUE)
dev.off()

png("BDL3.2025.1.27_nFeature_RNA.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27.IT3, features = "nFeature_RNA", label = TRUE, repel = TRUE)
dev.off()

png("BDL3.2025.1.27_percent.mt.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3.2025.1.27.IT3, features = "percent.mt", label = TRUE, repel = TRUE)
dev.off()

setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BDL3_Check_2025.1.27/Plots/Iteration_3/")

png("BDL3.2025.1.27_cluster_VlnPlot.nCount_RNA.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27.IT3, features = "nCount_RNA", split.by = "seurat_clusters")
dev.off()

png("BDL3.2025.1.27_cluster_VlnPlot.nFeature_RNA.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27.IT3, features = "nFeature_RNA", split.by = "seurat_clusters")
dev.off()

png("BDL3.2025.1.27_cluster_VlnPlot.percent.mt.png", res=300, unit="in", height=8, width=11)
VlnPlot(BDL3.2025.1.27.IT3, features = "percent.mt", split.by = "seurat_clusters")
dev.off()

BDL3.2025.1.27.IT3.Markers <- FindAllMarkers(BDL3.2025.1.27.IT3, logfc.threshold = 0.25, only.pos = T)
BDL3.2025.1.27.IT3.Markers$ratio <- BDL3.2025.1.27.IT3.Markers$pct.1/BDL3.2025.1.27.IT3.Markers$pct.2
BDL3.2025.1.27.IT3.Markers$power <- BDL3.2025.1.27.IT3.Markers$ratio*BDL3.2025.1.27.IT3.Markers$avg_log2FC


###After going through the clusters through FindAllMarkers one last time, we have determined that
# we are satisfied with our current object iteration. We can reduce the number of clusters by changing
# the resolution to a smaller value.

BDL3.2025.1.27.IT3 <- FindClusters(BDL3.2025.1.27.IT3,
                                   resolution= .3
                                   
)

BDL3.2025.1.27.IT3<- RunUMAP(BDL3.2025.1.27.IT3, 
                             dims=dims.use,
                             min.dist = .2
)

#For reference, I recommend saving your cluster numbers to the meta.data slot. The line of code below will write 
#whatever is your currently active Identity (the label that shows when you run a DimPlot to create a UMAP) into the 
#metadata slot you have named. 
BDL3.2025.1.27.IT3$Seurat.Clusters <- Idents(BDL3.2025.1.27.IT3)

DimPlot(BDL3.2025.1.27.IT3, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)

png("BDL3.2025.1.27_cluster_Simplified.png", res=300, unit="in", height=8, width=11)
DimPlot(BDL3.2025.1.27.IT3, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)
dev.off()

# Save your initial object!

save(BDL3.2025.1.27.IT3, file = "BDL3.2025.1.27.IT3.CLEANED.2025.1.27.Robj")

# Annotating
# There are a number of metadata annotations you can add to make identification easier when creating UMAPs. 
# Your object will be merged with other samples from either similar or different experimental conditions. Having these
# "Tags" will be useful in not just identifying groups of cells, but also if you need to identify changed or conserved
# features across a given identity for differential analysis.

DimPlot(BDL3.2025.1.27.IT3, shuffle=TRUE, raster=FALSE, pt.size=1, label=FALSE)

BDL3.2025.1.27.IT3$Sample <- "BDL3"
BDL3.2025.1.27.IT3$CellClass <- "Epithelial"
BDL3.2025.1.27.IT3$Condition <- "Engineered-24Hr"
BDL3 <- BDL3.2025.1.27.IT3


# We are quickly looking at some population identifying markers to generate preliminary annotations for our object.
# For reference: Scgb1a1 is a club cell marker, Krt13 is a Hillock cell marker, Aqp5 a AT1 marker, Top2a cell cycle gene,
# and Tp63 and Krt14 are basal cell markers

png("BDL3.2025.1.27_ClubMarker.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3, features = "Scgb1a1", label = T)
dev.off()
png("BDL3.2025.1.27_HillockMarker.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3, features = "Krt13", label = T)
dev.off()

png("BDL3.2025.1.27_AT1Marker.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3, features = "Aqp5", label = T)
dev.off()

png("BDL3.2025.1.27_CellCycle.png", res = 300, unit = "in", height=8, width=11)
FeaturePlot(BDL3, features = "Top2a", label = T)
dev.off()

png("BDL3.2025.1.27_BasalMarker.png", res = 300, unit = "in", height=8, width=11)
a1<- FeaturePlot(BDL3, features = "Tp63", label = T)
a2<- FeaturePlot(BDL3, features = "Krt14", label = T)
cowplot::plot_grid(a1, a2, nrow = 1)
dev.off()

# Based on expression levels shown in the featureplot above, we can attribute identities to our numbered clusters using RenameIdents()

BDL3 <-RenameIdents(BDL3,
                    "0" = "Cycling_Basal-Like",
                    "1" = "Basal-Like",
                    "2" = "AT1_Club-Like",
                    "3" = "Hillock-Like",
                    "4" = "Cycling_Basal-Like",
                    "5" = "Club-Like")

# To store these new annotations permanently for future use store them inside a new meta.data slot. We are calling this "prelim.annotations"

BDL3$prelim.annotations <- Idents(BDL3)
DimPlot(BDL3, group.by = "prelim.annotations")

#Finally, save your newly annotated work.
save(BDL3, file = "BDL3.prelim.annotated.2025.1.28.Robj")
