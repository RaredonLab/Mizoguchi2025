setwd("/home/hk738/Satoshi_Data/BASC_Integration/")
color.list <- c("red", "pink", "chocolate", "blue","forestgreen", "salmon", "grey", "maroon", "purple", "black", "limegreen", "yellow", "magenta", "orange", "darkred")
library(patchwork)
library(ggplot2)
basc.list <-c(bascSimple, BDL1)
DimPlot(bascSimple)
DimPlot(BDL1)
lapply(basc.list, FUN = function(basc.list) {
  
  basc.list <- NormalizeData(basc.list)
  basc.list <- FindVariableFeatures(basc.list, selection.method = "vst", nfeatures = 2000)
  
})

intfeatures <- SelectIntegrationFeatures(basc.list)

elanchors <- FindIntegrationAnchors(basc.list, anchor.features = intfeatures)

basc.combined <- IntegrateData(anchorset = elanchors)
DefaultAssay(basc.combined) <- "integrated"

basc.combined <- ScaleData(basc.combined)
basc.combined <- RunPCA(basc.combined)
png("intPCA_set1.png", res=300, unit="in", height=8, width=11)
DimHeatmap(basc.combined, dims = 1:9)
png("intPCA_set2.png", res=300, unit="in", height=8, width=11)
DimHeatmap(basc.combined, dims = 10:19)
ElbowPlot(basc.combined, ndims = 30)
dev.off()
basc.combined <- RunUMAP(basc.combined, dims = 1:25)
basc.combined <- FindNeighbors(basc.combined, dims = 1:25)
basc.combined <- FindClusters(basc.combined, resolution = .2)

DimPlot(basc.combined, reduction = "umap", label = T)
y1 <- DimPlot(basc.combined, reduction = "umap", group.by = c("cell.type.init"))
y2 <- DimPlot(basc.combined, reduction = "umap", label = TRUE, repel = TRUE)
y1 + y2
png("combinedintegration.png", res=300, unit="in", height=8, width=11)
y1 + y2
DimPlot(basc.combined, reduction = "umap", split.by = "orig.ident") 
dev.off()
png("original_idents_integration.png", res=300, unit="in", height=8, width=11)
DimPlot(basc.combined, reduction = "umap")

png("Integrated_BASC_2024.2.21.png", res=300, unit="in", height=10, width=12)
DimPlot(basc.combined, reduction = "umap", split.by = "orig.ident", group.by = "cell.type.init")
dev.off()
# Sam s creation
setwd("/home/hk738/Satoshi_Data/BASC_Integration/")
DefaultAssay(basc.combined) <- "RNA"
plot1 <- DimPlot(basc.combined, reduction = "umap", group.by = "orig.ident", cols=color.list[4:6])+ggtitle('Condition')
plot2 <- DimPlot(basc.combined, reduction = "umap", group.by = "cell.type.init",cols=color.list)
plot3 <- DimPlot(basc.combined, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
plot4 <- FeaturePlot(basc.combined,'Sox9',max.cutoff = 2,order = T)
png("integrated.exploratory.plot.png", res=300, unit="in", height=10, width=12)
cowplot::plot_grid(plot1,plot2,plot3)
dev.off()
Idents(basc.combined) <- basc.combined@meta.data$cell.type.init
FindConservedMarkers(basc.combined, ident.1 = "BDL1", grouping.var = "cell.type.init")

combined.versus <- FindMarkers(basc.combined, ident.1 = "BSL1", group.by = "orig.ident", subset.ident= "Club/Basal")

##The below should in theory allow me to subset out all ATI/BASC cells from the dataset, 
##and then compare markers using orig.ident as the point of divergence. In theory, of course.
at1_basc <- subset(basc.combined, idents = "ATI/BASC")
Idents(at1_basc) <- at1_basc@meta.data$orig.ident
at1versus <- FindMarkers(at1_basc, ident.1 = "BDL1", ident.2 = "BSL1", only.pos = T, logfc.threshold = 0)
save(basc.combined, file = "basc_integrated_2024.2.19.Robj")

DimPlot(at1_basc, split.by = "orig.ident")
## We will repeat this process with the other epithelial states and proliferative states

club_basal <- subset(basc.combined, idents = "Club/Basal")
Idents(club_basal) <- club_basal@meta.data$orig.ident

club_Gbp2 <- subset(basc.combined, idents = "Club/Gbp2")
Idents(club_Gbp2) <- club_Gbp2@meta.data$orig.ident

nonrep <- subset(basc.combined, idents = "NonReplicatory_Proliferation")
Idents(nonrep) <- nonrep@meta.data$orig.ident

rep <- subset(basc.combined, idents = "Replicatory_Proliferation")
Idents(rep) <- rep@meta.data$orig.ident

transit <- subset(basc.combined, idents = "Transititory")
Idents(transit) <- transit@meta.data$orig.ident

theme_update(plot.title = element_text(hjust = 0.5))

setwd("/home/hk738/Satoshi_Data/BASC_Integration/Marker_Comparisons/")
png("Integrate_Compare.png", res=300, unit="in", height=8, width=11)
c1 <- DimPlot(at1_basc, split.by = "orig.ident") + ggtitle("AT1_BASC")
c2 <- DimPlot(club_basal, split.by = "orig.ident")+ ggtitle("Club_Basal")
c3 <- DimPlot(club_Gbp2, split.by = "orig.ident") + ggtitle("Club_Gbp2")
c4 <- DimPlot(nonrep, split.by = "orig.ident") + ggtitle("Nonrep")
c5 <- DimPlot(rep, split.by = "orig.ident") + ggtitle("Rep")
c6 <- DimPlot(transit, split.by = "orig.ident") + ggtitle("Transit")
cowplot::plot_grid(c1, c2, c3, c4, c5, c6) 
dev.off()
library(ggplot2)
