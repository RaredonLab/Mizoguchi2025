setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/")
color.list <- c("red", "pink", "chocolate", "blue","forestgreen", "salmon", "grey", "maroon", "purple", "black", "limegreen", "yellow", "magenta", "orange", "darkred")
load("ecl_clustering_2024_1_4.Robj")
setwd("/home/hk738/Satoshi_Data/EFL_Filtered/")
load("efl_clustering_2023_11_16.Robj")

##Very quick and dirty marker analysis of ECL and EFL

setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/")
ecl.feats <- FindAllMarkers(ecl, only.pos=TRUE, logfc.threshold=0.5)
ecl.feats$ratio <-ecl.feats$pct.1/ecl.feats$pct.2
ecl.feats$power <- ecl.feats$avg_log2FC*ecl.feats$ratio
write.table(ecl.feats, file="ecl.markers.anno.2024.2.22.txt", sep="\t", row.names=FALSE)

setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_MARKERS/")
efl.feats <- FindAllMarkers(efl, only.pos=TRUE, logfc.threshold=0.5)
efl.feats$ratio <-efl.feats$pct.1/efl.feats$pct.2
efl.feats$power <- efl.feats$avg_log2FC*efl.feats$ratio
write.table(efl.feats, file="efl.markers.anno.2024.2.22.txt", sep="\t", row.names=FALSE)

eclprolif2 <-subset(ecl, idents = c("2", "4"))
DimPlot(eclprolif2)

eclprolif2 <- NormalizeData(eclprolif2, verbose=FALSE)
eclprolif2 <-ScaleData(eclprolif2)
eclprolif2 <-FindVariableFeatures(eclprolif2)
eclprolif2 <- RunPCA(eclprolif2)
DimHeatmap(eclprolif2, dims = 1:9)
ElbowPlot(eclprolif2, ndims = 50)
PCHeatmap(eclprolif2, dims=1:9, balanced = TRUE)
eclprolif2 <- RunUMAP(eclprolif2, dims = 1:50, n.neighbors = 25)
DimPlot(eclprolif2, label = TRUE)
eclprolif2 <- FindNeighbors(eclprolif2, dims = 1:50)
eclprolif2 <- FindClusters(eclprolif2, resolution = .25)
DimPlot(eclprolif2)
FeaturePlot(eclprolif2, features = "Cenpf", label = TRUE)
FeaturePlot(eclprolif2, features = c("Top2a", "Cenpf", "Kif26b"), label = TRUE)
eclprolif2.markers <- FindAllMarkers(eclprolif2, onlypos = TRUE)
eclprolif2.markers$ratio <-eclprolif2.markers$pct.1/eclprolif2.markers$pct.2
eclprolif2.markers$power <- eclprolif2.markers$avg_log2FC*eclprolif2.markers$ratio

setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10//")
png("eclprolif2_subset_cluster.2024.2.22.png", res=300, unit="in", height=8, width=11)
DimPlot(eclprolif2, label = TRUE)
dev.off()

ecl <-RenameIdents(ecl,
                          "0" = "Vascular",
                          "1" = "Lymphatic",
                          "2" = "Lymphatic_Cell_Cycle",
                          "3" = "Vascular_Cell_Cycle",
                          "4" = "Lymphatic_Cell_Cycle",
                          "5" = "Lymphatic"
                          )
ecl$endo.ident <- Idents(ecl)
DimPlot(ecl, label = TRUE)
ecl@meta.data$orig.ident <- "ECL"
save(ecl, file = "ecl.annotated.2024.2.22.Robj")

FeaturePlot(ecl, features = "Foxp2")
VlnPlot(ecl, features = "Top2a")

FeaturePlot(efl, features = "Top2a")
VlnPlot(efl, features = "Top2a")
DimPlot(efl, label = TRUE)



FeaturePlot(efl, features = "Col1a1")

efl <-RenameIdents(efl,
                   "0" = "Vascular",
                   "1" = "Lymphatic",
                   "2" = "Fibroblast/Growth",
                   "3" = "Vascular_Cell_Cycle",
                   "4" = "Stress_Response",
                   "5" = "Fibroblast/Growth",
                   "6" = "Fibroblast_Cell_Cycle",
                   "7" = "Lymphatic_Stress",
                   "8" = "Lymphatic",
                   "9" = "Lymphatic_Signalling"
                   )
efl$endo.ident <- Idents(efl)

DimPlot(efl, label = TRUE)
efl@meta.data$orig.ident <- "EFL"
setwd("/home/hk738/Satoshi_Data/EFL_Filtered/")
save(efl, file = "efl_annotated.2024.2.22.Robj")

endo.list <-c(ecl, efl)

lapply(endo.list, FUN = function(endo.list) {
  
  endo.list <- NormalizeData(endo.list)
  endo.list <- FindVariableFeatures(endo.list, selection.method = "vst", nfeatures = 2000)
  
})

intfeatures <- SelectIntegrationFeatures(endo.list)

elanchors <- FindIntegrationAnchors(endo.list, anchor.features = intfeatures)

endo.combined <- IntegrateData(anchorset = elanchors)
DefaultAssay(endo.combined) <- "integrated"

endo.combined <- ScaleData(endo.combined)
endo.combined <- RunPCA(endo.combined)
png("intPCA_set1.png", res=300, unit="in", height=8, width=11)
DimHeatmap(endo.combined, dims = 1:9)
png("intPCA_set2.png", res=300, unit="in", height=8, width=11)
DimHeatmap(endo.combined, dims = 10:19)
ElbowPlot(endo.combined, ndims = 50)
dev.off()
endo.combined <- RunUMAP(endo.combined, dims = 1:50)
endo.combined <- FindNeighbors(endo.combined, dims = 1:50)
endo.combined <- FindClusters(endo.combined, resolution = .5)


setwd("/home/hk738/Satoshi_Data/Endo_Integrated/")
DimPlot(endo.combined, reduction = "umap", label = T)
png("endo_integrated.png", res=300, unit="in", height=8, width=11)
DimPlot(endo.combined, reduction = "umap", label = T)
dev.off()

png("endo_integrated.orig.ident.png", res=300, unit="in", height=8, width=11)
y1 <- DimPlot(endo.combined, reduction = "umap", group.by = c("orig.ident"))
y2 <- DimPlot(endo.combined, reduction = "umap", label = TRUE, repel = TRUE)
y1 + y2
dev.off()

png("combinedintegration.png", res=300, unit="in", height=8, width=11)
y1 + y2
DimPlot(endo.combined, reduction = "umap", split.by = "orig.ident") 
dev.off()
png("original_idents_integration.png", res=300, unit="in", height=8, width=11)
DimPlot(basc.combined, reduction = "umap")

png("Integrated_BASC_2024.2.22.png", res=300, unit="in", height=10, width=12)
DimPlot(endo.combined, reduction = "umap", split.by = "orig.ident", group.by = "endo.ident")
dev.off()
# Sam s creation
setwd("/home/hk738/Satoshi_Data/Endo_Integrated//")
DefaultAssay(endo.combined) <- "RNA"
plot1 <- DimPlot(endo.combined, reduction = "umap", group.by = "orig.ident", cols=color.list[4:6])+ggtitle('Condition')
plot2 <- DimPlot(endo.combined, reduction = "umap", group.by = "endo.ident",cols=color.list)
plot3 <- DimPlot(endo.combined, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
plot4 <- FeaturePlot(endo.combined,'Sox9',max.cutoff = 2,order = T)
png("endo_integrated.exploratory.plot.png", res=300, unit="in", height=10, width=12)
cowplot::plot_grid(plot1,plot2,plot3)
dev.off()

###Denoting Stress Features Found in EFL
setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_2023_10_30/EFL_Features/EFL_Stress_Features/")
png("EFL_Fibro.2024.2.22.png", res=300, unit="in", height=10, width=12)
o1 <- FeaturePlot(efl, features = "Trps1", label = T, repel = T)
o2 <- FeaturePlot(efl, features = "Pdgfrb", label = T, repel = T)
o3 <- FeaturePlot(efl, features = "Pdzrn3", label = T, repel = T)
o4 <- FeaturePlot(efl, features = "Notch2", label = T, repel = T)
o5 <- FeaturePlot(efl, features = "Gpc6", label = T, repel = T)
o6 <- FeaturePlot(efl, features = "Adamts12", label = T, repel = T)
cowplot::plot_grid(o1, o2, o3, o4, o5, o6)
dev.off()

png("EFL_Fibro.v2.2024.2.22.png", res=300, unit="in", height=10, width=12)
o1 <- FeaturePlot(efl, features = "Twist1", label = T, repel = T)
o2 <- FeaturePlot(efl, features = "Grem1", label = T, repel = T)
o3 <- FeaturePlot(efl, features = "Tgfb1i1", label = T, repel = T)
o4 <- FeaturePlot(efl, features = "Wisp1", label = T, repel = T)
o5 <- FeaturePlot(efl, features = "Efemp2", label = T, repel = T)
o6 <- FeaturePlot(efl, features = "Col5a2", label = T, repel = T)
cowplot::plot_grid(o1, o2, o3, o4, o5, o6)
dev.off()

png("EFL_LymphSignal.v2.2024.2.22.png", res=300, unit="in", height=10, width=12)
o1 <- FeaturePlot(efl, features = "Cxcl6", label = T, repel = T)
o2 <- FeaturePlot(efl, features = "Ankrd1", label = T, repel = T)
o3 <- FeaturePlot(efl, features = "Reln", label = T, repel = T)
o4 <- FeaturePlot(efl, features = "Cxcl3", label = T, repel = T)
o5 <- FeaturePlot(efl, features = "Msmp", label = T, repel = T)
cowplot::plot_grid(o1, o2, o3, o4, o5)
dev.off()


png("EFL_Stress.v2.2024.2.22.png", res=300, unit="in", height=10, width=12)
o1 <- FeaturePlot(efl, features = "Il23a", label = T, repel = T)
o2 <- FeaturePlot(efl, features = "Slc7a11", label = T, repel = T)
o3 <- FeaturePlot(efl, features = "Atf3", label = T, repel = T)
o4 <- FeaturePlot(efl, features = "Casp4", label = T, repel = T)
cowplot::plot_grid(o1, o2, o3, o4)
dev.off()

setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/ECL_FEATURES/Features_Revised/ECL_Panendothelial/")
png("panendothelial.anno.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(ecl, features = "Galnt18", label = TRUE)
pe2 <- FeaturePlot(ecl, features = "Sox18", label = TRUE)
pe3 <- FeaturePlot(ecl, features = "Calcrl", label = TRUE)
pe4 <- FeaturePlot(ecl, features = "Itga5", label = TRUE)
pe5 <- FeaturePlot(ecl, features = "Tie1", label = TRUE)
pe6 <- FeaturePlot(ecl, features = "Fli1", label = TRUE)
pe7 <- FeaturePlot(ecl, features = "Cdh5", label = TRUE)
pe8 <- FeaturePlot(ecl, features = "Ets1", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6, pe7, pe8)
dev.off()

setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/ECL_FEATURES/Features_Revised/ECL_Lymph//")
png("lymph.anno.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(ecl, features = "Kdr", label = TRUE)
pe2 <- FeaturePlot(ecl, features = "Sema3a", label = TRUE)
pe3 <- FeaturePlot(ecl, features = "Sema3d", label = TRUE)
pe4 <- FeaturePlot(ecl, features = "Lyve1", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4)
dev.off()


setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/ECL_FEATURES/Features_Revised/")
png("panvasc.anno.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(ecl, features = "Aqp1", label = TRUE)
pe2 <- FeaturePlot(ecl, features = "Clec14a", label = TRUE)
pe3 <- FeaturePlot(ecl, features = "Adgrl4", label = TRUE)
pe4 <- FeaturePlot(ecl, features = "Ets2", label = TRUE)
pe5 <- FeaturePlot(ecl, features = "Flt1", label = TRUE)
pe6 <- FeaturePlot(ecl, features = "Epas1", label = TRUE)
pe7 <- FeaturePlot(ecl, features = "Esam", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6, pe7)
dev.off()

setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/ECL_FEATURES/Features_Revised/")
png("arterial.anno.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(ecl, features = "Gja4", label = TRUE)
pe2 <- FeaturePlot(ecl, features = "Gja5", label = TRUE)
pe3 <- FeaturePlot(ecl, features = "Bmx", label = TRUE)
pe4 <- FeaturePlot(ecl, features = "Efnb2", label = TRUE)
pe5 <- FeaturePlot(ecl, features = "Cxcl12", label = TRUE)
pe6 <- FeaturePlot(ecl, features = "Fn1", label = TRUE)
pe7 <- FeaturePlot(ecl, features = "Sox17", label = TRUE)
pe8 <- FeaturePlot(ecl, features = "Pde3a", label = TRUE)
pe9 <- FeaturePlot(ecl, features = "Pde4d", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6, pe7, pe8, pe9)
dev.off()

setwd("/home/hk738/Satoshi_Data/ECL_Filtered/Single_Cell_2023_30_10/ECL_FEATURES/Features_Revised/")
png("capillary.anno.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(ecl, features = "Rgcc", label = TRUE)
pe2 <- FeaturePlot(ecl, features = "Sparc", label = TRUE)
pe3 <- FeaturePlot(ecl, features = "Sorbs1", label = TRUE)
pe4 <- FeaturePlot(ecl, features = "Adgrl2", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4)
dev.off()

png("venuous.anno.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(ecl, features = "Adamts9", label = TRUE)
pe2 <- FeaturePlot(ecl, features = "Hdac9", label = TRUE)
pe3 <- FeaturePlot(ecl, features = "Ldlrad4", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3)
dev.off()


setwd("/home/hk738/Satoshi_Data/EFL_Filtered/EFL_Feats/")

png("panendothelial.2.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(efl, features = "Galnt18", label = TRUE)
pe2 <- FeaturePlot(efl, features = "Cdh5", label = TRUE)
pe3 <- FeaturePlot(efl, features = "Cav2", label = TRUE)
pe4 <- FeaturePlot(efl, features = "Cav1", label = TRUE)
pe5 <- FeaturePlot(efl, features = "Podxl", label = TRUE)
pe6 <- FeaturePlot(efl, features = "Tie1", label = TRUE)
pe7 <- FeaturePlot(efl, features = "Erg", label = TRUE)
pe8 <- FeaturePlot(efl, features = "Akt3", label = TRUE)
pe9 <- FeaturePlot(efl, features = "Itga5", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6, pe7, pe8, pe9)
dev.off()

png("lymph.2.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(efl, features = "Kdr", label = TRUE)
pe2 <- FeaturePlot(efl, features = "Sema3a", label = TRUE)
pe3 <- FeaturePlot(efl, features = "Sema3d", label = TRUE)
pe4 <- FeaturePlot(efl, features = "Lyve1", label = TRUE)
pe5 <- FeaturePlot(efl, features = "Nr2f2", label = TRUE)
pe6 <- FeaturePlot(efl, features = "Tek", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6)
dev.off()

png("panvascular.2.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(efl, features = "Aqp1", label = TRUE)
pe2 <- FeaturePlot(efl, features = "Clec14a", label = TRUE)
pe3 <- FeaturePlot(efl, features = "Adgrl4", label = TRUE)
pe4 <- FeaturePlot(efl, features = "Esam", label = TRUE)
pe5 <- FeaturePlot(efl, features = "Flt1", label = TRUE)
pe6 <- FeaturePlot(efl, features = "Bmpr2", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6)
dev.off()

png("panarterial.2.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(efl, features = "Bgn", label = TRUE)
pe2 <- FeaturePlot(efl, features = "Mgp", label = TRUE)
pe3 <- FeaturePlot(efl, features = "Sox5", label = TRUE)
pe4 <- FeaturePlot(efl, features = "Dll4", label = TRUE)
pe5 <- FeaturePlot(efl, features = "Vegfa", label = TRUE)
pe6 <- FeaturePlot(efl, features = "Pde4d", label = TRUE)
pe7 <- FeaturePlot(efl, features = "Pde3a", label = TRUE)
pe8 <- FeaturePlot(efl, features = "Gja4", label = TRUE)
pe9 <- FeaturePlot(efl, features = "Fn1", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6, pe7, pe8, pe9)
dev.off()

png("capillary.2.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(efl, features = "Meis1", label = TRUE)
pe2 <- FeaturePlot(efl, features = "Sorbs1", label = TRUE)
pe3 <- FeaturePlot(efl, features = "Itga1", label = TRUE)
pe4 <- FeaturePlot(efl, features = "Sparc", label = TRUE)
pe5 <- FeaturePlot(efl, features = "Cyb5a", label = TRUE)
pe6 <- FeaturePlot(efl, features = "Ifngr1", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6)
dev.off()

png("venuous.2.png", res= 200, unit = "in", height = 8, width =11)
pe1 <- FeaturePlot(efl, features = "Igfbp7", label = TRUE)
pe2 <- FeaturePlot(efl, features = "Sele", label = TRUE)
pe3 <- FeaturePlot(efl, features = "Rora", label = TRUE)
pe4 <- FeaturePlot(efl, features = "Hdac9", label = TRUE)
pe5 <- FeaturePlot(efl, features = "Adamts9", label = TRUE)
pe6 <- FeaturePlot(efl, features = "Nr2f2", label = TRUE)
pe7 <- FeaturePlot(efl, features = "Actn1", label = TRUE)
pe8 <- FeaturePlot(efl, features = "Ldlrad4", label = TRUE)
cowplot::plot_grid(pe1, pe2, pe3, pe4, pe5, pe6, pe7, pe8)
dev.off()