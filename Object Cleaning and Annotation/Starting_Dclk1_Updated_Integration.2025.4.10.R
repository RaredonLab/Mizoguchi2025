merged.obj.St.Dclk1.Integ <- merged.obj.St.Dclk1
merged.obj.St.Dclk1.Integ[["RNA"]] <- split(merged.obj.St.Dclk1.Integ[["RNA"]], f = merged.obj.St.Dclk1.Integ$Sample)


merged.obj.St.Dclk1.Integ <- IntegrateLayers(object = merged.obj.St.Dclk1.Integ, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",
                                         verbose = FALSE)

# re-join layers after integration
merged.obj.St.Dclk1.Integ[["RNA"]] <- JoinLayers(merged.obj.St.Dclk1.Integ[["RNA"]])
ElbowPlot(merged.obj.St.Dclk1.Integ, ndims = 50)
PCHeatmap(merged.obj.St.Dclk1.Integ, cells = 500, balanced = T, dims =1:9, reduction = "integrated.cca")
PCHeatmap(merged.obj.St.Dclk1.Integ, cells = 500, balanced = T, dims =10:18, reduction = "integrated.cca")
PCHeatmap(merged.obj.St.Dclk1.Integ, cells = 500, balanced = T, dims =19:27, reduction = "integrated.cca")

merged.obj.St.Dclk1.Integ <- RunUMAP(merged.obj.St.Dclk1.Integ, 
                                 dims = c(1:6, 7, 8:11, 15), 
                                 reduction = "integrated.cca", 
                                 reduction.name = "umap.test")

DimPlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test")

merged.obj.St.Dclk1.Integ <- FindNeighbors(merged.obj.St.Dclk1.Integ, 
                                       reduction = "integrated.cca", 
                                       dims = c(1:6, 7, 8:11, 15)
                                       )

merged.obj.St.Dclk1.Integ <- FindClusters(merged.obj.St.Dclk1.Integ, resolution = .2)

DimPlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test")

FeaturePlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test", features = "Tp63")
DimPlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test", group.by = "CellClass_Final")

save(merged.obj.St.Dclk1.Integ, file = "merged.obj.St.Dclk1.Integ.2025.4.10.Robj")


merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                      features = list(ATI_genes),
                                      name="ATI_Module")

merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                      features = list(ATII_genes),
                                      name="ATII_Module")

merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                      features = list(Ciliated_genes),
                                      name="Ciliated_Module")

merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                      features = list(Secretory_genes),
                                      name="Secretory_Module")

merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                      features = list(Tuft_genes),
                                      name="Tuft_Module")

merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                            features = list(BASC_genes),
                                            name="BASC_Module")

merged.obj.St.Dclk1.Integ <- AddModuleScore(merged.obj.St.Dclk1.Integ,
                                            features = list(ATII_ATI_genes),
                                            name="ATII_ATI_Module")


Idents(merged.obj.St.Dclk1.Integ) <- merged.obj.St.Dclk1.Integ$annotations
FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Ptprc", reduction = "umap.test")

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "ATI_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "ATII_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "Ciliated_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "Secretory_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "Tuft_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "BASC_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

FeaturePlot(merged.obj.St.Dclk1.Integ,
            features = "ATII_ATI_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))

DimPlot(Satoshi.Rachel.Combined.2025.1.28.EpiOnly.5dayUpdate, group.by = "annotations", label = T) +NoLegend()

DimPlot(merged.obj.St.Dclk1)
FeaturePlot(Satoshi.Rachel.Combined.2025.1.28.EpiOnly.5dayUpdate, features = "Ptprc", label = T)
rm(Satoshi.Rachel.Combined.2025.1.28.EpiOnly.5dayUpdate)


starting.integrated.markers <-FindAllMarkers(merged.obj.St.Dclk1.Integ, only.pos = T, logfc.threshold = 0.25)
starting.integrated.markers$ratio <- starting.integrated.markers$pct.1/starting.integrated.markers$pct.2


DimPlot(merged.obj.St.Dclk1.Integ, group.by = 
          "annotations", reduction = "umap.test")

FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Scgb3a2", label = T, reduction = "umap.test")
FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Dnah5", label = T, reduction = "umap.test")

FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Aqp5", label = T, reduction = "umap.test")
FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Top2a", label = T, reduction = "umap.test", order = T)
FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Rsph9", label = T, reduction = "umap.test", order = T)
FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Il25", label = T, reduction = "umap.test", order = T)
FeaturePlot(merged.obj.St.Dclk1.Integ, features = "", label = T, reduction = "umap.test", order = T)

FeaturePlot(merged.obj.St.Dclk1.Integ, features = "Muc5b", label = T, reduction = "umap.test", order = T)
merged.obj.St.Dclk1.Integ$reduction.clusters.2025.4.10 <- Idents(merged.obj.St.Dclk1.Integ)
merged.obj.St.Dclk1.Integ<- RenameIdents(merged.obj.St.Dclk1.Integ,
             "0" = "Secretory",
             "1" = "Ciliated",
             "2" = "ATII",
             "3" = "ATI",
             "4" = "Secretory",
             "5" = "Tuft",
             "6" = "Secretory",
             "7" = "Cell_Cycle",
             "8" = "Secretory"
            
             )

DimPlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test")
merged.obj.St.Dclk1.Integ$annotations.2025.4.10 <- Idents(merged.obj.St.Dclk1.Integ)
DimPlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test", group.by = "annotations.2025.4.10")


merged.obj.St.Dclk1.Integ.secertorysub <- subset(merged.obj.St.Dclk1.Integ, 
                                                 subset = annotations.2025.4.10 == "Secretory")
DimPlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test")


merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]]$scale.data.4.SeuratProject.Engineered.Merged <- NULL
merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]]$scale.data.5.SeuratProject.Engineered.Merged <- NULL
merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]]$scale.data.6.SeuratProject.Engineered.Merged <- NULL

merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]] <- JoinLayers(merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]])


merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]] <- split(merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]], f = merged.obj.St.Dclk1.Integ.secertorysub$Sample)
merged.obj.St.Dclk1.Integ.secertorysub <-FindVariableFeatures(merged.obj.St.Dclk1.Integ.secertorysub)
merged.obj.St.Dclk1.Integ.secertorysub <-ScaleData(merged.obj.St.Dclk1.Integ.secertorysub)
merged.obj.St.Dclk1.Integ.secertorysub <-RunPCA(merged.obj.St.Dclk1.Integ.secertorysub)

merged.obj.St.Dclk1.Integ.secertorysub <- IntegrateLayers(object = merged.obj.St.Dclk1.Integ.secertorysub, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",
                                                     verbose = FALSE)

# re-join layers after integration
merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]] <- JoinLayers(merged.obj.St.Dclk1.Integ.secertorysub[["RNA"]])
ElbowPlot(merged.obj.St.Dclk1.Integ.secertorysub, ndims = 50)
PCHeatmap(merged.obj.St.Dclk1.Integ.secertorysub, cells = 500, balanced = T, dims =1:9, reduction = "integrated.cca")
PCHeatmap(merged.obj.St.Dclk1.Integ.secertorysub, cells = 500, balanced = T, dims =10:18, reduction = "integrated.cca")
PCHeatmap(merged.obj.St.Dclk1.Integ.secertorysub, cells = 500, balanced = T, dims =19:27)
PCHeatmap(merged.obj.St.Dclk1.Integ.secertorysub, cells = 500, balanced = T, dims =28:36)
merged.obj.St.Dclk1.Integ.secertorysub <- RunUMAP(merged.obj.St.Dclk1.Integ.secertorysub, dims = c(1:7, 9), 
                                             reduction = "integrated.cca", reduction.name = "umap.test")
DimPlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test")

merged.obj.St.Dclk1.Integ.secertorysub <- FindNeighbors(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "integrated.cca", dims = c(1:7, 9))
merged.obj.St.Dclk1.Integ.secertorysub <- FindClusters(merged.obj.St.Dclk1.Integ.secertorysub, resolution = .2)
DimPlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test")

merged.obj.St.Dclk1.Integ.secertorysub.markers <- FindAllMarkers(merged.obj.St.Dclk1.Integ.secertorysub, only.pos = T, logfc.threshold = 0.25)
merged.obj.St.Dclk1.Integ.secertorysub.markers$ratio <- merged.obj.St.Dclk1.Integ.secertorysub.markers$pct.1/merged.obj.St.Dclk1.Integ.secertorysub.markers$pct.2
View(merged.obj.St.Dclk1.Integ.secertorysub.markers)



merged.obj.St.Dclk1.Integ.secertorysub <- AddModuleScore(merged.obj.St.Dclk1.Integ.secertorysub,
                                            features = list(BASC_genes),
                                            name="BASC_Module")

FeaturePlot(merged.obj.St.Dclk1.Integ.secertorysub,
            features = "BASC_Module1", label = TRUE, repel = TRUE, reduction = "umap.test", order = T) +
  scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")))




FeaturePlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test", features = "Muc5b", label = T)
FeaturePlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test", features = "Dnai1", label = T)
FeaturePlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test", features = "Dclk1", label = T)
FeaturePlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test", features = "Cfap44", order = T)


FeaturePlot(merged.obj.St.Dclk1.Integ.secertorysub, features = c("Krt13"), split.by = "Sample", label = T, reduction = "umap.test")
merged.obj.St.Dclk1.Integ.secertorysub <- RenameIdents(merged.obj.St.Dclk1.Integ.secertorysub,
                                                  "0" = "Goblet",
                                                  "1" = "Secretory",
                                                  "2" = "Secretory",
                                                  "3" = "Ciliated",
                                                  "4" = "Basal")

merged.obj.St.Dclk1.Integ.secertorysub$annotations.2025.4.10 <- Idents(merged.obj.St.Dclk1.Integ.secertorysub)

DimPlot(merged.obj.St.Dclk1.Integ.secertorysub, reduction = "umap.test")


# Map back
merged.obj.St.Dclk1.Integ$new.annotations.2025.4.10 <- as.character(merged.obj.St.Dclk1.Integ$annotations.2025.4.10)

merged.obj.St.Dclk1.Integ@meta.data[colnames(merged.obj.St.Dclk1.Integ.secertorysub),]$new.annotations.2025.4.10 <- as.character(merged.obj.St.Dclk1.Integ.secertorysub$annotations.2025.4.10)

DimPlot(merged.obj.St.Dclk1.Integ,group.by = 'new.annotations.2025.4.10', reduction = "umap.test")
Idents(merged.obj.St.Dclk1.Integ) <- merged.obj.St.Dclk1.Integ$new.annotations.2025.4.10
save(merged.obj.St.Dclk1.Integ, file = "merged.obj.St.Dclk1.Integ.annotations.updated.2025.4.10.Robj")
DimPlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test")


FeaturePlot(merged.obj.St.Dclk1.Integ, reduction = "umap.test", features = "Muc5b", order = T)
