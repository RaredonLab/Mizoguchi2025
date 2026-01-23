library(Seurat)

# Read in the expression matrix The first row is a header row, the first column is rownames
exp.mat <- read.table(file = "/brahms/shared/vignette-data/cell_cycle_vignette_files/nestorawa_forcellcycle_expressionMatrix.txt",
                      header = TRUE, as.is = TRUE, row.names = 1)

# A list of cell cycle markers, from Tirosh et al, 2015, is loaded with Seurat.  We can
# segregate this list into markers of G2/M phase and markers of S phase
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# Create our Seurat object and complete the initalization steps
marrow <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(exp.mat), sparse = T))
marrow <- NormalizeData(marrow)
marrow <- FindVariableFeatures(marrow, selection.method = "vst")
marrow <- ScaleData(marrow, features = rownames(marrow))


marrow <- RunPCA(marrow, features = VariableFeatures(marrow), ndims.print = 6:10, nfeatures.print = 10)

DimHeatmap(marrow, dims = c(8, 10))

marrow <- CellCycleScoring(marrow, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# view cell cycle scores and phase assignments
head(marrow[[]])

# Visualize the distribution of cell cycle markers across
RidgePlot(marrow, features = c("PCNA", "TOP2A", "MCM6", "MKI67"), ncol = 2)


# Running a PCA on cell cycle genes reveals, unsurprisingly, that cells separate entirely by
# phase
marrow <- RunPCA(marrow, features = c(s.genes, g2m.genes))
DimPlot(marrow)



library(ggplot2)
plot <- DimPlot(marrow) + theme(axis.title = element_text(size = 18), legend.text = element_text(size = 18)) +
  guides(colour = guide_legend(override.aes = list(size = 10)))
ggsave(filename = "../output/images/cell_cycle_vignette.jpg", height = 7, width = 12, plot = plot,
       quality = 50)




png(file = 'Embryo2D.Vln.2025.6.5.png', width=12, height=12, units = 'in',res=300, type = "cairo")

Idents(downsampled.embryo.2d) <-downsampled.embryo.2d$ConditionRearranged
downsampled.embryo.2d <- RenameIdents(downsampled.embryo.2d,
                                      "Embryogenesis" = "Embryo")

j1 <- VlnPlot(downsampled.embryo.2d, features = "Wnt7b", cols = color.schema) + NoLegend()
j2<-VlnPlot(downsampled.embryo.2d, features = "Tgfb2", cols = color.schema) + NoLegend()
j3<-VlnPlot(downsampled.embryo.2d, features = "Mki67", cols = color.schema) + NoLegend()
j4<-VlnPlot(downsampled.embryo.2d, features = "Tead2", cols = color.schema) + NoLegend()
j5<-VlnPlot(downsampled.embryo.2d, features = "Birc5", cols = color.schema) + NoLegend()
j6<-VlnPlot(downsampled.embryo.2d, features = "Igf2r", cols = color.schema) + NoLegend()
j7<-VlnPlot(downsampled.embryo.2d, features = "Efnb2", cols = color.schema) + NoLegend()
j8<-VlnPlot(downsampled.embryo.2d, features = "Fn1", cols = color.schema) + NoLegend()
j9<-VlnPlot(downsampled.embryo.2d, features = "Smurf1", cols = color.schema) + NoLegend()
cowplot::plot_grid (j1, j2, j3, j4, j5, j6, j7, j8, j9, ncol = 3, nrow = 3)
dev.off()