##Change Language to English
Sys.setenv(LANG = "en")

##Setting Working Directory, Avoid Desktop
setwd("C:/Users/sm23g/Documents/scRNAseq_SM/scRNAseq data/Merged starting+P0+P3")

library(dplyr)
library(Seurat)
library(patchwork)
library(cowplot)
library(ggplot2)

## Load R objects of pre-seeding population
### Starting population
load("~/scRNAseq_SM/scRNAseq data/DCLK1 enriched starting population (Sophie)/iBASC_1_cleaned_annos_CC_10-14-2024.Robj")
load("~/scRNAseq_SM/scRNAseq data/DCLK1 enriched starting population (Sophie)/iBASC_2_cleaned_annos_CC_10-14-2024.Robj")
load("~/scRNAseq_SM/scRNAseq data/DCLK1 enriched starting population (Sophie)/iBASC_3_cleaned_annos_CC_10-14-2024.Robj")

### P0 BASCs
load("~/scRNAseq_SM/scRNAseq data/BASC7_P0/Seurat analysis_BASC7_P0/basc7P0.sub1.annotated.2024-11-01.Robj")
load("~/scRNAseq_SM/scRNAseq data/BASC11_P0/Seurat Analysis_BASC11_P0/basc11P0.sub1.2024-10-25.Robj")
load("~/scRNAseq_SM/scRNAseq data/BASC12_P0/Seurat analysis_BASC12_P0/basc12P0.sub1.2024-10-25.Robj")

### P3 BASCs
load("~/scRNAseq_SM/scRNAseq data/BASC3_pre(seeding population for BSL1 and BDL1)/Seurat analysis_BASC3_pre/basc3.sub1.2024-07-23.Robj")
load("~/scRNAseq_SM/scRNAseq data/BASC5_pre_SM (seeding population for BSL3 and BDL3)/Seurat analysis_BASC#5_pre/basc5.sub1.2024-07-23.Robj")
load("~/scRNAseq_SM/scRNAseq data/BASC6_pre_SM (seeding population for BSL2 and BDL2)/Seurat analysis_BASC#6_pre/basc6.sub1.2024-07-23.Robj")

iBASC_1_cleaned$stash <- Idents(iBASC_1_cleaned)
iBASC_1_cleaned$stash <- paste(iBASC_1_cleaned$stash,'St-1',sep='_')
Idents(iBASC_1_cleaned) <- iBASC_1_cleaned$stash
table(Idents(iBASC_1_cleaned))
iBASC_1_cleaned$Sample <- 'St-1'
iBASC_1_cleaned$SampleGroup <- 'St'

iBASC_2_cleaned$stash <- Idents(iBASC_2_cleaned)
iBASC_2_cleaned$stash <- paste(iBASC_2_cleaned$stash,'St-2',sep='_')
Idents(iBASC_2_cleaned) <- iBASC_2_cleaned$stash
table(Idents(iBASC_2_cleaned))
iBASC_2_cleaned$Sample <- 'St-2'
iBASC_2_cleaned$SampleGroup <- 'St'

iBASC_3_cleaned$stash <- Idents(iBASC_3_cleaned)
iBASC_3_cleaned$stash <- paste(iBASC_3_cleaned$stash,'St-3',sep='_')
Idents(iBASC_3_cleaned) <- iBASC_3_cleaned$stash
table(Idents(iBASC_3_cleaned))
iBASC_3_cleaned$Sample <- 'St-3'
iBASC_3_cleaned$SampleGroup <- 'St'


basc7P0.sub1$stash <- Idents(basc7P0.sub1)
basc7P0.sub1$stash <- paste(basc7P0.sub1$stash,'P0-1',sep='_')
Idents(basc7P0.sub1) <- basc7P0.sub1$stash
table(Idents(basc7P0.sub1))
basc7P0.sub1$Sample <- 'P0-1'
basc7P0.sub1$SampleGroup <- 'P0'

basc11P0.sub1$stash <- Idents(basc11P0.sub1)
basc11P0.sub1$stash <- paste(basc11P0.sub1$stash,'P0-2',sep='_')
Idents(basc11P0.sub1) <- basc11P0.sub1$stash
table(Idents(basc11P0.sub1))
basc11P0.sub1$Sample <- 'P0-2'
basc11P0.sub1$SampleGroup <- 'P0'

basc12P0.sub1$stash <- Idents(basc12P0.sub1)
basc12P0.sub1$stash <- paste(basc12P0.sub1$stash,'P0-3',sep='_')
Idents(basc12P0.sub1) <- basc12P0.sub1$stash
table(Idents(basc12P0.sub1))
basc12P0.sub1$Sample <- 'P0-3'
basc12P0.sub1$SampleGroup <- 'P0'


basc3.sub1$stash <- Idents(basc3.sub1)
basc3.sub1$stash <- paste(basc3.sub1$stash,'P3-1',sep='_')
Idents(basc3.sub1) <- basc3.sub1$stash
table(Idents(basc3.sub1))
basc3.sub1$Sample <- 'P3-1'
basc3.sub1$SampleGroup <- 'P3'

basc5.sub1$stash <- Idents(basc5.sub1)
basc5.sub1$stash <- paste(basc5.sub1$stash,'P3-3',sep='_')
Idents(basc5.sub1) <- basc5.sub1$stash
table(Idents(basc5.sub1))
basc5.sub1$Sample <- 'P3-3'
basc5.sub1$SampleGroup <- 'P3'

basc6.sub1$stash <- Idents(basc6.sub1)
basc6.sub1$stash <- paste(basc6.sub1$stash,'P3-2',sep='_')
Idents(basc6.sub1) <- basc6.sub1$stash
table(Idents(basc6.sub1))
basc6.sub1$Sample <- 'P3-2'
basc6.sub1$SampleGroup <- 'P3'


BASC_St.P0.P3_combined <- merge(x = iBASC_1_cleaned,
                             y = list(iBASC_2_cleaned,iBASC_3_cleaned,basc7P0.sub1,basc11P0.sub1,basc12P0.sub1,basc3.sub1,basc5.sub1,basc6.sub1),
                             add.cell.ids = c("St-1","St-2","St-3","P0-1","P0-2","P0-3", "P3-1", "P3-3", "P3-2"))

## embed
BASC_St.P0.P3_combined <- FindVariableFeatures(BASC_St.P0.P3_combined, verbose=FALSE, nfeatures=2000)
BASC_St.P0.P3_combined <- ScaleData(BASC_St.P0.P3_combined, features = VariableFeatures(BASC_St.P0.P3_combined))
BASC_St.P0.P3_combined <- RunPCA(BASC_St.P0.P3_combined, features = VariableFeatures(BASC_St.P0.P3_combined))

png("BASC_St.P0.P3_combined_PCA1.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_combined, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("BASC_St.P0.P3_combined_PCA2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_combined, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("BASC_St.P0.P3_combined_PCA3.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_combined, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("BASC_St.P0.P3_combined_PCA4.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_combined, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("BASC_St.P0.P3_combined_PCA5.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_combined, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()


png("BASC_St.P0.P3_combined_ElbowPlot.png", res=200, unit="in", height=8, width=11)
ElbowPlot(BASC_St.P0.P3_combined, ndims = 50)
dev.off()

BASC_St.P0.P3_combined <-RunUMAP(BASC_St.P0.P3_combined, dims=1:24) 
DimPlot(BASC_St.P0.P3_combined)

BASC_St.P0.P3_combined <- FindNeighbors(BASC_St.P0.P3_combined,dims = 1:24)
BASC_St.P0.P3_combined <-FindClusters(BASC_St.P0.P3_combined, resolution = 0.6)
DimPlot(BASC_St.P0.P3_combined, label=TRUE, pt.size = 0.5)



## Extract Epithelial cells only
### subset by annotation and re-scale
BASC_St.P0.P3_Epi_combined <- subset(BASC_St.P0.P3_combined, idents = c('0','1','2','3','4','5','6','7','8','11','12','13','15','20','22'))
BASC_St.P0.P3_Epi_combined <- ScaleData(BASC_St.P0.P3_Epi_combined, features = VariableFeatures(BASC_St.P0.P3_Epi_combined))
BASC_St.P0.P3_Epi_combined <- RunPCA(BASC_St.P0.P3_Epi_combined, features = VariableFeatures(BASC_St.P0.P3_Epi_combined))

png("BASC_St.P0.P3_Epi_combined_PCA1.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_Epi_combined, dims = 1:9, cells = 500, balanced = TRUE)
dev.off() 

png("BASC_St.P0.P3_Epi_combined_PCA2.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_Epi_combined, dims = 10:18, cells = 500, balanced = TRUE)
dev.off()

png("BASC_St.P0.P3_Epi_combined_PCA3.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_Epi_combined, dims = 19:27, cells = 500, balanced = TRUE)
dev.off()

png("BASC_St.P0.P3_Epi_combined_PCA4.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_Epi_combined, dims = 28:36, cells = 500, balanced = TRUE)
dev.off()

png("BASC_St.P0.P3_Epi_combined_PCA5.png", res=200, unit="in", height=8, width=11)
DimHeatmap(BASC_St.P0.P3_Epi_combined, dims = 37:45, cells = 500, balanced = TRUE)
dev.off()

ElbowPlot(BASC_St.P0.P3_Epi_combined, ndims = 50)

BASC_St.P0.P3_Epi_combined <-RunUMAP(BASC_St.P0.P3_Epi_combined, dims=1:22)
DimPlot(BASC_St.P0.P3_Epi_combined)




DimPlot(BASC_St.P0.P3_Epi_combined, label = TRUE, pt.size = 1)

BASC_St.P0.P3_Epi_combined <-FindClusters(BASC_St.P0.P3_Epi_combined, resolution = 0.6)
DimPlot(BASC_St.P0.P3_Epi_combined, label=TRUE, pt.size = 0.5)


## joinlayers
BASC_St.P0.P3_Epi_combined[['RNA']] <- JoinLayers(BASC_St.P0.P3_Epi_combined[['RNA']])

##creating DEG marker list  
BASC_St.P0.P3_Epi_combined.mark <-FindAllMarkers(BASC_St.P0.P3_Epi_combined, min.pct = 0.1,logfc.threshold = 0.1,only.pos = T)
BASC_St.P0.P3_Epi_combined.mark$ratio <-BASC_St.P0.P3_Epi_combined.mark$pct.1/BASC_St.P0.P3_Epi_combined.mark$pct.2
BASC_St.P0.P3_Epi_combined.mark$power <-BASC_St.P0.P3_Epi_combined.mark$ratio*BASC_St.P0.P3_Epi_combined.mark$avg_log2FC
View(BASC_St.P0.P3_Epi_combined.mark)

##final clustering
png("BASC_St.P0.P3_Epi_combined_before annotation.png", res=300, unit="in", height=8, width=12)
DimPlot(BASC_St.P0.P3_Epi_combined, label=TRUE,  pt.size = 0.5)
dev.off()

##Classing
png("BASC_St.P0.P3_Epi_combined_overview1.png", res=300, unit="in", height=8, width=12)
FeaturePlot(BASC_St.P0.P3_Epi_combined, features = c('Epcam','Col1a1','Ptprc','Cdh5'), pt.size = 1)
dev.off()

png("BASC_St.P0.P3_Epi_combined_overview2.png", res=300, unit="in", height=8, width=12)
FeaturePlot(BASC_St.P0.P3_Epi_combined, features = c('Nkx2-1','Ager','Sftpc','Krt5','Krt15','Scgb1a1','Ccdc153','Dclk1','Sox9'), pt.size = 0.5)
dev.off()

## Group by samples
png("BASC_St.P0.P3_Epi_combined_dimplot_samples.png", res=300, unit="in", height=9, width=11)
DimPlot(BASC_St.P0.P3_Epi_combined, group.by = 'Sample', pt.size = 0.5)
dev.off()

## Split by samples
png("BASC_St.P0.P3_Epi_combined_dimplot_split.samples.png", res=300, unit="in", height=9, width=20)
DimPlot(BASC_St.P0.P3_Epi_combined, split.by = 'Sample', label = F, pt.size = 0.5)+NoLegend()
dev.off()


##Top10 heatmap
BASC_St.P0.P3_Epi_combined <- ScaleData(BASC_St.P0.P3_Epi_combined, features = rownames(BASC_St.P0.P3_Epi_combined))

png("BASC_St.P0.P3_Epi_combined_Top10_Heatmap.png", res=300, unit="in", height=18, width=16)
BASC_St.P0.P3_Epi_combined.mark %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10
DoHeatmap(BASC_St.P0.P3_Epi_combined, features = top10$gene)
dev.off()

BASC_St.P0.P3_Epi_combined <- ScaleData(BASC_St.P0.P3_Epi_combined, features = VariableFeatures(BASC_St.P0.P3_Epi_combined))







#Initial annotations
BASC_St.P0.P3_Epi_combined <- RenameIdents(BASC_St.P0.P3_Epi_combined,
                                    '0'='Basal cell-like', 
                                    '1'='Basal cell-like',
                                    '2'='Distal transitional Progenitors',
                                    '3'='Distal epithelial progenitors',
                                    '4'='Hillock/Basaloid',
                                    '5'='Krt15+ Transitional epithelial cells',
                                    '6'='Cycling basal cell-like',
                                    '7'='Alveolar epithelial cells',
                                    '8'='Cycling distal transitional progenitors',
                                    '9'='Cycling basal cell-like',
                                    '10'='Secretory cells',
                                    '11'='Ciliated cells',
                                    '12'='Basal cell-like',
                                    '13'='AT2',
                                    '14'='Ciliated cells',
                                    '15'='AT1',
                                    '16'='Tuft')
BASC_St.P0.P3_Epi_combined$merged.prelim
names(BASC_St.P0.P3_Epi_combined@meta.data)
BASC_St.P0.P3_Epi_combined$merged.prelim <- Idents(BASC_St.P0.P3_Epi_combined)
BASC_St.P0.P3_Epi_combined$merged.prelim
names(BASC_St.P0.P3_Epi_combined@meta.data)
View(BASC_St.P0.P3_Epi_combined@meta.data)
head(BASC_St.P0.P3_Epi_combined)

##After annotation
png("BASC_St.P0.P3_Epi_combined_after annotation.png", res=300, unit="in", height=8, width=14)
DimPlot(BASC_St.P0.P3_Epi_combined, label=TRUE,  pt.size = 0.5)
dev.off()




# Define an order of cluster identities
my_levels <- c('St','P0','P3')

# Relevel object@ident
BASC_St.P0.P3_Epi_combined@meta.data$SampleGroup <- factor(x = BASC_St.P0.P3_Epi_combined@meta.data$SampleGroup, levels = my_levels)


png("BASC_St.P0.P3_Epi_combined_VlnPlot_CellClass.png", res=300, unit="in", height=8, width=12)
VlnPlot(BASC_St.P0.P3_Epi_combined, features = c('Epcam','Col1a1','Ptprc','Cdh5'), group.by = 'SampleGroup' ,pt.size = 0)
dev.off()

png("BASC_St.P0.P3_Epi_combined_VlnPlot_Stemness.png", res=300, unit="in", height=4, width=12)
VlnPlot(BASC_St.P0.P3_Epi_combined, features = c('Sox2','Sox9','Klf4'), group.by = 'SampleGroup' ,pt.size = 0)
dev.off()

png("BASC_St.P0.P3_Epi_combined_VlnPlot_Regenerative.png", res=300, unit="in", height=8, width=12)
VlnPlot(BASC_St.P0.P3_Epi_combined, features = c('Krt5','Krt8','Krt15','Krt14'), group.by = 'SampleGroup' ,pt.size = 0)
dev.off()

VlnPlot(BASC_St.P0.P3_Epi_combined, features = c('Krt13','Krt18','Krt15','Krt14'), group.by = 'SampleGroup' ,pt.size = 0)



png("Merged.St.P0.P3_FeaturePlot1.png", res=300, unit="in", height=8, width=16)
FeaturePlot(BASC_St.P0.P3_Epi_combined, features = c('Nkx2-1','Ager','Sftpc','Krt5','Krt8','Krt15','Scgb1a1','Ccdc153','Dclk1','Sox2','Sox9','Klf4'), label = F, pt.size = 0.5)
dev.off()






## save R object
save(BASC_St.P0.P3_combined,file='merged_BASC_St.P0.P3_combined.2024-11-01.Robj')
save(BASC_St.P0.P3_Epi_combined,file='merged_BASC_St.P0.P3_Epi_combined_annotated.2024-11-07.Robj')
save(BASC_St.P0.P3_combined.mark,file='merged_BASC_St.P0.P3_combined_markerlist.2024-11-01.Robj')
save(BASC_St.P0.P3_Epi_combined.mark,file='merged_BASC_St.P0.P3_Epi_combined_markerlist.2024-11-01.Robj')
