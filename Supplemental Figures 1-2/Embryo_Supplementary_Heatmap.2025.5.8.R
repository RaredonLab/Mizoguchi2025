###Making our heatmap for Embryo

DimPlot(merged.obj.Embryo.Integ, reduction = "umap.test")

num.list <- c(1, 2, 3, 4, 5)
downreg.list <- c("ATII", "Transitional", "Secretory", "Col+_ATII", "Ciliated")
annotation.list <- c("ATII", "Transitional", "Secretory", "Col+_ATII", "Ciliated")


for(i in num.list) {
  for(j in num.list) {
    if (i == j){ 
      j = j+1
      return
    }
    else{
      SelectionOverOther<- FindMarkers(merged.obj.Embryo.Integ, ident.1 = downreg.list[i], 
                                       ident.2 = annotation.list[j], only.pos = T, logfc.threshold = 0.25)
      SelectionOverOther$ratio <- SelectionOverOther$pct.1/SelectionOverOther$pct.2
      SelectionOverOther$power <-SelectionOverOther$ratio*SelectionOverOther$avg_log2FC
      
      SelectionOverOther <- SelectionOverOther %>% 
        filter (p_val_adj < 0.05) %>% 
        filter (pct.1 >= 0.1) %>%  
        top_n(2000, power)
      
      SelectionOverOther <- SelectionOverOther[order(-SelectionOverOther$power), ]
      
      SelectionOverOtherGenes <- rownames(SelectionOverOther)
      
      SelectionOverOtherGenes.toRemove <- grep(paste(c("AABR0", "LOC"), collapse = "|"), 
                                               SelectionOverOtherGenes, value = TRUE)
      SelectionOverOtherGenes.cleaned <- SelectionOverOtherGenes[! SelectionOverOtherGenes %in% SelectionOverOtherGenes.toRemove]
      
      SelectionOverOtherGenes.CellCycle <- grep(paste(c("Cc", "Cen", "Cdc", "Cep", "Kif", "Kntc", "Ndc", "Tubb", "Top2a"), 
                                                      collapse = "|"), SelectionOverOtherGenes.cleaned, value = TRUE)
      
      SelectionOverOtherGenes.cleaned.NoCC <- SelectionOverOtherGenes.cleaned[! SelectionOverOtherGenes.cleaned %in% SelectionOverOtherGenes.CellCycle]
      
      assign(paste0(downreg.list[i], "Over", annotation.list[j]), SelectionOverOther)
      assign(paste0(downreg.list[i], "Over", annotation.list[j], "cleaned.NoCC"), SelectionOverOtherGenes.cleaned.NoCC)
      
    }
  }
}
SelectionOverOther<- FindMarkers(merged.obj.Embryo.Integ, ident.1 = "Goblet", 
                                 ident.2 = "Goblet", only.pos = T, logfc.threshold = 0.25)
SelectionOverOther$ratio <- SelectionOverOther$pct.1/SelectionOverOther$pct.2
SelectionOverOther$power <-SelectionOverOther$ratio*SelectionOverOther$avg_log2FC

Transitional_only <- intersect(intersect(intersect(TransitionalOverATIIcleaned.NoCC,`TransitionalOverCol+_ATIIcleaned.NoCC`),TransitionalOverCiliatedcleaned.NoCC),  TransitionalOverSecretorycleaned.NoCC)


ATII_only <- intersect(intersect(intersect(TransitionalOverATIIcleaned.NoCC,`TransitionalOverCol+_ATIIcleaned.NoCC`),TransitionalOverCiliatedcleaned.NoCC),  TransitionalOverSecretorycleaned.NoCC)

Secretory_only <- intersect(intersect(intersect(SecretoryOverATIIcleaned.NoCC,`SecretoryOverCol+_ATIIcleaned.NoCC`),SecretoryOverCiliatedcleaned.NoCC),  SecretoryOverTransitionalcleaned.NoCC)

`Col+_ATII_only` <- intersect(intersect(intersect(`Col+_ATIIOverATIIcleaned.NoCC`,`Col+_ATIIOverSecretorycleaned.NoCC`),`Col+_ATIIOverCiliatedcleaned.NoCC`),  `Col+_ATIIOverTransitionalcleaned.NoCC`)

Ciliated_only <- intersect(intersect(intersect(CiliatedOverATIIcleaned.NoCC,`CiliatedOverCol+_ATIIcleaned.NoCC`),CiliatedOverTransitionalcleaned.NoCC),  CiliatedOverSecretorycleaned.NoCC)




table(merged.obj.Embryo.Integ$annotations.2025.4.16)
Idents(merged.obj.Embryo.Integ) <- merged.obj.Embryo.Integ$annotations.2025.4.16 
downsampled.merged.obj.Embryo.Integ <- subset(merged.obj.Embryo.Integ, downsample = 69) # same number of cells from each condition, but allows celltype distributions to stay real
table(downsampled.merged.obj.Embryo.Integ$annotations.2025.4.16) # same number of cells from each condition now...good for our purposes here

# Scale the object (important becasue we downsampled, and also important in general for heatmaps and many visualizations)
downsampled.merged.obj.Embryo.Integ <- ScaleData(downsampled.merged.obj.Embryo.Integ,features = rownames(downsampled.merged.obj.Embryo.Integ))

# Create a marker list to pick genes from
Idents(downsampled.merged.obj.Embryo.Integ) <- downsampled.merged.obj.Embryo.Integ$annotations.2025.4.16


col.pal <- list()
col.pal$Condition <- c("red","blue", "green")
col.pal$Sample <- c("orange", "purple", "yellow")
col.pal$Annotations <- c( "#ECA72C",   
                          "#FF47DA",   
                          "#40F99B",
                          "#462255",
                          "#8DE4FF"
                         )
names(col.pal$Condition) <- c("Embryogenesis")
names(col.pal$Sample) <- c("frl1", "frl2", "NRL19")
names(col.pal$Annotations) <- c ("ATII", "Transitional", "Secretory", "Col+_ATII", "Ciliated")
downsampled.merged.obj.Embryo.Integ$ConditionRearranged<- factor(downsampled.merged.obj.Embryo.Integ$ConditionRearranged, levels = c("Embryogenesis", "St. Dclk1", "P0-3D", "P3-3D","Engineered-24Hr", "Engineered-FiveDay"))

png(file = 'Embryo.Transitional.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Transitional_only, # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Transitional_only,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

png(file = 'Embryo.Transitional.2.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'new.annotations.2025.4.10' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Transitional_only[51:100], # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Transitional_only[51:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

png(file = 'Embryo.Transitional.3.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'new.annotations.2025.4.10' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Transitional_only[101:150], # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Transitional_only[101:150],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()




png(file = 'Embryo.ATII.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = ATII_only, # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=ATII_only,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()


png(file = 'Embryo.Secretory.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Secretory_only, # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Secretory_only,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

png(file = 'Embryo.Col.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = `Col+_ATII_only`[1:50], # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=`Col+_ATII_only`[1:50],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

png(file = 'Embryo.Col.2.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = `Col+_ATII_only`[51:100], # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=`Col+_ATII_only`[51:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()



png(file = 'Embryo.Ciliated.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Ciliated_only[1:50], # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Ciliated_only[1:50],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

png(file = 'Embryo.Ciliated.2.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Ciliated_only[51:100], # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Ciliated_only[51:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()


cell.cycle<- c("Top2a",Cell_Cycle_only[3:12])

ATII <- c("Akap5", "Wnt3a", "Aebp1", "Rtkn2", "Aqp5", "Tgfb2", "Pdpn", "Krt7", "Wnt3a", "Col4a4")

ATII <- c("Sftpc", "Sftpa1", "S100g", "Lamp3", "Slc34a2", "Defb4", "Pla2g1b", "Napsa", "Lyz2", "Sftpb")

Basal <- c("Ptn", "Krt5", "Krt17", "Tp63", "Krt15", "Krt14", "Aqp3", "Dcn", "Fmo6", "Col17a1")

Ciliated <- c("Cfap70", "Cfap65", "Dnah2", "Pifo", "Dnah1", "Dnai2", "Calml4", "Cdhr3", "Dmc1", "Elmod1")

Goblet <- c("C9", "Muc5b", "Bpifa5", "Bpifb1", "Ano1", "Wfdc2", "Enpp3", "Cyp2a3", "Rarres1", "Lgi1", "Scgb3a2", "Scgb1a1")

Tuft <- c("Sox9", "Dclk1", "Alox5", "Gng13", "Pstpip2", "Ethe1", "Gpc6", "Itpr2", "Ethe1", "Ptpn6")

total.list <- c(ATII_only, Transitional_only,  Secretory_only, `Col+_ATII_only`[1:15], Ciliated_only[1:20])

downsampled.merged.obj.Embryo.Integ$annotations.2025.4.16 <- factor(downsampled.merged.obj.Embryo.Integ$annotations.2025.4.16, levels = c("ATII", "Transitional", "Secretory", "Col+_ATII", "Ciliated"))
merged.obj.Embryo.Integ$annotations.2025.4.16
png(file = 'Embryo.Total.Heatmap.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$Annotations, # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = total.list, # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=total.list,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

