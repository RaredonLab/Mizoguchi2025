load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.1.30/workspacedata.UPDATED.2025.1.30.RData")
load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.2.4/AllEpiObjectMerge.Updated.2025.3.2.Robj")

####Supplementary Figure Drafts


####We will have two: the annotations-based heatmaps and the global, exclusive condition appearance
my.orderA <- c("Embryogenesis", "St. Dclk1", "P0-2D", 
               "P3-2D", "Engineered-24Hr", "Engineered-FiveDay")
my.orderB <- c('frl1', 'frl2', 'NRL19', 
               'St-1', 'St-2', 'St-3', 
               'P0-1', 'P0-2', 'P0-3', 
               'P3-1', 'P3-2', 'P3-3', 
               'BDL1', 'BDL2', 'BDL3', 
               'LEP_DL1', 'LEP_DL2', 'LEP_DL3')

merged.obj$SampleRearranged <- factor(x = merged.obj$Sample, levels = my.orderB)
merged.obj$ConditionRearranged <- factor(x = merged.obj$Condition, levels = my.orderA)

Idents(merged.obj) <- merged.obj$Condition 
table(merged.obj$Condition)
downsampled <- subset(merged.obj, downsample = 2315)
downsampled <- ScaleData(downsampled,features = rownames(downsampled))

downsampled$ConditionRearranged <- factor(x = downsampled$Condition, levels = my.orderA)
downsampled$SampleRearranged <- factor(x = downsampled$Sample, levels = my.orderB)
col.pal <- list()
col.pal$Condition <- c('red','blue', 'green', 'yellow', 'purple', 'orange')
col.pal$SampleRearranged <- c('orange','purple','yellow',
                              'brown3', 'gray', 'pink', 
                              'green3', 'red3', 'magenta', 
                              '#A3C3D9', '#FBAF00', '#574B60',
                              '#E84855', '#E0E0E2','#4C86A8',
                              '#537A5A', '#795C5F', '#E2ADF2') 
names(col.pal$Condition) <- c("Embryogenesis", "St. Dclk1", "Engineered-P0", 
                              "Engineered-P3", "Engineered-3D", "Engineered-FiveDay") 
names(col.pal$SampleRearranged) <-  c('frl1', 'frl2', 'NRL19', 
                                      'St-1', 'St-2', 'St-3', 
                                      'P0-1', 'P0-2', 'P0-3', 
                                      'P3-1', 'P3-2', 'P3-3', 
                                      'BDL1', 'BDL2', 'BDL3', 
                                      'LEP_DL1', 'LEP_DL2', 'LEP_DL3')

Idents(downsampled) <- downsampled$ConditionRearranged
downsampled <- RenameIdents(downsampled,
                            "Engineered-24Hr" = "24 Hour",
                            "Engineered-FiveDay" = "Five Day",
                            "Embryogenesis" = "Embryo"
                            )
downsampled$ConditionNew <- Idents(downsampled)
downsampled$ConditionNew <- factor(downsampled$ConditionNew, levels = c("Embryo", "St. Dclk1", "P0-2D", "P3-2D", "24 Hour", "Five Day"))
###Embryogenesis Global Specificity
Embryo.Only <- intersect(intersect(intersect(intersect(EmbryoOverP0Genes.cleaned.NoCC, 
                                                       EmbryoOverStartGenes.cleaned.NoCC),
                                             EmbryoOver24HrGenes.cleaned.NoCC),
                                   EmbryoOverFiveDayGenes.cleaned.NoCC),
                         EmbryoOverP3Genes.cleaned.NoCC)

png(file = 'Embryo.Only.Supplement.1.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Embryo.Only[1:50], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Embryo.Only[1:50],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Embryo.Only.Supplement.2.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Embryo.Only[51:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Embryo.Only[51:100],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Embryo.Only.Supplement.3.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Embryo.Only[101:150], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Embryo.Only[101:150],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Embryo.Only.Supplement.Full.png', width=20, height=15, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionNew' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Embryo.Only[1:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Embryo.Only[1:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()
###Starting Global Specificity

Starting.Only <- intersect(intersect(intersect(intersect(StartingOverEmbryoGenes.cleaned.NoCC, 
                                                         StartingOverFiveDayGenes.cleaned.NoCC),
                                               StartingOverP0Genes.cleaned.NoCC),
                                     StartingOverP3Genes.cleaned.NoCC),
                           StartingOver24HrGenes.cleaned.NoCC)

png(file = 'Starting.Only.Supplement.1.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Starting.Only[1:50], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Starting.Only[1:50],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Starting.Only.Supplement.2.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Starting.Only[51:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Starting.Only[51:100],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Starting.Only.Supplement.3.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Starting.Only[101:150], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Starting.Only[101:150],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Start.Only.Supplement.Full.png', width=20, height=15, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionNew' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Starting.Only[1:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Starting.Only[1:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

####P0 Global Specificity

P0.Only <- intersect(intersect(intersect(intersect(P0OverEmbryoGenes.cleaned.NoCC, 
                                                   P0OverStartGenes.cleaned.NoCC),
                                         P0OverP3Genes.cleaned.NoCC),
                               P0Over24HrGenes.cleaned.NoCC),
                     P0OverFiveDayGenes.cleaned.NoCC)

png(file = 'P0.Only.Supplement.1.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P0.Only[1:50], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P0.Only[1:50],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'P0.Only.Supplement.2.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P0.Only[51:81], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P0.Only[51:81],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'P0.Only.Supplement.Full.png', width=20, height=15, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionNew' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P0.Only[1:81], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P0.Only[1:81],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

####P3 Global Specificity
P3.Only <- intersect(intersect(intersect(P3OverP0Genes.cleaned.NoCC, P3OverEmbryoGenes.cleaned.NoCC), 
                               P3OverFiveDayGenes.cleaned.NoCC), P3Over24HrGenes.cleaned.NoCC)

P3.Only <- intersect(intersect(intersect(intersect(P3OverStartGenes.cleaned.NoCC, 
                                                   P3OverP0Genes.cleaned.NoCC),
                                         P3OverEmbryoGenes.cleaned.NoCC),
                               P3Over24HrGenes.cleaned.NoCC),
                     P3OverFiveDayGenes.cleaned.NoCC)

png(file = 'P3.Only.Supplement.1.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P3.Only[1:50], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P3.Only[1:50],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'P3.Only.Supplement.2.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P3.Only[51:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P3.Only[51:100],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'P3.Only.Supplement.3.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P3.Only[101:147], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P3.Only[101:147],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()
png(file = 'P3.Only.Supplement.Full.png', width=20, height=15, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionNew' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = P3.Only[1:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=P3.Only[1:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()


####Eng24Hr Global Specificity


Eng24Hr.Only <- intersect(intersect(intersect(intersect(Eng24HrOverP0Genes.cleaned.NoCC, 
                                                        Eng24HrOverP3Genes.cleaned.NoCC),
                                              Eng24HrOverEmbryoGenes.cleaned.NoCC),
                                    Eng24HrOverStartGenes.cleaned.NoCC),
                          Eng24HrOverFiveDayGenes.cleaned.NoCC)

png(file = 'Eng24Hr.Only.Supplement.1.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Eng24Hr.Only[1:50], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Eng24Hr.Only[1:50],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Eng24Hr.Only.Supplement.2.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Eng24Hr.Only[51:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Eng24Hr.Only[51:100],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'Eng24Hr.Only.Supplement.3.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Eng24Hr.Only[101:150], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Eng24Hr.Only[101:150],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()
png(file = 'Eng24Hr.Only.Supplement.Full.png', width=20, height=15, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionNew' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = Eng24Hr.Only[1:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=Eng24Hr.Only[1:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()
####FiveDay Global Specificity


FiveDay.Only <- intersect(intersect(intersect(intersect(FiveDayOverP0Genes.cleaned.NoCC, 
                                                        FiveDayOverP3Genes.cleaned.NoCC),
                                              FiveDayOverEmbryoGenes.cleaned.NoCC),
                                    FiveDayOverStartGenes.cleaned.NoCC),
                          FiveDayOver24HrGenes.cleaned.NoCC)

png(file = 'FiveDay.Only.Supplement.1.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = FiveDay.Only[1:50], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=FiveDay.Only[1:50],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'FiveDay.Only.Supplement.2.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = FiveDay.Only[51:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=FiveDay.Only[51:100],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'FiveDay.Only.Supplement.3.png', width=9, height=5, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = FiveDay.Only[101:150], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=FiveDay.Only[101:150],
                   selected.label.size = 5,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()

png(file = 'FiveDay.Only.Supplement.Full.png', width=20, height=15, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionNew' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'SampleRearranged' , # sets the second metadata slot to use (secondary column grouping)
                   #tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #tertiary.cols = col.pal$SampleRearranged, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = FiveDay.Only[1:100], # defined above, customize
                   labels = c('Condition', 'Sample'), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=FiveDay.Only[1:100],
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.25)
dev.off()