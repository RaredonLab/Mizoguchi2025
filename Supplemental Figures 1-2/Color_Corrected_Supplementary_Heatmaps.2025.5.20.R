Idents(downsampled.merged.obj.Embryo.Integ) <- downsampled.merged.obj.Embryo.Integ$ConditionRearranged
downsampled.merged.obj.Embryo.Integ <- RenameIdents(downsampled.merged.obj.Embryo.Integ,
                                                    "Embryogenesis" = "Embryo")
downsampled.merged.obj.Embryo.Integ$ConditionRearranged <- Idents(downsampled.merged.obj.Embryo.Integ)
png(file = 'Embryo.Total.Heatmap.2025.5.21.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.Embryo.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'annotations.2025.4.16' , # sets the second metadata slot to use (secondary column grouping)
                   tertiary = 'Sample' , # sets the third metadata slot to use (tertiary column grouping)
                   #quarternary = 'orig.ident' , # not used in this specific function
                   primary.cols = col.pal$Condition, # Needs to be a named list of colors
                   secondary.cols = c("#157F1F", "#8D0801", "#40F99B", "#A4B0F5", "#8DE4FF" ), # Needs to be a named list of colors
                   tertiary.cols = col.pal$Sample, # Needs to be a named list of colors
                   #quarternary.cols = NULL, # not used in this specific function
                   features = total.list, # defined above, customize
                   labels = c('Condition','Annotations', 'Sample' ), # Needs to ordered IDENTICALLY to primary, secondary, tertiary, above, or will produce inaccurately labeled plot
                   selected.row.anotations=total.list,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()


load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.4.24/St.Dclk1.Heatmap.2025.4.24.RData")

col.pal <- list()
col.pal$Condition <- c("red","blue")
col.pal$Sample <- c("brown3", "gray", "pink")
col.pal$Annotations <-c("#462255", "#157F1F",  "#BAFF29",  "#ECA72C", "#8DE4FF",  "#D90368","#40F99B", "#3581B8")
names(col.pal$Condition) <- c("St.  Dclk1")
names(col.pal$Sample) <- c("St-1", "St-2", "St-3")
names(col.pal$Annotations) <- c("ATI", "ATII", "Basal", "Cell_Cycle", "Ciliated", "Goblet", "Secretory", "Tuft")
png(file = 'St.Dclk1.Total.Heatmap.2025.5.21.png', width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.St.Dclk1.Integ,
                   data.type = 'RNA', # sets the assay to pull data from
                   primary = 'ConditionRearranged' , # sets the first metadata slot to use (primary column grouping)
                   secondary = 'new.annotations.2025.4.10' , # sets the second metadata slot to use (secondary column grouping)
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

load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.28/P0.Heatmap.Prep.Genes.2025.3.31.RData")

png(file = "P0.Heatmap.Total.2025.5.21.png", width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.P0.Integ,
                   data.type = 'RNA', 
                   primary = 'ConditionRearranged', 
                   secondary = 'anno.rearranged',
                   tertiary = 'Sample', 
                   primary.cols = color.palette$Condition, 
                   secondary.cols = c("#462255", "#40F99B", "#8DE4FF",  "#FF47DA", "#ECA72C", "#BAFF29", "#FFA69E"), 
                   tertiary.cols = color.palette$Sample, 
                   features = all.feats, 
                   labels = c('Condition','Annotations', 'Sample'), 
                   selected.row.anotations=all.feats,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.31/P3.Features.Heatmap.Workspace.2025.3.31.RData")
png(file = "P3.Heatmap.Total.2025.5.21.png", width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.P3.Integ,
                   data.type = 'RNA', 
                   primary = 'ConditionRearranged', 
                   secondary = 'anno.rearranged',
                   tertiary = 'Sample', 
                   primary.cols = color.palette$Condition, 
                   secondary.cols = c("#462255","#FF47DA", "#ECA72C", "#BAFF29", "#40F99B", "#FFA69E", "#8DE4FF"), 
                   tertiary.cols = color.palette$Sample, 
                   features = all.feats, 
                   labels = c('Condition','Annotations', 'Sample'), 
                   selected.row.anotations=all.feats,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

Idents(downsampled.merged.obj.24Hr.Integ) <- downsampled.merged.obj.24Hr.Integ$ConditionRearranged
downsampled.merged.obj.24Hr.Integ <- RenameIdents(downsampled.merged.obj.24Hr.Integ,
                                                    "Engineered-24Hr" = "24 Hour")
downsampled.merged.obj.24Hr.Integ$ConditionRearranged <- Idents(downsampled.merged.obj.24Hr.Integ)

load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.31/Eng24Hr.Features.Heatmap.Workspace.2025.3.31.RData")
png(file = "Eng24.Heatmap.Total.2025.5.21.png", width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.24Hr.Integ,
                   data.type = 'RNA', 
                   primary = 'ConditionRearranged', 
                   secondary = 'anno.rearranged',
                   tertiary = 'Sample', 
                   primary.cols = color.palette$Condition, 
                   secondary.cols =   c("#462255", "#FF47DA", "#40F99B", "#BAFF29", "#ECA72C", "#8DE4FF"),
                   tertiary.cols = color.palette$Sample, 
                   features = all.feats, 
                   labels = c('Condition','Annotations', 'Sample'), 
                   selected.row.anotations=all.feats,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

Idents(downsampled.merged.obj.FiveDay.Integ) <- downsampled.merged.obj.FiveDay.Integ$Condition
downsampled.merged.obj.FiveDay.Integ <- RenameIdents(downsampled.merged.obj.FiveDay.Integ,
                                                  "Engineered-FiveDay" = "Five Day")
downsampled.merged.obj.FiveDay.Integ$Condition <- Idents(downsampled.merged.obj.FiveDay.Integ)


color.palette$Annotation <- c("#FF4A1C", "#FF47DA", "#40F99B", "#462255", 
                              "#8DE4FF", "#FFA69E")
names(color.palette$Annotation) <- c("Transitional", "Hillock_Like", "Cycling_Epithelial")
png(file = "FiveDay.Heatmap.2025.5.21.png", width=16, height=12, units = 'in',res=300, type = "cairo")
CustomHeatmapOnly3(object = downsampled.merged.obj.FiveDay.Integ,
                   data.type = 'RNA', 
                   primary = 'Condition', 
                   secondary = 'anno.rearranged',
                   tertiary = 'Sample', 
                   primary.cols = c("orange"), 
                   secondary.cols =c("#8D0801","#FF47DA", "#FFA69E" ), 
                   tertiary.cols = color.palette$Sample, 
                   features = all.feats, 
                   labels = c('Condition','Annotations', 'Sample'), 
                   selected.row.anotations=all.feats,
                   selected.label.size = 10,
                   use.scale.data = T,
                   range.frac = 0.2)
dev.off()

