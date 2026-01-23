####New Module Score Figure 8 Adjustments

AbBasal_genes.human.updated <- c("CDH2", "CDKN2A", "PTGS2", "HMGA2", "ITGB6", "GPR87", "LAMB3", "MMP7", "EPHB2", "PRSS2", "GDF15", "PXDN", "KRT17", "FN1", "VIM", "OCIAD2")


Basal_genes.human.updated <- c("KRT5", "KRT14", "AQP3", "COL17A1", "SPRR1B", "KRT16", "DSG3", "DLK2", "LAMA3", "SERPINB5")


Hillock_genes.human.updated <- c("ITGA2", "ITGA6", "ITGB1", "ITGB4", "ECM1", "SERPINB2", "KRT6A", "KRT13", "IGFBP3", "MUC4")

AbBasal_genes <- tolower(AbBasal_genes.human.updated)
Basal_genes <- tolower(Basal_genes.human.updated)
Hillock_genes <- tolower(Hillock_genes.human.updated)

AbBasal_genes<- str_to_title(AbBasal_genes)
Basal_genes<- str_to_title(Basal_genes)
Hillock_genes<- str_to_title(Hillock_genes)

testerfiles <- AddModuleScore(testerfiles, features = list(AbBasal_genes), name="AbBasal_Module")
testerfiles <- AddModuleScore(testerfiles, features = list(Basal_genes), name="Basal_Module")
testerfiles <- AddModuleScore(testerfiles, features = list(Hillock_genes), name="Hillock_Module")


testerfiles <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5


fix.sc.ab_basaloid <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.25, 1), oob = scales::squish)

png(file = "Ab_Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
AbBasaloid_Module_Atlas <- FeaturePlot(testerfiles, features = "AbBasal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
AbBasaloid_Module_Atlas.2 <- lapply(AbBasaloid_Module_Atlas, function (x) x + fix.sc.ab_basaloid)
CombinePlots(AbBasaloid_Module_Atlas.2) + NoAxes() + ggtitle("Aberrant Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")
dev.off()


fix.sc.hillock <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.5, 1), oob = scales::squish)

png(file = "Hillock.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Hillock_Module_Atlas <- FeaturePlot(testerfiles, features = "Hillock_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Hillock_Module_Atlas.2 <- lapply(Hillock_Module_Atlas, function (x) x + fix.sc.hillock)
CombinePlots(Hillock_Module_Atlas.2) + NoAxes() + ggtitle("Hillock Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")
dev.off()


fix.sc.basal <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-1, 1.5), oob = scales::squish)

png(file = "Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Basal_Module_Atlas <- FeaturePlot(testerfiles, features = "Basal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Basal_Module_Atlas.2 <- lapply(Basal_Module_Atlas, function (x) x + fix.sc.basal)
CombinePlots(Basal_Module_Atlas.2) + NoAxes() + ggtitle("Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")
dev.off()



ATI_Module_Values <- testerfiles@meta.data$ATI_Module1
ATII_Module_Values <- testerfiles@meta.data$ATII_Module1
ATII_ATI_Module_Values <- testerfiles@meta.data$ATII_ATI_Module1
Basal_Module_Values <- testerfiles@meta.data$Basal_Module1
BASC_Module_Values <- testerfiles@meta.data$BASC_Module1
Ciliated_Module_Values <- testerfiles@meta.data$Ciliated_Module1
Hillock_Module_Values <- testerfiles@meta.data$Hillock_Module1
Secretory_Module_Values <- testerfiles@meta.data$Secretory_Module1
Tuft_Module_Values <- testerfiles@meta.data$Tuft_Module1
Aberrant_Basaloid_Module_Values <- testerfiles@meta.data$AbBasal_Module1

Condition_Names <- testerfiles@meta.data$ConditionRearrangedNewName

module_trend_plot <- tibble(ATI_Module_Values, ATII_Module_Values, 
                            ATII_ATI_Module_Values, Basal_Module_Values, 
                            BASC_Module_Values, Ciliated_Module_Values,
                            Hillock_Module_Values, Secretory_Module_Values, 
                            Tuft_Module_Values, Aberrant_Basaloid_Module_Values, Condition_Names)
module_trend_plot.2 <- pivot_longer(module_trend_plot, 
                                    cols = c("ATI_Module_Values", 
                                             "ATII_ATI_Module_Values", 
                                             "ATII_Module_Values",
                                             "Basal_Module_Values", 
                                             "BASC_Module_Values",
                                             "Ciliated_Module_Values",
                                             "Tuft_Module_Values",
                                             "Secretory_Module_Values", 
                                             "Aberrant_Basaloid_Module_Values",
                                             "Hillock_Module_Values"), 
                                    
                                    names_to = "Module_Type", 
                                    
                                    values_to = "Module_Score_Value"
)

module_trend_df <- module_trend_plot.2

module_trend_point_df.ATI <- filter(module_trend_df, Module_Type == "ATI_Module_Values")
module_trend_point_df.ATII <- filter(module_trend_df, Module_Type == "ATII_Module_Values")
module_trend_point_df.ATII_ATI <- filter(module_trend_df, Module_Type == "ATII_ATI_Module_Values")
module_trend_point_df.Basal <- filter(module_trend_df, Module_Type == "Basal_Module_Values")
module_trend_point_df.BASC <- filter(module_trend_df, Module_Type == "BASC_Module_Values")
module_trend_point_df.Ciliated <- filter(module_trend_df, Module_Type == "Ciliated_Module_Values")
module_trend_point_df.Hillock <- filter(module_trend_df, Module_Type == "Hillock_Module_Values")
module_trend_point_df.Secretory <- filter(module_trend_df, Module_Type == "Secretory_Module_Values")
module_trend_point_df.Tuft <- filter(module_trend_df, Module_Type == "Tuft_Module_Values")
module_trend_point_df.AbBasal <- filter(module_trend_df, Module_Type == "Aberrant_Basaloid_Module_Values")


condition_cols <- c("red", "blue", "yellow", "green", "purple", "orange")
png(file = "AbBasal_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.AbBasal, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) 

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30))
dev.off()

png(file = "Basal_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Basal, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) 

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30))
dev.off()

png(file = "Hillock_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Hillock, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) 

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30))
dev.off()



fix.sc.basal <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-1, 2), oob = scales::squish)

png(file = "Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Basal_Module_Atlas <- FeaturePlot(testerfiles, features = "Basal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Basal_Module_Atlas.2 <- lapply(Basal_Module_Atlas, function (x) x + fix.sc.basal)
CombinePlots(Basal_Module_Atlas.2) + NoAxes() + ggtitle("Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()


fix.sc.ab_basaloid <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.25, 1), oob = scales::squish)


png(file = "Ab_Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
AbBasaloid_Module_Atlas <- FeaturePlot(testerfiles, features = "AbBasal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
AbBasaloid_Module_Atlas.2 <- lapply(AbBasaloid_Module_Atlas, function (x) x + fix.sc.ab_basaloid)
CombinePlots(AbBasaloid_Module_Atlas.2) + NoAxes() + ggtitle("Aberrant Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()




module_trend_df.avg_unpivoted.zNorm.Embryo <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "Embryo")
module_trend_df.avg_unpivoted.zNorm.Start <-filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "St. Dclk1")
module_trend_df.avg_unpivoted.zNorm.P0 <-  filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "P0-2D")
module_trend_df.avg_unpivoted.zNorm.P3 <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "P3-2D")
module_trend_df.avg_unpivoted.zNorm.24Hour <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "24 Hour")
module_trend_df.avg_unpivoted.zNorm.FiveDay <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "Five Day")


png(file = "Avg_Module_Radar_ZNorm_Plot.Condition.Split.png", width=12, height=18, units = 'in',res=300, type = "cairo")
m1<-ggradar(module_trend_df.avg_unpivoted.zNorm.Embryo, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("red"), fill.alpha = 0.5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.25) + ggtitle("Embryo") + theme(plot.title=element_text(face="bold"))

m2<-ggradar(module_trend_df.avg_unpivoted.zNorm.Start, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("blue"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("St. Dclk1")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m3<-ggradar(module_trend_df.avg_unpivoted.zNorm.P0, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("green"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("P0-2D")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m4<-ggradar(module_trend_df.avg_unpivoted.zNorm.P3, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("yellow"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("P0-3D")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m5<-ggradar(module_trend_df.avg_unpivoted.zNorm.24Hour, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("purple"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("24 Hour")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m6<-ggradar(module_trend_df.avg_unpivoted.zNorm.FiveDay, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("orange"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("Five Day")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"), axis.label.size = 6.5)
cowplot::plot_grid(m1, m2, m3, m4, m5, m6, ncol = 2, nrow = 3)
dev.off()
