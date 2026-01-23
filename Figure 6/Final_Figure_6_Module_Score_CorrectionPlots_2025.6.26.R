
AbBasal_genes

#"Cdh2"   "Cdkn2a" "Ptgs2"  "Hmga2"  "Itgb6"  "Gpr87"  "Lamb3"  "Mmp7"   "Ephb2"  "Prss2"  "Gdf15"  "Pxdn"   "Krt17" 
#"Fn1"    "Vim"    "Ociad2"

Basal_genes

#"Krt5"     "Krt14"    "Aqp3"     "Col17a1"  "Sprr1b"   "Krt16"    "Dsg3"     "Dlk2"     "Lama3"    "Serpinb5"


Hillock_genes

# "Itga2"    "Itga6"    "Itgb1"    "Itgb4"    "Ecm1"     "Serpinb2" "Krt6a"    "Krt13"    "Igfbp3"   "Muc4"  

###Removing Krt17, Sprr1b, and Lama3 from our genes.

AbBasal_genes.revised <-c("Cdh2", "Cdkn2a", "Ptgs2", "Hmga2", "Itgb6", "Gpr87", "Lamb3", "Mmp7", "Ephb2", "Prss2", "Gdf15", "Pxdn", "Fn1", "Vim", "Ociad2")

Basal_genes.revised <- c("Krt5", "Krt14", "Aqp3", "Col17a1", "Krt16", "Dsg3", "Dlk2", "Serpinb5", "S100a2", "Tns4", "Lgals7")

Hillock_genes.revised <-c("Itga2", "Itga6", "Itgb1", "Itgb4", "Ecm1", "Serpinb2", "Krt6a", "Krt13", "Igfbp3", "Muc4")

testerfiles <- AddModuleScore(testerfiles, features = list(AbBasal_genes.revised), name="AbBasal_Module")
testerfiles <- AddModuleScore(testerfiles, features = list(Basal_genes.revised), name="Basal_Module")
testerfiles <- AddModuleScore(testerfiles, features = list(Hillock_genes.revised), name="Hillock_Module")

#### Final Figure 8 Feature Plots
fix.sc.ab_basaloid <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.25, 1), oob = scales::squish)

png(file = "Ab_Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
AbBasaloid_Module_Atlas <- FeaturePlot(testerfiles, features = "AbBasal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
AbBasaloid_Module_Atlas.2 <- lapply(AbBasaloid_Module_Atlas, function (x) x + fix.sc.ab_basaloid)
CombinePlots(AbBasaloid_Module_Atlas.2) + NoAxes() + ggtitle("Aberrant Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5))
dev.off()


fix.sc.hillock <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.5, 1), oob = scales::squish)

png(file = "Hillock.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Hillock_Module_Atlas <- FeaturePlot(testerfiles, features = "Hillock_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Hillock_Module_Atlas.2 <- lapply(Hillock_Module_Atlas, function (x) x + fix.sc.hillock)
CombinePlots(Hillock_Module_Atlas.2) + NoAxes() + ggtitle("Hillock Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5))
dev.off()


fix.sc.basal <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-1, 1.5), oob = scales::squish)

png(file = "Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Basal_Module_Atlas <- FeaturePlot(testerfiles, features = "Basal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Basal_Module_Atlas.2 <- lapply(Basal_Module_Atlas, function (x) x + fix.sc.basal)
CombinePlots(Basal_Module_Atlas.2) + NoAxes() + ggtitle("Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5))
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
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")   + theme(strip.text.x = element_text(size = 20, face="bold")) + ggtitle("Aberrant Basaloid Module Score Density Plot") + theme_bw() + theme(panel.grid = element_blank()) + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold"))

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30)) + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .25))  
dev.off()

png(file = "Basal_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Basal, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")   + theme(strip.text.x = element_text(size = 20, face="bold"))  + ggtitle("Basal Module Score Density Plot")  + theme_bw() + theme(panel.grid = element_blank())  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold"))

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30)) + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .25))   
dev.off()

png(file = "Hillock_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Hillock, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")  + theme(strip.text.x = element_text(size = 20, face="bold")) + ggtitle("Hillock Module Score Density Plot") + theme_bw() + theme(panel.grid = element_blank())  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) 

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30)) + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .25))  
dev.off()

png(file = "ATI_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATI, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + ggtitle("ATI Module Score Density Plot") + theme_bw() + theme(panel.grid = element_blank())  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) 

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30)) + theme(plot.title = element_text(size = 35, face = "bold")) + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .25))  
dev.off()


#####Recreating the radar plot
module_trend_df.avg <- module_trend_df %>%
  group_by(Condition_Names, Module_Type) %>%
  summarize(mean = mean(Module_Score_Value),
            sd   = sd(Module_Score_Value),
            mean_p2sd = mean + 2 * sd,
            mean_m2sd = mean - 2 * sd) %>%
  ungroup()

module_trend_df.avg <- module_trend_df.avg %>% group_by(Condition_Names)

module_trend_df.avg.filtered <- module_trend_df.avg[, c("Condition_Names", "Module_Type", "mean")]

module_trend_df.avg_unpivoted <- pivot_wider(module_trend_df.avg.filtered, names_from = Module_Type, values_from = mean) %>% group_by(Condition_Names)

module_trend_df.avg_unpivoted<- rename(module_trend_df.avg_unpivoted, 
                                       "ATI" = "ATI_Module_Values",
                                       "ATII-ATI" = "ATII_ATI_Module_Values", 
                                       "ATII" = "ATII_Module_Values",
                                       "Basal" = "Basal_Module_Values", 
                                       "BASC" = "BASC_Module_Values",
                                       "Ciliated" = "Ciliated_Module_Values",
                                       "Tuft" = "Tuft_Module_Values",
                                       "Secretory" = "Secretory_Module_Values", 
                                       "AbBasal" = "Aberrant_Basaloid_Module_Values",
                                       "Hillock" = "Hillock_Module_Values"  
)
colnames(module_trend_df.avg_unpivoted)
module_trend_df.avg_unpivoted <- module_trend_df.avg_unpivoted[, c(1, 11, 10, 4, 5, 7, 2, 6, 3, 9, 8)]

module_trend_df.avg_unpivoted.zNorm <- module_trend_df.avg_unpivoted

module_trend_df.avg_unpivoted.zNorm$"AbBasal" <- scale(module_trend_df.avg_unpivoted.zNorm$AbBasal, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"ATI" <- scale(module_trend_df.avg_unpivoted.zNorm$ATI, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"ATII" <- scale(module_trend_df.avg_unpivoted.zNorm$ATII, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"ATII-ATI" <- scale(module_trend_df.avg_unpivoted.zNorm$`ATII-ATI`, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"Basal" <- scale(module_trend_df.avg_unpivoted.zNorm$Basal, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"BASC" <- scale(module_trend_df.avg_unpivoted.zNorm$BASC, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"Ciliated" <- scale(module_trend_df.avg_unpivoted.zNorm$Ciliated, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"Hillock" <- scale(module_trend_df.avg_unpivoted.zNorm$Hillock, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"Secretory" <- scale(module_trend_df.avg_unpivoted.zNorm$Secretory, center = TRUE, scale = TRUE)
module_trend_df.avg_unpivoted.zNorm$"Tuft" <- scale(module_trend_df.avg_unpivoted.zNorm$Tuft, center = TRUE, scale = TRUE)

png(file = "Avg_Module_Radar_ZNorm_Plot.Condition.png", width=18, height=12, units = 'in',res=300, type = "cairo")
ggradar(module_trend_df.avg_unpivoted.zNorm, grid.min = -2, grid.max = 2,  fill = T, group.point.size = 0, group.colours = c("red", "blue", "green", "yellow", "purple", "orange"), fill.alpha = 0.25, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 8) +ggtitle("Scaled Radar Plot of Mean Module Score Across Conditions") + theme(plot.title = element_text(size = 30, face = "bold")) + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=30))
dev.off()

module_trend_df.avg_unpivoted.zNorm.Embryo <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "Embryo")
module_trend_df.avg_unpivoted.zNorm.Start <-filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "St. Dclk1")
module_trend_df.avg_unpivoted.zNorm.P0 <-  filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "P0-2D")
module_trend_df.avg_unpivoted.zNorm.P3 <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "P3-2D")
module_trend_df.avg_unpivoted.zNorm.24Hour <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "24 Hour")
module_trend_df.avg_unpivoted.zNorm.FiveDay <- filter(module_trend_df.avg_unpivoted.zNorm, Condition_Names == "Five Day")


png(file = "Avg_Module_Radar_ZNorm_Plot.Condition.Split.png", width=12, height=18, units = 'in',res=300, type = "cairo")
m1<-ggradar(module_trend_df.avg_unpivoted.zNorm.Embryo, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("red"), fill.alpha = 0.5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5) + ggtitle("Embryo") + theme(plot.title=element_text(face="bold"))

m2<-ggradar(module_trend_df.avg_unpivoted.zNorm.Start, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("blue"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("St. Dclk1")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m3<-ggradar(module_trend_df.avg_unpivoted.zNorm.P0, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("green"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("P0-2D")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m4<-ggradar(module_trend_df.avg_unpivoted.zNorm.P3, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("yellow"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("P0-3D")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m5<-ggradar(module_trend_df.avg_unpivoted.zNorm.24Hour, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("purple"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"), axis.label.size = 6.5)+ ggtitle("24 Hour")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"))

m6<-ggradar(module_trend_df.avg_unpivoted.zNorm.FiveDay, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("orange"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("Five Day")+ theme(plot.title=element_text(face="bold"))+ theme(axis.title =element_text(face="bold"), axis.label.size = 6.5)
cowplot::plot_grid(m1, m2, m3, m4, m5, m6, ncol = 2, nrow = 3)
dev.off()

#####Redoing Double ScatterPlots
#####
png(file = "ATI_ATII_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, ATII_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange")) 
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_ATII_ATI_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, ATII_ATI_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p  + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_Basal_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_BASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_Ciliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATI_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()



png(file = "ATII_ATII_ATI_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, ATII_ATI_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p  + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_Basal_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_BASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_Ciliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()





png(file = "ATII_ATIBasal_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIBASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATICiliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIHillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATISecretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATITuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIAberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIBasal_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIBASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATICiliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIHillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATISecretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATITuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "ATII_ATIAberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_BASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Ciliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()



png(file = "Basal_BASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Ciliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()




png(file = "Basal_BASC_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Ciliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Basal_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()





png(file = "BASC_Ciliated_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "BASC_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "BASC_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "BASC_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "BASC_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()





png(file = "Ciliated_Hillock_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Ciliated_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Ciliated_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Ciliated_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()




png(file = "Hillock_Secretory_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Hillock_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Hillock_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Hillock_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Hillock_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Hillock_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()




png(file = "Secretory_Tuft_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Secretory_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()


png(file = "Secretory_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Secretory_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()



png(file = "Tuft_Aberrant_Basaloid_Scatter_ModScore.png", width=20, height=14, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Tuft_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))  + theme(legend.title=element_text(size=20)) + theme(legend.position = "inside", legend.position.inside =  c(.90, .85))
dev.off()

#####
#####Split 
###########
png(file = "ATI_ATII_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, ATII_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange")) 
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_ATII_ATI_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, ATII_ATI_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p  + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20)) + facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_Basal_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20)) + facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_BASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_Ciliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATI_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATI_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()



png(file = "ATII_ATII_ATI_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, ATII_ATI_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p  + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_Basal_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_BASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_Ciliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()





png(file = "ATII_ATIBasal_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIBASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATICiliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIHillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATISecretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATITuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20)) + facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIAberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIBasal_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Basal_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIBASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATICiliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIHillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATISecretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATITuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "ATII_ATIAberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(ATII_ATI_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_BASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Ciliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()



png(file = "Basal_BASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Ciliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()




png(file = "Basal_BASC_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, BASC_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Ciliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Basal_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Basal_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()





png(file = "BASC_Ciliated_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Ciliated_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "BASC_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "BASC_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "BASC_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "BASC_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(BASC_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()





png(file = "Ciliated_Hillock_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Hillock_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Ciliated_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Ciliated_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Ciliated_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Ciliated_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()




png(file = "Hillock_Secretory_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Hillock_Module_Values, Secretory_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Hillock_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Hillock_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Hillock_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Hillock_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()




png(file = "Secretory_Tuft_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Secretory_Module_Values, Tuft_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()


png(file = "Secretory_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Secretory_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()



png(file = "Tuft_Aberrant_Basaloid_Scatter_ModScore_Split.png", width=20, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_plot, aes(Tuft_Module_Values, Aberrant_Basaloid_Module_Values)) +
  geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
  scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange"))
p + theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm'))  + guides(colour = guide_legend(override.aes = list(size=10)))  + theme(legend.title=element_text(size=20))+ facet_wrap(~Condition_Names, ncol = 3, nrow = 2) + NoLegend() + theme(strip.text.x = element_text(size = 20, face="bold"))
dev.off()
##########










#####Feature Plots

allnewfeats <- c("Cdh2", "Cdkn2a", "Ptgs2", "Hmga2", "Itgb6", "Gpr87", "Lamb3", "Mmp7", "Ephb2", "Prss2", "Gdf15", "Pxdn", "Fn1", "Vim", "Ociad2", "Krt5", "Krt14", "Aqp3", "Col17a1", "Krt16", "Dsg3", "Dlk2", "Serpinb5", "S100a2", "Tns4", "Lgals7", "Itga2", "Itga6", "Itgb1", "Itgb4", "Ecm1", "Serpinb2", "Krt6a", "Krt13", "Igfbp3", "Muc4")
allnewfeats <- toupper(allnewfeats)
for(i in allnewfeats) {
  png(paste0(i, "_FeatPlot.png"), res = 300, units = "in", width=18, height=10, type = "cairo")
  p <- FeaturePlot(ipf.control.epi.2025.6.24, features = i, pt.size = 1, order = T, label = T, min.cutoff = 0 , max.cutoff = 50) 
  print(p)
  dev.off()
}


Basal_genes.revised.uppercase <- toupper(Basal_genes.revised)
for(i in Basal_genes.revised.uppercase) {
  png(paste0(i, "_FeatPlot.png"), res = 300, units = "in", width=18, height=10, type = "cairo")
  p <- FeaturePlot(ipf.control.epi.2025.6.24, features = i, pt.size = 1, order = T, label = T, min.cutoff = 0 , max.cutoff = 15) 
  print(p)
  dev.off()
}

Hillock_genes.revised.uppercase <- toupper(Hillock_genes.revised)
for(i in Hillock_genes.revised.uppercase) {
  png(paste0(i, "_FeatPlot.png"), res = 300, units = "in", width=18, height=10, type = "cairo")
  p <- FeaturePlot(ipf.control.epi.2025.6.24, features = i, pt.size = 1, order = T, label = T, min.cutoff = 0 , max.cutoff = 30) 
  print(p)
  dev.off()
}

png("S100A2_FeatPlot.png", res = 300, units = "in", width=18, height=10, type = "cairo")
FeaturePlot(ipf.control.epi.2025.6.24, features = "S100A2", pt.size = 1, order = T, label = T, min.cutoff = 0, max.cutoff = 100) 
dev.off()

png("Basal_FeatPlot.png", res = 300, units = "in", width=18, height=10, type = "cairo")
FeaturePlot(ipf.control.epi.2025.6.24, features = "Basal_Module1", pt.size = 1, order = T, label = T, min.cutoff = 0, max.cutoff = 6) 
dev.off()


png("AbBasal_FeatPlot.png", res = 300, units = "in", width=18, height=10, type = "cairo")
FeaturePlot(ipf.control.epi.2025.6.24, features = "AbBasal_Module1", pt.size = 1, order = T, label = T, min.cutoff = 0, max.cutoff = 30) 
dev.off()

png("Hillock_FeatPlot.png", res = 300, units = "in", width=18, height=10, type = "cairo")
FeaturePlot(ipf.control.epi.2025.6.24, features = "Hillock_Module1", pt.size = 1, order = T, label = T, min.cutoff = 0, max.cutoff = 15) 
dev.off()



png(file = "AbBasal_Module_Score_Box_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.AbBasal, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#FF6666", alpha=1)
p + theme(axis.text=element_text(size=15, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + labs(y = "Module Score Value", x = "Condition")
dev.off()

png(file = "Basal_Module_Score_Box_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Basal, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#38AECC", alpha=1)
p  + theme(axis.text=element_text(size=15, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + labs(y = "Module Score Value", x = "Condition")
dev.off()

png(file = "Hillock_Module_Score_Box_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Hillock, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#F5B700", alpha=1)
p + theme(axis.text=element_text(size=15, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + labs(y = "Module Score Value", x = "Condition")
dev.off()


plot.2 <-ggplot(data = module_trend_df.AbBasal, 
                aes(x = Condition_Names, 
                    y= mean, 
                    group = Module_Type)) +
  geom_line(aes(color=Module_Type), size = 1.5)+
  geom_point(aes(color=Module_Type)) +
  scale_color_manual(values = c("#FF6666"), labels = "Aberrant Basaloid Module Value") + 
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd, color = Module_Type), width=.2, size = 1.5) 


png(file = "AbBasal_Module_Score_Trend_ErrorBars.png", width=16, height=10, units = 'in',res=300, type = "cairo")
plot.2 + theme_bw() + labs(y = "Average Module Score", x = "Condition", color = "Module Type") + theme(axis.text=element_text(size=15, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + theme(legend.position = "top") +theme(legend.text = element_text(size=15), legend.title = element_text(size = 20))

dev.off()

plot.2 <-ggplot(data = module_trend_df.Basal, 
                aes(x = Condition_Names, 
                    y= mean, 
                    group = Module_Type)) +
  geom_line(aes(color=Module_Type), size = 1.5)+
  geom_point(aes(color=Module_Type)) +
  scale_color_manual(values = c("#38AECC"), labels = "Basal Module Value") + 
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd, color = Module_Type), width=.2, size = 1.5) 

png(file = "Basal_Module_Score_Trend_ErrorBars.png", width=16, height=10, units = 'in',res=300, type = "cairo")
plot.2 + theme_bw() + labs(y = "Average Module Score", x = "Condition", color = "Module Type")+ theme(axis.text=element_text(size=15, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + theme(legend.position = "top") +theme(legend.text = element_text(size=15), legend.title = element_text(size = 20))
dev.off()


plot.2 <-ggplot(data = module_trend_df.Hillock, 
                aes(x = Condition_Names, 
                    y= mean, 
                    group = Module_Type)) +
  geom_line(aes(color=Module_Type), size = 1.5)+
  geom_point(aes(color=Module_Type)) +
  scale_color_manual(values = c("#F5B700"), labels = "Hillock Module Value") + 
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd, color = Module_Type), width=.2, size = 1.5) 

png(file = "Hillock_Module_Score_Trend_ErrorBars.png", width=16, height=10, units = 'in',res=300, type = "cairo")
plot.2 + theme_bw() + labs(y = "Average Module Score", x = "Condition", color = "Module Type")+ theme(axis.text=element_text(size=15, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) + theme(legend.position = "top") +theme(legend.text = element_text(size=15), legend.title = element_text(size = 20))
dev.off()


fix.sc.basal <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-1, 1.5), oob = scales::squish)

png(file = "Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Basal_Module_Atlas <- FeaturePlot(testerfiles, features = "Basal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Basal_Module_Atlas.2 <- lapply(Basal_Module_Atlas, function (x) x + fix.sc.basal)
CombinePlots(Basal_Module_Atlas.2) + NoAxes() + ggtitle("Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")
dev.off()

fix.sc.hillock <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.5, 1), oob = scales::squish)

png(file = "Hillock.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Hillock_Module_Atlas <- FeaturePlot(testerfiles, features = "Hillock_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Hillock_Module_Atlas.2 <- lapply(Hillock_Module_Atlas, function (x) x + fix.sc.hillock)
CombinePlots(Hillock_Module_Atlas.2) + NoAxes() + ggtitle("Hillock Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")
dev.off()


fix.sc.ab_basaloid <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.25, 1), oob = scales::squish)


png(file = "Ab_Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
AbBasaloid_Module_Atlas <- FeaturePlot(testerfiles, features = "AbBasal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
AbBasaloid_Module_Atlas.2 <- lapply(AbBasaloid_Module_Atlas, function (x) x + fix.sc.ab_basaloid)
CombinePlots(AbBasaloid_Module_Atlas.2) + NoAxes() + ggtitle("Aberrant Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")
dev.off()


dat <- testerfiles
rownames(dat@assays$RNA@layers$dat) <- rownames(dat)

Idents(dat) <- dat$ConditionRearrangedNewName

to.plot <- dat@meta.data




png(file = 'Aberrant_Basaloid_Mod_VlnPlot.png', width=12, height=8, units = 'in',res=300, type = "cairo")
plot <- ggplot(to.plot, 
               aes(x=ConditionRearrangedNewName, 
                   y=AbBasal_Module1, fill = ConditionRearrangedNewName)) +
  geom_violin(aes(group = ConditionRearrangedNewName),linewidth = 0.1)+
  stat_summary(fun = "mean",
               geom = "point",
               color = "black",size = 0.75)+
  theme_classic()+ 
  theme(axis.text.x = element_text(angle = 35, vjust = 1, hjust=1, face = "bold", size = 10))+
  ylab('Normalized Expression')+ xlab('Condition') +
  ggtitle("Aberrant Basaloid Module Expression Across Conditions") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  theme(axis.title.x = element_text(size = 20, face = "bold")) +
  theme(axis.title.y = element_text(size = 20, face = "bold")) +
  theme(title = element_text(size = 20, face = "bold")) +
  theme(axis.text.y = element_text(size = 10, face = "bold"))

plot+ scale_fill_manual(values=c("red", "blue", "green", "yellow", "purple", "orange")) + NoLegend()
dev.off()

png(file = 'Basal_Mod_VlnPlot.png', width=12, height=8, units = 'in',res=300, type = "cairo")
plot <- ggplot(to.plot, 
               aes(x=ConditionRearrangedNewName, 
                   y=Basal_Module1, fill = ConditionRearrangedNewName)) +
  geom_violin(aes(group = ConditionRearrangedNewName),linewidth = 0.1)+
  stat_summary(fun = "mean",
               geom = "point",
               color = "black",size = 0.75)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 35, vjust = 1, hjust=1, face = "bold", size = 10))+
  ylab('Normalized Expression')+ xlab('Condition') +
  ggtitle("Basal Module Expression Across Conditions") +
  theme(plot.title = element_text(hjust = 0.5))+ 
  theme(axis.title.x = element_text(size = 20, face = "bold")) +
  theme(axis.title.y = element_text(size = 20, face = "bold"))+
  theme(title = element_text(size = 20, face = "bold")) +
  theme(axis.text.y = element_text(size = 10, face = "bold"))

plot + scale_fill_manual(values=c("red", "blue", "green", "yellow", "purple", "orange")) + NoLegend()
dev.off()


png(file = 'Hillock_Mod_VlnPlot.png', width=12, height=8, units = 'in',res=300, type = "cairo")
plot <- ggplot(to.plot, 
               aes(x=ConditionRearrangedNewName, 
                   y=Hillock_Module1, fill = ConditionRearrangedNewName)) +
  geom_violin(aes(group = ConditionRearrangedNewName),linewidth = 0.1)+
  stat_summary(fun = "mean",
               geom = "point",
               color = "black",size = 0.75)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 35, vjust = 1, hjust=1, face = "bold", size = 10))+
  ylab('Normalized Expression')+ xlab('Condition') +
  ggtitle("Hillock Module Expression Across Conditions") +
  theme(plot.title = element_text(hjust = 0.5)) + 
  theme(axis.title.x = element_text(size = 20, face = "bold")) +
  theme(axis.title.y = element_text(size = 20, face = "bold"))+
  theme(title = element_text(size = 20, face = "bold")) +
  theme(axis.text.y = element_text(size = 10, face = "bold"))

plot + scale_fill_manual(values=c("red", "blue", "green", "yellow", "purple", "orange")) + NoLegend()
dev.off()

condition_cols <- c("red", "blue", "yellow", "green", "purple", "orange")
png(file = "AbBasal_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.AbBasal, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
  geom_density(alpha = 0.5) + scale_fill_manual(values = condition_cols, name = "Condition") + labs(y = "Density", x = "Module Score Value")  + theme(axis.text=element_text(size=25, face = "bold"), axis.title=element_text(size=30,face="bold")) + theme(strip.text.x = element_text(size = 20, face="bold")) 

p +theme(legend.text = element_text(size=25), legend.title = element_text(size = 30))
dev.off()

png(file = "ATI_Module_Score_Density_Plot.png", width=18, height=12, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATI, aes(Module_Score_Value, fill = Condition_Names, colors = Condition_Names)) +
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


plot <- ggplot(to.plot, 
               aes(x=Condition, 
                   y="Areg")) +
  geom_violin(aes(group = Condition),linewidth = 0.1)+
  stat_summary(fun = "mean",
               geom = "point",
               color = "red",size = 0.75)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+
  ylab('Normalized Expression')+
  ggtitle(foi)
return(plot)

png(file = "Avg_Module_Radar_ZNorm_Plot.Condition.Split.Supplementary.png", width=18, height=12, units = 'in',res=300, type = "cairo")
m1<-ggradar(module_trend_df.avg_unpivoted.zNorm.Embryo, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("red"), fill.alpha = 0.5, group.line.width = 0.5, values.radar = c("-2", "0", "2")) + ggtitle("Embryo")
m2<-ggradar(module_trend_df.avg_unpivoted.zNorm.Start, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("blue"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("St. Dclk1")
m3<-ggradar(module_trend_df.avg_unpivoted.zNorm.P0, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("green"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("P0-2D")
m4<-ggradar(module_trend_df.avg_unpivoted.zNorm.P3, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("yellow"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("P0-3D")
m5<-ggradar(module_trend_df.avg_unpivoted.zNorm.24Hour, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("purple"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("24 Hour")
m6<-ggradar(module_trend_df.avg_unpivoted.zNorm.FiveDay, grid.min = -2, grid.max = 2, fill = T, group.point.size = 0, group.colours = c("orange"), fill.alpha = .5, group.line.width = 0.5, values.radar = c("-2", "0", "2"))+ ggtitle("Five Day")
cowplot::plot_grid(m1, m2, m3, m4, m5, m6, ncol = 3, nrow = 2)
dev.off()





png(file = 'Figure_8_Vln.LongwiseMeans.png', width=40, height=6, units = 'in',res=300, type = "cairo")
j1 <- VlnPlot(testerfiles, features = "Areg", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point",color = "red",size = 2) + NoLegend()
j2<-VlnPlot(testerfiles, features = "Ereg", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
geom = "point", color = "red",size = 2) + NoLegend()
j3<-VlnPlot(testerfiles, features = "Snai2", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point", color = "red",size = 2) + NoLegend()
j4<-VlnPlot(testerfiles, features = "Aqp5", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
 geom = "point", color = "red",size = 2) + NoLegend()
j5<-VlnPlot(testerfiles, features = "Pdpn", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
geom = "point", color = "red",size = 2) + NoLegend()
j6<-VlnPlot(testerfiles, features = "Tp63", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
geom = "point",  color = "red",size = 2) + NoLegend()
j7<-VlnPlot(testerfiles, features = "Snai2", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point","red",size = 2) + NoLegend()
j8<-VlnPlot(testerfiles, features = "Krt5", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
geom = "point",  color = "red",size = 2) + NoLegend()
j9<-VlnPlot(testerfiles, features = "Ptgs2", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point", color = "red",size = 2) + NoLegend()
cowplot::plot_grid (j1, j2, j3, j4, j5, j6, j7, j8, j9, nrow = 1, ncol = 9) 
dev.off()



png(file = 'Figure_8_Vln.Means.png', width=40, height=6, units = 'in',res=300, type = "cairo")
j1 <- VlnPlot(testerfiles, features = "Areg", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point",color = "red",size = 2) + NoLegend()
j2<-VlnPlot(testerfiles, features = "Ereg", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
                                                                                                   geom = "point", color = "red",size = 2) + NoLegend()
j3<-VlnPlot(testerfiles, features = "Snai2", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point", color = "red",size = 2) + NoLegend()
j4<-VlnPlot(testerfiles, features = "Aqp5", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
                                                                                                   geom = "point", color = "red",size = 2) + NoLegend()
j5<-VlnPlot(testerfiles, features = "Pdpn", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
                                                                                                   geom = "point", color = "red",size = 2) + NoLegend()
j6<-VlnPlot(testerfiles, features = "Tp63", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
                                                                                                   geom = "point",  color = "red",size = 2) + NoLegend()
j7<-VlnPlot(testerfiles, features = "Snai2", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point","red",size = 2) + NoLegend()
j8<-VlnPlot(testerfiles, features = "Krt5", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean",
                                                                                                   geom = "point",  color = "red",size = 2) + NoLegend()
j9<-VlnPlot(testerfiles, features = "Ptgs2", cols = c(rep("white", 6)), pt.size = 0) + stat_summary(fun = "mean", geom = "point", color = "red",size = 2) + NoLegend()
cowplot::plot_grid (j1, j2, j3, j4, j5, j6, j7, j8, j9, nrow = 1, ncol = 9) 
dev.off()


ATI <- ATI_Module_Values
ATII <- ATII_Module_Values
ATII_ATI <- ATII_ATI_Module_Values
Basal <- Basal_Module_Values
BASC <- BASC_Module_Values
Ciliated <- Ciliated_Module_Values
Hillock <- Hillock_Module_Values
Secretory <- Secretory_Module_Values
Tuft <-Tuft_Module_Values
AbBasal <-Aberrant_Basaloid_Module_Values
ref.numbers <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
raw_module_values <- list(ATI, ATII, ATII_ATI, Basal, BASC, Ciliated, Hillock, Secretory, Tuft, AbBasal)
raw_module_values_2 <- list(ATI, ATII, ATII_ATI, Basal, BASC, Ciliated, Hillock, Secretory, Tuft, AbBasal)
ref.names <- c("ATI", "ATII", "ATII_ATI", "Basal", "BASC", "Ciliated", "Hillock", "Secretory", "Tuft", "AbBasal")                   
for (i in ref.numbers) {
  for (j in ref.numbers){
    # if (i == j){ 
    # j = j+1
    # return
    #  }
    # else{
    x = unlist(raw_module_values[i])
    y =  unlist(raw_module_values_2[j])
    result <- cor(x, y, method = "spearman")
    assign(paste0(ref.names[i], "plus", ref.names[j], "SpearmanValue"), result)
  }
}
# }
save.image("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.5.9/Spearman_Correlation_Module_Score_Data.2025.5.9.RData")

####matrix shape will be this:
#          AbBasal ATI ATII ATII_ATI Basal BASC Ciliated Hillock Secretory Tuft
# AbBasal
# 
# ATI
# 
# ATII
# 
# ATII_ATI
# 
# Basal
# 
# BASC
# 
# Ciliated
# 
# Hillock
# 
# Secretory
# 
# Tuft
matrix.row.1 <- c(AbBasalplusAbBasalSpearmanValue, AbBasalplusATISpearmanValue, AbBasalplusATIISpearmanValue, AbBasalplusATII_ATISpearmanValue,AbBasalplusBasalSpearmanValue, AbBasalplusBASCSpearmanValue, AbBasalplusCiliatedSpearmanValue, AbBasalplusHillockSpearmanValue, AbBasalplusSecretorySpearmanValue, AbBasalplusTuftSpearmanValue)

matrix.row.2 <- c(ATIplusAbBasalSpearmanValue, ATIplusATISpearmanValue, ATIplusATIISpearmanValue, ATIplusATII_ATISpearmanValue, ATIplusBasalSpearmanValue, ATIplusBASCSpearmanValue, ATIplusCiliatedSpearmanValue, ATIplusHillockSpearmanValue, ATIplusSecretorySpearmanValue, ATIplusTuftSpearmanValue)

matrix.row.3 <- c(ATIIplusAbBasalSpearmanValue, ATIIplusATISpearmanValue, ATIIplusATIISpearmanValue, ATIIplusATII_ATISpearmanValue, ATIIplusBasalSpearmanValue, ATIIplusBASCSpearmanValue, ATIIplusCiliatedSpearmanValue, ATIIplusHillockSpearmanValue, ATIIplusSecretorySpearmanValue, ATIIplusTuftSpearmanValue)

matrix.row.4 <- c(ATII_ATIplusAbBasalSpearmanValue, ATII_ATIplusATISpearmanValue, ATII_ATIplusATIISpearmanValue, ATII_ATIplusATII_ATISpearmanValue, ATII_ATIplusBasalSpearmanValue, ATII_ATIplusBASCSpearmanValue, ATII_ATIplusCiliatedSpearmanValue, ATII_ATIplusHillockSpearmanValue, ATII_ATIplusSecretorySpearmanValue, ATII_ATIplusTuftSpearmanValue)

matrix.row.5 <- c(BasalplusAbBasalSpearmanValue, BasalplusATISpearmanValue, BasalplusATIISpearmanValue, BasalplusATII_ATISpearmanValue, BasalplusBasalSpearmanValue, BasalplusBASCSpearmanValue, BasalplusCiliatedSpearmanValue, BasalplusHillockSpearmanValue, BasalplusSecretorySpearmanValue, BasalplusTuftSpearmanValue)

matrix.row.6 <- c(BASCplusAbBasalSpearmanValue, BASCplusATISpearmanValue, BASCplusATIISpearmanValue, BASCplusATII_ATISpearmanValue, BASCplusBasalSpearmanValue, BASCplusBASCSpearmanValue, BASCplusCiliatedSpearmanValue, BASCplusHillockSpearmanValue, BASCplusSecretorySpearmanValue, BASCplusTuftSpearmanValue)

matrix.row.7 <- c(CiliatedplusAbBasalSpearmanValue, CiliatedplusATISpearmanValue, CiliatedplusATIISpearmanValue, CiliatedplusATII_ATISpearmanValue, CiliatedplusBasalSpearmanValue, CiliatedplusBASCSpearmanValue, CiliatedplusCiliatedSpearmanValue, CiliatedplusHillockSpearmanValue, CiliatedplusSecretorySpearmanValue, CiliatedplusTuftSpearmanValue)

matrix.row.8 <- c(HillockplusAbBasalSpearmanValue, HillockplusATISpearmanValue, HillockplusATIISpearmanValue, HillockplusATII_ATISpearmanValue, HillockplusBasalSpearmanValue, HillockplusBASCSpearmanValue, HillockplusCiliatedSpearmanValue, HillockplusHillockSpearmanValue, HillockplusSecretorySpearmanValue, HillockplusTuftSpearmanValue)

matrix.row.9 <- c(SecretoryplusAbBasalSpearmanValue, SecretoryplusATISpearmanValue, SecretoryplusATIISpearmanValue, SecretoryplusATII_ATISpearmanValue, SecretoryplusBasalSpearmanValue, SecretoryplusBASCSpearmanValue, SecretoryplusCiliatedSpearmanValue, SecretoryplusHillockSpearmanValue, SecretoryplusSecretorySpearmanValue, SecretoryplusTuftSpearmanValue)

matrix.row.10 <- c(TuftplusAbBasalSpearmanValue, TuftplusATISpearmanValue, TuftplusATIISpearmanValue, TuftplusATII_ATISpearmanValue, TuftplusBasalSpearmanValue, TuftplusBASCSpearmanValue, TuftplusCiliatedSpearmanValue, TuftplusHillockSpearmanValue, TuftplusSecretorySpearmanValue, TuftplusTuftSpearmanValue)


module.correl.matrix = matrix(
  
  # Taking sequence of elements  
  c(matrix.row.1, matrix.row.2, matrix.row.3, matrix.row.4, matrix.row.5, matrix.row.6, matrix.row.7, matrix.row.8, matrix.row.9, matrix.row.10), 
  
  # No of rows
  nrow = 10,   
  
  # No of columns
  ncol = 10,         
  
  # By default matrices are in column-wise order
  # So this parameter decides how to arrange the matrix
  byrow = TRUE          
)

rownames(module.correl.matrix) = c("AbBasal", "ATI", "ATII", "ATII_ATI", "Basal", "BASC", "Ciliated", "Hillock", "Secretory", "Tuft")

# Naming columns
colnames(module.correl.matrix) = c("AbBasal", "ATI", "ATII", "ATII_ATI", "Basal", "BASC", "Ciliated", "Hillock", "Secretory", "Tuft")


module_correl_df <- as.data.frame(module.correl.matrix)
module_correl_df<- signif(module_correl_df, 3)

gridExtra::grid.table(module_correl_df)
myTable <- tableGrob(module_correl_df, rows = NULL)

myTable <- tableGrob(
  module_correl_df, 
  theme = ttheme_default(core = list(bg_params = list(fill = "grey99")), base_size = 10)
  
)


module_correl_df

list_seriation_methods('dist')

dist2order = function(corr, method, ...) {
  d_corr = as.dist(1 - corr)
  s = seriate(d_corr, method = method, ...)
  i = get_order(s)
  return(i)
}

i = dist2order(module.correl.matrix, 'OLO')
corrplot(module.correl.matrix[i, i])

module.correl.matrix
i = dist2order(module.correl.matrix, 'OLO_average')
corrplot(module.correl.matrix[i, i])


png(file = 'Module_Score_Correlation_Matrix.OLO.png', width=8.5, height=8.5, units = 'in',res=300, type = "cairo")
i = dist2order(module.correl.matrix, 'OLO')
corrplot(module.correl.matrix[i, i], method = "circle")
dev.off()

png(file = 'Module_Score_Correlation_Matrix.OLO.avg.png', width=8.5, height=8.5, units = 'in',res=300, type = "cairo")
i = dist2order(module.correl.matrix, 'OLO_average')
corrplot(module.correl.matrix[i, i], method = "circle")
dev.off()


explanation.row10 <-head(Aberrant_Basaloid_Module_Values, n = 5L)
explanation.row1 <- head(ATI_Module_Values, n = 5L)
explanation.row2 <- head(ATII_Module_Values, n = 5L)
explanation.row3 <- head(ATII_ATI_Module_Values, n = 5L)
explanation.row4 <- head(Basal_Module_Values, n = 5L)
explanation.row5 <- head(BASC_Module_Values, n = 5L)
explanation.row6 <- head(Ciliated_Module_Values, n = 5L)
explanation.row7 <- head(Hillock_Module_Values, n = 5L)
explanation.row8 <- head(Secretory_Module_Values, n = 5L)
explanation.row9 <-head(Tuft_Module_Values, n = 5L)

module.correl.matrix.v2 = matrix(
  
  # Taking sequence of elements  
  c(explanation.row10, explanation.row1, explanation.row2, explanation.row3, explanation.row4, explanation.row5, explanation.row6, explanation.row7, explanation.row8, explanation.row9), 
  
  # No of rows
  nrow = 10,   
  
  # No of columns
  ncol = 5,         
  
  # By default matrices are in column-wise order
  # So this parameter decides how to arrange the matrix
)
rownames(module.correl.matrix.v2) = c("AbBasal", "ATI", "ATII", "ATII_ATI", "Basal", "BASC", "Ciliated", "Hillock", "Secretory", "Tuft")

# Naming columns

print(module.correl.matrix.v2)

myTable.2 <- tableGrob(
  module.correl.matrix.v2, 
  theme = ttheme_default(core = list(bg_params = list(fill = "grey90")), base_size = 10)
  
)
grid.draw(myTable.2)

title <- textGrob("Sample of Module Score Values Pre-Spearman Correlation Test", gp = gpar(fontsize = 20))
padding <- unit(2,"line")
myTable.2 <- gtable_add_rows(
  myTable.2, heights = grobHeight(title) + padding, pos = 0
)
myTable.2 <- gtable_add_grob(
  myTable.2, list(title),
  t = 1, l = 2, r = ncol(myTable.2)
)
grid.newpage()
grid.draw(myTable.2)




png(file = "PreCorrelValues.png", width=10, height=5, units = 'in',res=300, type = "cairo")
grid.draw(myTable.2) 
dev.off()







HK_tissue_engineering_epithelial_merged_data.2025.6.26 <- testerfiles
save(HK_tissue_engineering_epithelial_merged_data.2025.6.26, file = "HK_tissue_engineering_epithelial_merged_data.2025.6.26.Robj")
