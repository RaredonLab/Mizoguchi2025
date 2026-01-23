fix.sc.basal <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-1, 2), oob = scales::squish)

Idents(HK_tissue_engineering_epithelial_merged.dataset.2025.4.28) <-
HK_tissue_engineering_epithelial_merged.dataset.2025.4.28$Condition
png(file = "AbBasal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Basal_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.4.28, features = "Basal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE)
Basal_Module_Atlas.2 <- lapply(Basal_Module_Atlas, function (x) x + fix.sc.basal)
CombinePlots(Basal_Module_Atlas.2)
dev.off()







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



module_trend_plot

module_trend_df$Condition_Names <- factor(module_trend_df$Condition_Names, levels=c("Embryogenesis", "St. Dclk1", "P0-2D", "P3-2D", "Engineered-24Hr", "Engineered-FiveDay"))


#####Scatter Plot
#####
png(file = "AbBasal_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.AbBasal, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "ATI_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATI, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "ATII_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATII, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "ATII_ATI_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATII_ATI, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "Basal_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Basal, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()


png(file = "BASC_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.BASC, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "Ciliated_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Ciliated, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "Hillock_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Hillock, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "Secretory_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Secretory, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()

png(file = "Tuft_Module_Score_Scatter_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Tuft, aes(Condition_Names, Module_Score_Value)) +
  geom_point() + geom_smooth(method = "lm")
p + geom_smooth(method = "lm")
dev.off()


######


#####Box Plot
######
png(file = "AbBasal_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.AbBasal, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#FF6666", alpha=1)
p
dev.off()

png(file = "ATI_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATI, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#987284", alpha= 1)
p 
dev.off()

png(file = "ATII_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATII, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#156064", alpha=1)
p
dev.off()

png(file = "ATII_ATI_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATII_ATI, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="pink", alpha=1)
p
dev.off()

png(file = "Basal_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Basal, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#38AECC", alpha=1)
p 
dev.off()

png(file = "BASC_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.BASC, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#D741A7", alpha=1)
p 
dev.off()


png(file = "Ciliated_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Ciliated, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#A3E51F", alpha=1)
p 
dev.off()

png(file = "Hillock_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Hillock, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#F5B700", alpha=1)
p
dev.off()

png(file = "Tuft_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Tuft, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="#6DECAF", alpha=1)
p 
dev.off()

png(file = "Secretory_Module_Score_Box_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Secretory, aes(Condition_Names, Module_Score_Value)) +
  geom_boxplot(fill="yellow2", alpha=1)
p 
dev.off()
#######Density Plot

png(file = "AbBasal_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.AbBasal, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
geom_density(alpha = 0.1) 
p
dev.off()

png(file = "ATI_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATI, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()

png(file = "ATII_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATII, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()

png(file = "ATII_ATI_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.ATII_ATI, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()

png(file = "Basal_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Basal, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()

png(file = "BASC_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.BASC, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()


png(file = "Ciliated_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Ciliated, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()

png(file = "Hillock_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Hillock, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()

png(file = "Tuft_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Tuft, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()


png(file = "Secretory_Module_Score_Density_Plot.png", width=16, height=10, units = 'in',res=300, type = "cairo")
p <- ggplot(module_trend_point_df.Secretory, aes(Module_Score_Value, fill = Condition_Names, color = Condition_Names)) +
  geom_density(alpha = 0.1) 
p
dev.off()