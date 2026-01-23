ATI_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$ATI_Module1
ATII_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$ATII_Module1
ATII_ATI_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$ATII_ATI_Module1
Basal_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$Basal_Module1
BASC_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$BASC_Module1
Ciliated_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$Ciliated_Module1
Hillock_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$Hillock_Module1
Secretory_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$Secretory_Module1
Tuft_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$Tuft_Module1
Aberrant_Basaloid_Module_Values <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$Aberrant_Basaloid_Module1

Condition_Names <- HK_tissue_engineering_epithelial_merged.dataset.2025.5.5@meta.data$ConditionRearrangedNewName

module_trend_plot <- tibble(ATI_Module_Values, ATII_Module_Values, 
                            ATII_ATI_Module_Values, Basal_Module_Values, 
                            BASC_Module_Values, Ciliated_Module_Values,
                            Hillock_Module_Values, Secretory_Module_Values, 
                            Tuft_Module_Values, Aberrant_Basaloid_Module_Values, Condition_Names)
module_trend_plot.2 <- pivot_longer(module_trend_plot, 
                                    cols = c("ATI_Module_Values", 
                                             "ATII_Module_Values", 
                                             "ATII_ATI_Module_Values", 
                                             "Basal_Module_Values", 
                                             "BASC_Module_Values", 
                                             "Ciliated_Module_Values",
                                             "Hillock_Module_Values", 
                                             "Secretory_Module_Values", 
                                             "Tuft_Module_Values",
                                             "Aberrant_Basaloid_Module_Values"), 
                                    
                                    names_to = "Module_Type", 
                                    
                                    values_to = "Module_Score_Value"
)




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