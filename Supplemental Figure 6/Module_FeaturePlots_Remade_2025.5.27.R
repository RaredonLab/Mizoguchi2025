setwd("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.5.27/")

fix.sc.basal <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-1, 2), oob = scales::squish)

png(file = "Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Basal_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "Basal_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Basal_Module_Atlas.2 <- lapply(Basal_Module_Atlas, function (x) x + fix.sc.basal)
CombinePlots(Basal_Module_Atlas.2) + NoAxes() + ggtitle("Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()

fix.sc.hillock <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.5, 2), oob = scales::squish)

png(file = "Hillock.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Hillock_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "Hillock_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Hillock_Module_Atlas.2 <- lapply(Hillock_Module_Atlas, function (x) x + fix.sc.hillock)
CombinePlots(Hillock_Module_Atlas.2) + NoAxes() + ggtitle("Hillock Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()

fix.sc.at2 <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.5, 2), oob = scales::squish)

png(file = "AT2.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
AT2_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "ATII_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
AT2_Module_Atlas.2 <- lapply(AT2_Module_Atlas, function (x) x + fix.sc.at2)
CombinePlots(AT2_Module_Atlas.2) + NoAxes() + ggtitle("ATII Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold")+ theme(title = element_text(size = 25))
dev.off()

fix.sc.at1 <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-.25, .75), oob = scales::squish)

png(file = "ATI.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
ATI_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "ATI_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
ATI_Module_Atlas.2 <- lapply(ATI_Module_Atlas, function (x) x + fix.sc.at1)
CombinePlots(ATI_Module_Atlas.2) + NoAxes() + ggtitle("ATI Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()


fix.sc.secretory <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.5, 2), oob = scales::squish)

png(file = "Secretory.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Secretory_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "Secretory_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Secretory_Module_Atlas.2 <- lapply(Secretory_Module_Atlas, function (x) x + fix.sc.secretory)
CombinePlots(Secretory_Module_Atlas.2) + NoAxes() + ggtitle("Secretory Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()


fix.sc.ciliated <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-.25, 1), oob = scales::squish)

png(file = "Ciliated.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Ciliated_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "Ciliated_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Ciliated_Module_Atlas.2 <- lapply(Ciliated_Module_Atlas, function (x) x + fix.sc.ciliated)
CombinePlots(Ciliated_Module_Atlas.2) + NoAxes() + ggtitle("Ciliated Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()


fix.sc.tuft <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-.25, .75), oob = scales::squish)

png(file = "Tuft.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
Tuft_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "Tuft_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
Tuft_Module_Atlas.2 <- lapply(Tuft_Module_Atlas, function (x) x + fix.sc.tuft)
CombinePlots(Tuft_Module_Atlas.2) + NoAxes() + ggtitle("Tuft Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()


fix.sc.basc <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.25, 0.75), oob = scales::squish)

png(file = "BASC.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
BASC_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "BASC_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
BASC_Module_Atlas.2 <- lapply(BASC_Module_Atlas, function (x) x + fix.sc.basc)
CombinePlots(BASC_Module_Atlas.2) + NoAxes() + ggtitle("BASC Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()


fix.sc.at2_at1 <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-.25, 1), oob = scales::squish)

png(file = "ATII_ATI_ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
ATII_ATI_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "ATII_ATI_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
ATII_ATI_Module_Atlas.2 <- lapply(ATII_ATI_Module_Atlas, function (x) x + fix.sc.at2_at1)
CombinePlots(ATII_ATI_Module_Atlas.2) + NoAxes() + ggtitle("ATII-ATI Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()

fix.sc.ab_basaloid <- scale_color_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")),  limits = c(-0.25, 0.5), oob = scales::squish)


png(file = "Ab_Basal.ModuleScore.Merged_Epithelium.UniversalScale.png", width=18, height=12, units = 'in',res=300, type = "cairo")
AbBasaloid_Module_Atlas <- FeaturePlot(HK_tissue_engineering_epithelial_merged.dataset.2025.5.5, features = "Aberrant_Basaloid_Module1", pt.size = 1.5, order = T, label = T, repel = T, combine = FALSE, label.size = 8.5)
AbBasaloid_Module_Atlas.2 <- lapply(AbBasaloid_Module_Atlas, function (x) x + fix.sc.ab_basaloid)
CombinePlots(AbBasaloid_Module_Atlas.2) + NoAxes() + ggtitle("Aberrant Basal Module Score Feature Plot") + theme(legend.key.size = unit(1, 'cm')) + theme(legend.text = element_text(size=15), theme = "bold") + theme(title = element_text(size = 25))
dev.off()
