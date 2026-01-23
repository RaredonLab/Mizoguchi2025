load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.4.16/merged.obj.Embryo.Integ.updated.2025.4.16.Robj")
load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.28/merged.obj.24Hr.Integ.updated.2025.3.28.Robj")
load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.28/merged.obj.FiveDay.Integ.updated.2025.3.28.Robj")
load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.27/merged.obj.P0.Integ.2025.3.27.updated.Robj")
load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.3.27/merged.obj.P3.Integ.2025.3.27.updated.Robj")
load("/gpfs/gibbs/project/kaminski/hk738/Storage/Satoshi_Data/BASC_Analysis/BASC_Combined/2025.4.9/merged.obj.St.Dclk1.Integ.annotations.updated.2025.4.10.Robj")


merged.obj.St.Dclk1.Integ$AnnotationOrdered <- factor(merged.obj.St.Dclk1.Integ$new.annotations.2025.4.10, levels = c("Goblet", "Tuft", "ATI", "Secretory", "Ciliated", "ATII", "Basal", "Cell_Cycle"))

merged.obj.P0.Integ$AnnotationOrdered <- factor(merged.obj.P0.Integ$prelim.annotations.2025.3.26, levels = c("AT1_Like","Secretory", "Ciliated", "Cycling_Epithelial", "Cycling_Basal", "Basal_Like",  "Hillock_Basal"))

merged.obj.P3.Integ$AnnotationOrdered <- factor(merged.obj.P3.Integ$prelim.annotations.2025.3.26, levels = c("AT1_Like", "Cycling_Epithelial", "Cycling_Basal", "Basal_Like", "Secretory",  "Hillock_Basal"))

merged.obj.24Hr.Integ$AnnotationOrdered <- factor(merged.obj.24Hr.Integ$prelim.annotations.2025.3.28, levels = c("AT1_Like", "Secretory",  "Hillock_Like", "Basal_Like", "Cycling_Basal"))

merged.obj.FiveDay.Integ$AnnotationOrdered <- factor(merged.obj.FiveDay.Integ$annotations.updated.2025.3.28, levels = c("Transitional", "Cycling_Epithelial",  "Hillock_Like"))

png(file = "Integrated_EmbryoUMAP_2025.5.9.png", width=16, height=12, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.Embryo.Integ, group.by = "annotations.2025.4.16", reduction = "umap.test", cols = c("#ECA72C", "#FF47DA", "#40F99B", "#462255", "#8DE4FF" ), pt.size = 2.5) + ggtitle("UMAP of Integrated Embryogenesis Population") + NoAxes() + theme(legend.text = element_text(size=25), legend.key.size = unit(1, 'cm')) + guides(colour = guide_legend(override.aes = list(size=10))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

png(file = "Integrated_StartingUMAP_2025.5.9.png", width=16, height=12, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.St.Dclk1.Integ, group.by = "AnnotationOrdered", reduction = "umap.test", cols = c("#ECA72C", "#FF47DA", "#40F99B", "#462255", "#8DE4FF", "#FFA69E","#BAFF29",  "#8D0801"), pt.size = 2) + ggtitle("UMAP of Integrated St. Dclk1 Population") + NoAxes() + theme(legend.text = element_text(size=25), legend.key.size = unit(1, 'cm')) + guides(colour = guide_legend(override.aes = list(size=10))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

png(file = "Integrated_P0_UMAP_2025.5.9.png", width=16, height=12, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.P0.Integ, group.by = "AnnotationOrdered", reduction = "umap.test.2", cols = c("#ECA72C", "#FF47DA", "#40F99B", "#462255", "#8DE4FF", "#FFA69E", "#BAFF29"), pt.size = 2) + ggtitle("UMAP of Integrated P0-2D Population") + NoAxes() + theme(legend.text = element_text(size=25), legend.key.size = unit(1, 'cm')) + guides(colour = guide_legend(override.aes = list(size=10))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

png(file = "Integrated_P3_UMAP_2025.5.9.png", width=16, height=12, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.P3.Integ, group.by = "AnnotationOrdered", reduction = "umap.test", cols = c("#ECA72C", "#FF47DA", "#40F99B", "#462255", "#8DE4FF", "#FFA69E", "#BAFF29"), pt.size = 2) + ggtitle("UMAP of Integrated P3-2D Population") + NoAxes() + theme(legend.text = element_text(size=25), legend.key.size = unit(1, 'cm')) + guides(colour = guide_legend(override.aes = list(size=10))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

png(file = "Integrated_24Hr_UMAP_2025.5.9.png", width=16, height=12, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.24Hr.Integ, group.by = "prelim.annotations.2025.3.28", reduction = "umap.test", cols = c("#ECA72C", "#FF47DA", "#40F99B", "#462255", "#8DE4FF", "#FFA69E", "#BAFF29"), pt.size = 2) + ggtitle("UMAP of Integrated 24-Hour Population") + NoAxes() + theme(legend.text = element_text(size=25), legend.key.size = unit(1, 'cm')) + guides(colour = guide_legend(override.aes = list(size=10))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

png(file = "Integrated_FiveDay_UMAP_2025.5.9.png", width=16, height=12, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.FiveDay.Integ, group.by = "annotations.updated.2025.3.28", reduction = "umap.test", cols = c("#ECA72C", "#FF47DA", "#40F99B"), pt.size = 2) + ggtitle("UMAP of Integrated Five-Day Population") + NoAxes() + theme(legend.text = element_text(size=25), legend.key.size = unit(1, 'cm')) + guides(colour = guide_legend(override.aes = list(size=10))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()


png(file = 'Figure3.UMAP.Embryo.Split.png', width=15, height=5, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.Embryo.Integ, split.by = "Sample", cols = c("#ECA72C",  "#FF47DA",  "#40F99B",  "#462255",  "#8DE4FF",  "#FFA69E",  "#BAFF29",  "#8D0801"),reduction = "umap.test", pt.size = 2.5) + NoAxes() + ggtitle("Embryogenesis UMAP Split By Sample") + theme(plot.title = element_text(hjust = 0.5))  + theme(legend.text = element_text(size=15), legend.key.size = unit(.5, 'cm')) + guides(colour = guide_legend(override.aes = list(size=5))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

png(file = 'Figure3.UMAP.Starting.Split.png', width=15, height=5, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.St.Dclk1.Integ, split.by = "Sample", cols = c("#ECA72C",  "#FF47DA",  "#40F99B",  "#462255",  "#8DE4FF",  "#FFA69E",  "#BAFF29",  "#8D0801"),reduction = "umap.test", pt.size = 1.5) + NoAxes() + ggtitle("St. Dclk1 UMAP Split By Sample") + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.text = element_text(size=15), legend.key.size = unit(.5, 'cm')) + guides(colour = guide_legend(override.aes = list(size=5))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()


png(file = 'Figure3.UMAP.P0.Split.png', width=15, height=5, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.P0.Integ, group.by= "AnnotationOrdered", split.by = "Sample", cols = c("#ECA72C",  "#FF47DA",  "#40F99B",  "#462255",  "#8DE4FF",  "#FFA69E",  "#BAFF29",  "#8D0801"),reduction = "umap.test.2", pt.size = 1) + NoAxes() + ggtitle("P0 UMAP Split By Sample") + theme(plot.title = element_text(hjust = 0.5))  + theme(legend.text = element_text(size=15), legend.key.size = unit(.5, 'cm')) + guides(colour = guide_legend(override.aes = list(size=5))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()


png(file = 'Figure3.UMAP.P3.Split.png', width=15, height=5, units = 'in',res=300, type = "cairo")
DimPlot(merged.obj.P3.Integ, group.by= "AnnotationOrdered", split.by = "Sample", cols = c("#ECA72C",  "#FF47DA",  "#40F99B",  "#462255",  "#8DE4FF",  "#FFA69E",  "#BAFF29",  "#8D0801"), reduction = "umap.test", pt.size = 1) + NoAxes() + ggtitle("P3 UMAP Split By Sample") + theme(plot.title = element_text(hjust = 0.5)) + theme(legend.text = element_text(size=15), legend.key.size = unit(.5, 'cm')) + guides(colour = guide_legend(override.aes = list(size=5))) + theme(plot.title = element_text(size = 20, face = "bold"))
dev.off()

merged.obj.P3.Integ$CellType