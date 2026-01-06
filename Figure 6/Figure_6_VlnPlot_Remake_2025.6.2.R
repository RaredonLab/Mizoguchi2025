
# Violin plots for Figure 8

png(file = 'Figure_8_Vln.png', width=10, height=24, units = 'in',res=300, type = "cairo")
Idents(downsampled) <- downsampled$ConditionRearrangedNewName
j1 <- VlnPlot(downsampled, features = "Areg", cols = color.schema) + NoLegend() 
j2<-VlnPlot(downsampled, features = "Ereg", cols = color.schema)+ NoLegend() 
j3<-VlnPlot(downsampled, features = "Snai2", cols = color.schema)+ NoLegend()
j4<-VlnPlot(downsampled, features = "Aqp5", cols = color.schema)+ NoLegend()
j5<-VlnPlot(downsampled, features = "Pdpn", cols = color.schema)+ NoLegend()
j6<-VlnPlot(downsampled, features = "Tp63", cols = color.schema)+ NoLegend()
j7<-VlnPlot(downsampled, features = "Snai2", cols = color.schema)+ NoLegend()
j8<-VlnPlot(downsampled, features = "Krt5", cols = color.schema)+ NoLegend()
j9<-VlnPlot(downsampled, features = "Ptgs2", cols = color.schema) + NoLegend()
cowplot::plot_grid (j1, j2, j3, j4, j5, j6, j7, j8, j9, nrow = 5, ncol = 2) 
dev.off()

png(file = 'Figure_8_Vln.Longwise.png', width=40, height=6, units = 'in',res=300, type = "cairo")
Idents(downsampled) <- downsampled$ConditionRearrangedNewName
j1 <- VlnPlot(downsampled, features = "Areg", cols = color.schema) + NoLegend() 
j2<-VlnPlot(downsampled, features = "Ereg", cols = color.schema)+ NoLegend() 
j3<-VlnPlot(downsampled, features = "Snai2", cols = color.schema)+ NoLegend()
j4<-VlnPlot(downsampled, features = "Aqp5", cols = color.schema)+ NoLegend()
j5<-VlnPlot(downsampled, features = "Pdpn", cols = color.schema)+ NoLegend()
j6<-VlnPlot(downsampled, features = "Tp63", cols = color.schema)+ NoLegend()
j7<-VlnPlot(downsampled, features = "Snai2", cols = color.schema)+ NoLegend()
j8<-VlnPlot(downsampled, features = "Krt5", cols = color.schema)+ NoLegend()
j9<-VlnPlot(downsampled, features = "Ptgs2", cols = color.schema) + NoLegend()
cowplot::plot_grid (j1, j2, j3, j4, j5, j6, j7, j8, j9, nrow = 1, ncol = 9) 
dev.off()
