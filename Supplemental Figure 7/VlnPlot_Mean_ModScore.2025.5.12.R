dat <- HK_tissue_engineering_epithelial_merged.dataset.2025.4.28
rownames(dat@assays$RNA@layers$dat) <- rownames(dat)
foi <- 'Vegfa'

Idents(dat) <- dat$Condition
dat <- RenameIdents(dat,
                    "Embryogenesis"  = "Embryo",
                    "Engineered-24Hr" = "24 Hour",
                    "Engineered-FiveDay" = "Five Day"
                    )
dat$ConditionRenamed <- Idents(dat)

  to.plot <- dat@meta.data

  to.plot$ConditionRenamed <- factor(to.plot$ConditionRenamed,
                              levels = c('Embryo','St. Dclk1','P0-2D','P3-2D','24 Hour','Five Day'))
 
png(file = 'Aberrant_Basaloid_Mod_VlnPlot.png', width=12, height=10, units = 'in',res=300, type = "cairo")
  plot <- ggplot(to.plot, 
                 aes(x=ConditionRenamed, 
                     y=Aberrant_Basaloid_Module1)) +
    geom_violin(aes(group = ConditionRenamed),linewidth = 0.1)+
    stat_summary(fun = "mean",
                 geom = "point",
                 color = "red",size = 0.75)+
    theme_classic()+
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+
    ylab('Normalized Expression')+ xlab('Condition') +
    ggtitle("Aberrant Basaloid Module Expression Across Conditions") +
    theme(plot.title = element_text(hjust = 0.5))

  plot
dev.off()

png(file = 'Basal_Mod_VlnPlot.png', width=12, height=10, units = 'in',res=300, type = "cairo")
plot <- ggplot(to.plot, 
               aes(x=ConditionRenamed, 
                   y=Basal_Module1)) +
  geom_violin(aes(group = ConditionRenamed),linewidth = 0.1)+
  stat_summary(fun = "mean",
               geom = "point",
               color = "red",size = 0.75)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+
  ylab('Normalized Expression')+ xlab('Condition') +
  ggtitle("Basal Module Expression Across Conditions") +
  theme(plot.title = element_text(hjust = 0.5))

plot
dev.off()


png(file = 'ATI_Mod_VlnPlot.png', width=12, height=10, units = 'in',res=300, type = "cairo")
plot <- ggplot(to.plot, 
               aes(x=ConditionRenamed, 
                   y=ATI_Module1)) +
  geom_violin(aes(group = ConditionRenamed),linewidth = 0.1)+
  stat_summary(fun = "mean",
               geom = "point",
               color = "red",size = 0.75)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+
  ylab('Normalized Expression')+ xlab('Condition') +
  ggtitle("ATI Module Expression Across Conditions") +
  theme(plot.title = element_text(hjust = 0.5))

plot
dev.off()
