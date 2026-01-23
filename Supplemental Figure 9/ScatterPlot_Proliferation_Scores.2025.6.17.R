

ATI_Module_Values <- prolscore.df@meta.data$ATI_Module1
ATII_Module_Values <- prolscore.df@meta.data$ATII_Module1
ATII_ATI_Module_Values <- prolscore.df@meta.data$ATII_ATI_Module1
Basal_Module_Values <- prolscore.df@meta.data$Basal_Module1
BASC_Module_Values <- prolscore.df@meta.data$BASC_Module1
Ciliated_Module_Values <- prolscore.df@meta.data$Ciliated_Module1
Hillock_Module_Values <- prolscore.df@meta.data$Hillock_Module1
Secretory_Module_Values <- prolscore.df@meta.data$Secretory_Module1
Tuft_Module_Values <- prolscore.df@meta.data$Tuft_Module1
Aberrant_Basaloid_Module_Values <- prolscore.df@meta.data$Aberrant_Basaloid_Module1
S.Score_Values <-prolscore.df@meta.data$S.Score
G2M.Score_Values <-prolscore.df@meta.data$G2M.Score

Condition_Names <- prolscore.df@meta.data$ConditionRearrangedNewName

module_trend_plot <- tibble(ATI_Module_Values, ATII_Module_Values, 
                            ATII_ATI_Module_Values, Basal_Module_Values, 
                            BASC_Module_Values, Ciliated_Module_Values,
                            Hillock_Module_Values, Secretory_Module_Values, 
                            Tuft_Module_Values, Aberrant_Basaloid_Module_Values, 
                            S.Score_Values, G2M.Score_Values, Condition_Names)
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
                                             "Aberrant_Basaloid_Module_Values",
                                             "S.Score_Values",
                                             "G2M.Score_Values"), 
                                    
                                    names_to = "Module_Type", 
                                    
                                    values_to = "Module_Score_Value"
)

module.names <- list()
module.names[[1]]<- ATI_Module_Values
module.names[[2]]<- ATII_Module_Values 
module.names[[3]]<- ATII_ATI_Module_Values
module.names[[4]]<- Basal_Module_Values
module.names[[5]]<- BASC_Module_Values
module.names[[6]]<- Ciliated_Module_Values
module.names[[7]]<- Hillock_Module_Values
module.names[[8]]<- Secretory_Module_Values
module.names[[9]]<- Tuft_Module_Values 
module.names[[10]]<- Aberrant_Basaloid_Module_Values
names(module.names) <- c("ATI", 
                         "ATII", 
                         "ATII", 
                         "Basal", 
                         "BASC", 
                         "Ciliated",
                         "Hillock", 
                         "Secretory", 
                         "Tuft",
                         "Aberrant_Basaloid")
numberlist <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
for(i in 1:length(module.names)) {
  png(paste0(names(module.names[i]), "_S.Score_ScatterPlot.png"), width=20, height=14, units = 'in',res=300, type = "cairo")
  p <- ggplot(module_trend_plot, aes(module.names[[i]], S.Score_Values)) + 
    xlab(paste0(names(module.names[i]), "_Module_Score")) +
    geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
    scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange")) + 
    theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + 
    theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm')) + 
    guides(colour = guide_legend(override.aes = list(size=10)))  + 
    theme(legend.title=element_text(size=20))
  print(p)
  dev.off()
}


for(i in 1:length(module.names)) {
  png(paste0(names(module.names[i]), "_G2M.Score_ScatterPlot.png"), width=20, height=14, units = 'in',res=300, type = "cairo")
  p <- ggplot(module_trend_plot, aes(module.names[[i]], G2M.Score_Values)) + 
    xlab(paste0(names(module.names[i]), "_Module_Score")) +
    geom_point(aes(color = Condition_Names), size = 3, alpha = 0.6) +
    scale_color_manual(values = c("red", "blue", "yellow", "green", "purple", "orange")) + 
    theme(axis.text=element_text(size=14), axis.title=element_text(size=20,face="bold")) + 
    theme(legend.text = element_text(size=20), legend.key.size = unit(.5, 'cm')) + 
    guides(colour = guide_legend(override.aes = list(size=10)))  + 
    theme(legend.title=element_text(size=20))
  print(p)
  dev.off()
}




p <- ggplot(module_trend_plot, aes(Aberrant_Basaloid_Module_Values, S.Score_Values)) + geom_point()
Idents(prolscore.df) <- prolscore.df$ConditionRearrangedNewName

prolscore.df.FiveDay <- subset(prolscore.df, idents = "Five Day")

Aberrant_Basaloid_Module_Values.FiveDay <- prolscore.df.FiveDay@meta.data$Aberrant_Basaloid_Module1
S.Score_Values.FiveDay <-prolscore.df.FiveDay@meta.data$S.Score

AbBasal.Sphase.FiveDay<- cor(Aberrant_Basaloid_Module_Values.FiveDay, S.Score_Values.FiveDay, method = "spearman")


prolscore.df.24Hour <- subset(prolscore.df, idents = "24 Hour")

Aberrant_Basaloid_Module_Values.24Hour <- prolscore.df.24Hour@meta.data$Aberrant_Basaloid_Module1
S.Score_Values.24Hour <-prolscore.df.24Hour@meta.data$S.Score

AbBasal.Sphase.24Hour<- cor(Aberrant_Basaloid_Module_Values.24Hour, S.Score_Values.24Hour, method = "spearman")


prolscore.df.P3 <- subset(prolscore.df, idents = "P3-2D")

Aberrant_Basaloid_Module_Values.P3 <- prolscore.df.P3@meta.data$Aberrant_Basaloid_Module1
S.Score_Values.P3 <-prolscore.df.P3@meta.data$S.Score

AbBasal.Sphase.P3<- cor(Aberrant_Basaloid_Module_Values.P3, S.Score_Values.P3, method = "spearman")


prolscore.df.P0 <- subset(prolscore.df, idents = "P0-2D")

Aberrant_Basaloid_Module_Values.P0 <- prolscore.df.P0@meta.data$Aberrant_Basaloid_Module1
S.Score_Values.P0 <-prolscore.df.P0@meta.data$S.Score

AbBasal.Sphase.P0<- cor(Aberrant_Basaloid_Module_Values.P0, S.Score_Values.P0, method = "spearman")


prolscore.df.Start <- subset(prolscore.df, idents = "St. Dclk1")

Aberrant_Basaloid_Module_Values.Start <- prolscore.df.Start@meta.data$Aberrant_Basaloid_Module1
S.Score_Values.Start <-prolscore.df.Start@meta.data$S.Score

AbBasal.Sphase.Start<- cor(Aberrant_Basaloid_Module_Values.Start, S.Score_Values.Start, method = "spearman")


prolscore.df.Embryo <- subset(prolscore.df, idents = "Five Day")

Aberrant_Basaloid_Module_Values.Embryo <- prolscore.df.Embryo@meta.data$Aberrant_Basaloid_Module1
S.Score_Values.Embryo <-prolscore.df.Embryo@meta.data$S.Score

AbBasal.Sphase.Embryo<- cor(Aberrant_Basaloid_Module_Values.Embryo, S.Score_Values.Embryo, method = "spearman")


AbBasal.Sphase.Spearman <- tibble(AbBasal.Sphase.Embryo, AbBasal.Sphase.Start, AbBasal.Sphase.P0, 
                             AbBasal.Sphase.P3, AbBasal.Sphase.24Hour, AbBasal.Sphase.FiveDay)

module_trend_plot <- tibble(ATI_Module_Values, ATII_Module_Values, 
                            ATII_ATI_Module_Values, Basal_Module_Values, 
                            BASC_Module_Values, Ciliated_Module_Values,
                            Hillock_Module_Values, Secretory_Module_Values, 
                            Tuft_Module_Values, Aberrant_Basaloid_Module_Values, 
                            S.Score_Values, G2M.Score_Values, Condition_Names)

ggplot(AbBasal.Sphase.Spearman, aes(x, y)) + geom_point()
