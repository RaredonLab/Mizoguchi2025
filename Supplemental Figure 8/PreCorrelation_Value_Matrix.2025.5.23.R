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
