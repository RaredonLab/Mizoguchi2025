Idents(merged.obj) <- merged.obj$Condition
merged.obj <- RenameIdents(merged.obj,
                           "Engineered-3D" = "Engineered-24Hr",
                           "Engineered-P0" = "P0-2D",
                           "Engineered-P3" = "P3-2D"
                           )
merged.obj$Condition <-Idents(merged.obj)
Idents(merged.obj) <- merged.obj$Sample
merged.obj <- RenameIdents(merged.obj,
                           "" = "Engineered-24Hr",
                           "" = "P0-2D",
                           "Engineered-P3" = "P3-2D"
)

Idents(BDL1) <- BDL1$Condition
BDL1 <- RenameIdents(BDL1,
                     "Engineered-3D" = "Engineered-24Hr"
                     )
BDL1$Condition <- Idents(BDL1)

Idents(BDL2) <- BDL2$Condition
BDL2 <- RenameIdents(BDL2,
                     "Engineered-3D" = "Engineered-24Hr"
)
BDL2$Condition <- Idents(BDL2)

Idents(BDL3) <- BDL3$Condition
BDL3 <- RenameIdents(BDL3,
                     "Engineered-3D" = "Engineered-24Hr"
)
BDL3$Condition <- Idents(BDL3)

Idents(BDL.merged.2025.1.28) <- BDL.merged.2025.1.28$Condition
BDL.merged.2025.1.28 <- RenameIdents(BDL.merged.2025.1.28,
                     "Engineered-3D" = "Engineered-24Hr"
)
BDL.merged.2025.1.28$Condition <- Idents(BDL.merged.2025.1.28)
