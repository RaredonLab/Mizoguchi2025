# META DATA FRAME GENERATION FOR NEW SEGMENTATIONS #

# SET WD
wd.filepath <- "Z:/Raredon_Lab_Personal_Folders/Vi/Image Quantification/SimpleSeg"
setwd(wd.filepath)

setwd("/Volumes/Home/RaredonLab-CC1126-MEDANE/Raredon_Lab_Personal_Folders/Vi/Image Quantification/SimpleSeg/NEW FINAL SCRIPTS and OBJECTS")

# LOAD PACKAGES
library(ggplot2)
library(dplyr)

# LOAD DATA FRAMES
load("NEW Assay 1 Norm Data Frame.Robj")
load("NEW Assay 2 Norm Data Frame.Robj")

#### ADD CELL ID ####
df.meta.1 <- df.new %>%
  mutate(Assay = 1)

df.meta.2 <- df.new.2 %>%
  mutate(Assay = 2)

m1cols <- colnames(df.meta.1)[!(colnames(df.meta.1) %in% colnames(df.meta.2))]
m2cols <- colnames(df.meta.2)[!(colnames(df.meta.2) %in% colnames(df.meta.1))]

# df.meta.1long <- df.meta.1
df.meta.1[m2cols] <- NA
# df.meta.2long <- df.meta.2
df.meta.2[m1cols] <- NA

meta <- rbind(df.meta.1, df.meta.2)

meta$`Cell ID` <- paste(meta$imageID, meta$object_id)
# meta <- meta %>%
#   relocate(`Cell ID`)

#### EXTRACT PASSAGE DATA ####
for (i in 1:nrow(meta)){
  if (startsWith(meta$`Cell ID`[i],"P1"))
  {meta$Passage[i] = "P1"}
  
  else if (startsWith(meta$`Cell ID`[i],"P3"))
  {meta$Passage[i] = "P3"}
  
  else if (startsWith(meta$`Cell ID`[i],"P5"))
  {meta$Passage[i] = "P5"}
  
}

#### EXTRACT LINEAGE DATA ####
for (i in 1:nrow(meta)){
  if (grepl("#12", meta$imageID[i]))
  {meta$Lineage[i] = "12"}
  
  else if (grepl("#4", meta$imageID[i]))
  {meta$Lineage[i] = "4"}
  
  else if (grepl("#5", meta$imageID[i]))
  {meta$Lineage[i] = "5"}
  
  else if (grepl("6", meta$imageID[i]))
  {meta$Lineage[i] = "6"}
}

#### WRITE REPLICATE DATA ####
for (i in 1:nrow(meta)){
  if (meta$Lineage[i] == 5)
  {meta$Replicate[i] = "1"}
  
  else if (meta$Lineage[i] == 6)
  {meta$Replicate[i] = "2"}
  
  else
  {meta$Replicate[i] = "3"}
}

save(meta, file = "NEW Norm Complete Data Frame.Robj")


#### ARRANGE COLUMNS ####
meta <- meta %>%
  relocate(
    `Assay`,
    `Cell ID`,
    `Passage`,
    `Lineage`,
    `Replicate`) %>%
  mutate(
    Feature = NA
  ) %>%
  relocate(
    Feature,
    .after = objectNum
  )

save(meta, file = "NEW Norm Complete Data Frame.Robj")

#### REFRAME META DATA FRAME ####

# Extract each feature
metaDAPI <- meta %>%
  filter(!is.na(meta$DAPI.Raw)) %>%
  select(Assay:Feature, DAPI.Raw) %>%
  mutate(Feature = 'DAPI') %>%
  rename(`Intensity` = DAPI.Raw)

metaEPCAM <- meta %>%
  filter(!is.na(meta$EPCAM.Raw)) %>%
  select(Assay:Feature, EPCAM.Raw) %>%
  mutate(Feature = 'Epcam') %>%
  rename(`Intensity` = EPCAM.Raw)

metaAger <- meta %>%
  filter(!is.na(meta$Ager.Raw)) %>%
  select(Assay:Feature, Ager.Raw) %>%
  mutate(Feature = 'Ager') %>%
  rename(`Intensity` = Ager.Raw)

metaKrt5 <- meta %>%
  filter(!is.na(meta$Krt5.Raw)) %>%
  select(Assay:Feature, Krt5.Raw) %>%
  mutate(Feature = 'Krt5') %>%
  rename(`Intensity` = Krt5.Raw)

metaABCA3 <- meta %>%
  filter(!is.na(meta$ABCA3.Raw)) %>%
  select(Assay:Feature, ABCA3.Raw) %>%
  mutate(Feature = 'Abca3') %>%
  rename(`Intensity` = ABCA3.Raw)

metaSox2 <- meta %>%
  filter(!is.na(meta$Sox2.Raw)) %>%
  select(Assay:Feature, Sox2.Raw) %>%
  mutate(Feature = 'Sox2') %>%
  rename(`Intensity` = Sox2.Raw)

metaSox9 <- meta %>%
  filter(!is.na(meta$Sox9.Raw)) %>%
  select(Assay:Feature, Sox9.Raw) %>%
  mutate(Feature = 'Sox9') %>%
  rename(`Intensity` = Sox9.Raw)

bigmeta <- rbind(metaDAPI, metaEPCAM, metaAger, metaKrt5, metaABCA3, metaSox2, metaSox9)
save(bigmeta, file = "NEW Meta Data Frame by Feature 06.21.2025.Robj")


## ASSIGN POS/NEG ####
#Initialize thresholds
dapi.thresh = 0.10
epcam.thresh = 0.05
ager.thresh = 0.06
krt5.thresh = 0.0275
abca3.thresh = 0.05
sox2.thresh = 0.04
sox9.thresh = 0.035

# Update dataframes
metaDAPI <- metaDAPI %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= dapi.thresh, true = "Pos", false = "Neg")))

metaEPCAM <- metaEPCAM %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= epcam.thresh, true = "Pos", false = "Neg")))

metaAger <- metaAger %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= ager.thresh, true = "Pos", false = "Neg")))

metaKrt5 <- metaKrt5 %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= krt5.thresh, true = "Pos", false = "Neg")))

metaABCA3 <- metaABCA3 %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= abca3.thresh, true = "Pos", false = "Neg")))

metaSox2 <- metaSox2 %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= sox2.thresh, true = "Pos", false = "Neg")))

metaSox9 <- metaSox9 %>%
  mutate(`Pos/Neg` = (if_else(Intensity >= sox9.thresh, true = "Pos", false = "Neg")))

bigmeta <- rbind(metaDAPI, metaEPCAM, metaAger, metaKrt5, metaABCA3, metaSox2, metaSox9)
save(bigmeta, file = "NEW Meta Data Frame by Feature 06.21.2025.Robj")

View(bigmeta)
# Summarize Pos/Neg Ratios
CtsPcts <- bigmeta %>%
  filter(Feature != 'DAPI') %>%
  group_by(Feature, Passage) %>%
  summarise(PosCt = sum(`Pos/Neg` == 'Pos'),
            NegCt = sum(`Pos/Neg` == 'Neg'),
            TotalCt = PosCt + NegCt,
            PosPct = PosCt/TotalCt,
            NegPct = NegCt/TotalCt,
            TotalPct = PosPct + NegPct)

save(CtsPcts, file = "NEW Table Summarizing Pos.Neg Counts.Percents.Robj")

pctplot <- ggplot(CtsPcts,
                  aes(x = Passage, y = PosPct, fill = Passage)) +
  theme_classic() +
  theme(panel.background = element_rect(fill='transparent'),
        panel.border = element_rect(colour = "black", fill='transparent')) +
  geom_bar(stat = "identity")+
  scale_fill_manual(values = c("#fb5607", "#8338ec","#76c893")) +
  ylim(0,1) +
  labs(x = 'Passage',
       y = 'Percent Positive') +
  facet_wrap(~Feature, nrow = 1)

png(filename = "NEW Percent Positive Feature Expression Bar Plots in a Row BW.png", width = 8, height = 1.85, units = 'in', res = 350)
pctplot
dev.off()


## SEE Making new plot with binning - 01/20/2026
library(dplyr)
library(ggplot2)

# Colors (keeping from Vi)
passage_cols <- c(
  "P1" = "#FF5DAE",  # pink
  "P3" = "#0B1E77",  # navy
  "P5" = "#F2C500")   # gold

# Replicate-level % positive
#(used for bars + error bars
rep_pts <- bigmeta %>%
  mutate(is_pos = (`Pos/Neg` == "Pos")) %>%
  group_by(Feature, Passage, Replicate) %>%
  summarise(
    pct_pos = mean(is_pos, na.rm = TRUE),
    .groups = "drop")

# Now summarize
summ <- rep_pts %>%
  group_by(Feature, Passage) %>%
  summarise(
    mean_pct = mean(pct_pos, na.rm = TRUE),
    se_pct   = sd(pct_pos, na.rm = TRUE) / sqrt(dplyr::n()),
    n_rep    = dplyr::n(),
    .groups  = "drop")

## We want...
## Exactly 10 binned points, per Passage × Feature (for visual distribution only)
# Defining number of bins
n_bins <- 10
bin_pts10 <- bigmeta %>%
  mutate(is_pos = (`Pos/Neg` == "Pos")) %>%
  group_by(Feature, Passage, Replicate) %>%
  mutate(bin_id = ntile(row_number(), n_bins)) %>%   # equal sized bins
  group_by(Feature, Passage, Replicate, bin_id) %>%
  summarise(
    bin_pct_pos = mean(is_pos, na.rm = TRUE),
    n_cells_bin = dplyr::n(),
    .groups = "drop")

## PLOT ##
new.pct.plot <- ggplot() +
  # Bars
  geom_col(data = summ,
    aes(x = Passage, y = mean_pct, fill = Passage),
    width = 0.72,
    color = "black",
    linewidth = 0.25) +
  # Error bars
  geom_errorbar(
    data = summ,
    aes(x = Passage,
      ymin = mean_pct - se_pct,
      ymax = mean_pct + se_pct),
    width = 0.16, linewidth = 0.45) +
  # Binned points
  geom_point(data = bin_pts10,
    aes(x = Passage, y = bin_pct_pos, color = Passage),
    position = position_jitter(width = 0.10, height = 0, seed = 1),
    size = 1.35,
    alpha = 0.55) +
  # Facets
  facet_wrap(~ Feature, nrow = 1) +
  # Scales
  scale_fill_manual(values = passage_cols) +
  scale_color_manual(values = passage_cols) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    expand = expansion(mult = c(0, 0.03))) +
  # Labels
  labs(x = "Passage", y = "Percent Positive",
    fill = "Passage", color = "Passage") +
  # Theme
  theme_classic(base_size = 13) +
  theme(axis.title.x = element_text(size = 18, margin = margin(t = 8)),
    axis.title.y = element_text(size = 18, margin = margin(r = 10)),
    axis.text    = element_text(size = 13, color = "black"),
    axis.line    = element_line(linewidth = 0.7),
    axis.ticks   = element_line(linewidth = 0.6),
    
    # remove facet boxes
    strip.background = element_blank(),
    strip.text       = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 14),
    legend.key.size = unit(0.9, "lines"),
    legend.position = "right",
    panel.spacing = unit(0.9, "lines"))
# print to see what looks like
new.pct.plot
# Save
ggsave("NEW_PercentPositive_Passage_Facet_Pro_2026-01-20.png",
  new.pct.plot, width = 12.5, height = 3.2, dpi = 400,bg = "white")

## Bar plot with dots outlined in black: 
## PLOT ##
new.pct.plot1 <- ggplot() +
  # Bars
  geom_col(
    data = summ,
    aes(x = Passage, y = mean_pct, fill = Passage),
    width = 0.72,
    color = "black",
    linewidth = 0.25) +
  # Error bars
  geom_errorbar(
    data = summ,
    aes(
      x = Passage,
      ymin = mean_pct - se_pct,
      ymax = mean_pct + se_pct),
    width = 0.16,
    linewidth = 0.45) +
  # Binned points (black outline)
  geom_point(
    data = bin_pts10,
    aes(x = Passage, y = bin_pct_pos,
      fill = Passage),
    shape = 21,                     # allows fill + outline
    color = "black",                # outline color
    stroke = 0.35,                  # outline thickness
    position = position_jitter(width = 0.10, height = 0, seed = 1),
    size = 1.35,
    alpha = 0.55) +
  # Facets
  facet_wrap(~ Feature, nrow = 1) +
  # Scales
  scale_fill_manual(values = passage_cols) +
  scale_color_manual(values = passage_cols) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    expand = expansion(mult = c(0, 0.03))) +
  # Labels
  labs(x = "Passage",y = "Percent Positive",
    fill = "Passage",color = "Passage") +
  # Theme
  theme_classic(base_size = 13) +
  theme(
    axis.title.x = element_text(size = 18, margin = margin(t = 8)),
    axis.title.y = element_text(size = 18, margin = margin(r = 10)),
    axis.text    = element_text(size = 13, color = "black"),
    axis.line    = element_line(linewidth = 0.7),
    axis.ticks   = element_line(linewidth = 0.6),
    strip.background = element_blank(),
    strip.text       = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 14),
    legend.key.size = unit(0.9, "lines"),
    legend.position = "right",
    panel.spacing = unit(0.9, "lines"))
# print
new.pct.plot1
ggsave("NEW_PercentPositive_Passage_Facet_Pro_2026-01-21_pt.outlined.png",
       new.pct.plot1, width = 12.5, height = 3.2, dpi = 400,bg = "white")


## Trying as box-plot, but putting DAPI last

## Relevel Feature: DAPI last
bin_pts10 <- bin_pts10 %>%
  mutate(Feature = factor(Feature,
      levels = c(setdiff(unique(Feature), "DAPI"), "DAPI")))

summ <- summ %>%
  mutate(Feature = factor(Feature,
      levels = c(setdiff(unique(Feature), "DAPI"), "DAPI")))

## BOX PLOT
new.pct.plot2_box <- ggplot() +
  # Boxplots
  geom_boxplot(data = bin_pts10,
    aes(x = Passage, y = bin_pct_pos,
      fill = Passage),
    width = 0.55,
    outlier.shape = NA,
    color = "black",
    linewidth = 0.35,
    alpha = 0.65) +
  # Individual points (black outline)
  geom_point(
    data = bin_pts10,
    aes(x = Passage, y = bin_pct_pos, fill = Passage),
    shape = 21,
    color = "black",
    stroke = 0.35,
    position = position_jitter(width = 0.12, height = 0, seed = 1),
    size = 1.35,
    alpha = 0.6) +
  # Facets (DAPI last)
  facet_wrap(~ Feature, nrow = 1) +
  # Scales
  scale_fill_manual(values = passage_cols) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    expand = expansion(mult = c(0, 0.03))) +
  # Labels
  labs(x = "Passage", y = "Percent Positive",
    fill = "Passage") +
  # Theme
  theme_classic(base_size = 13) +
  theme(
    axis.title.x = element_text(size = 18, margin = margin(t = 8)),
    axis.title.y = element_text(size = 18, margin = margin(r = 10)),
    axis.text    = element_text(size = 13, color = "black"),
    axis.line    = element_line(linewidth = 0.7),
    axis.ticks   = element_line(linewidth = 0.6),
    strip.background = element_blank(),
    strip.text       = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 14),
    legend.key.size = unit(0.9, "lines"),
    legend.position = "right",
    panel.spacing = unit(0.9, "lines"))
# look at it
new.pct.plot2_box
# save
ggsave("NEW_PercentPositive_Passage_BOXPLOT.png",
       new.pct.plot2_box, width = 13.5, height = 3.2, dpi = 400,bg = "white")

