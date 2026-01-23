

## Plotting PCR data (Tuft markers) for Mizoguchi Bioengineering Paper
# Author: Sophie Edelstein

# close all, clear all
graphics.off()  
rm(list = ls())

# load packages
library(Seurat)
library(ggplot2)
library(SeuratObject)
library(dplyr)
library(tidyr)
library(readxl)
library(ggpubr)
library(readxl)
library(dplyr)
library(ggplot2)

## LOAD DATA
# Doing the genes one at a time
## Trpm5 first
trpm5 <- read_excel("~/Desktop/SE Work for SM Paper/Tuft/Data/TRPM5_replicates_processed.xlsx") %>%
  mutate(
    Group = as.factor(Group),
    `Relative Expression` = as.numeric(`Relative Expression (2^-ΔΔCq)`)) %>%
  filter(!is.na(Group))  
# Calculate group means and SDs (trpm5)
trpm5_summary <- trpm5 %>%
  group_by(Group) %>%
  summarise(mean_expr = mean(`Relative Expression`, na.rm = TRUE),
    sd_expr = sd(`Relative Expression`, na.rm = TRUE),
    ymin = mean_expr - sd_expr, # lower error bar
    ymax = mean_expr + sd_expr, # upper error bar
    .groups = "drop")
# Plot (trpm5)
trpm5_plot =ggplot() +
  geom_bar(data = trpm5_summary, aes(x = Group, y = mean_expr),
           stat = "identity", fill = "#377eb8", width = 0.6) +
  geom_errorbar(data = trpm5_summary, aes(x = Group, ymin = ymin, ymax = ymax),
                width = 0.2, color = "black", linewidth = 1) +
  geom_point(data = trpm5, aes(x = Group, y = `Relative Expression`),
             size = 3, color = "black", position = position_jitter(width = 0.1)) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.05)),  # ensures no clipping of data essentially adds breathing room at top
    limits = c(0, NA)) +
  labs(title = "Trpm5", x = "Passage", 
    y = expression(bold("Relative Expression (2"^{-ΔΔCq}*")"))) +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12))
print(trpm5_plot)

### On second thought, may just make a generalized function to do this if i can pull it off
# Create custom function
plot_gene <- function(file_path, gene_name) {
  
  # define custom hex color palette - picked with VL
  my_colors <- c(
    "P0" = "#ffbe0b",  
    "P1" = "#fb5607",  
    "P2" = "#ff006e", 
    "P3" = "#8338ec",  
    "P4" = "#3a86ff",  
    "P5" = "#76c893")
  
  # load and clean data; essentially the same as what we did for AT1
  df <- readxl::read_excel(file_path) %>%
    mutate(
      Group = as.factor(Group),
      `Relative Expression` = as.numeric(`Relative Expression (2^-ΔΔCq)`)) %>%
    filter(!is.na(Group))
  
  # calculate SEM summary (compute summary stats (mean ± SEM))
  summary_df <- df %>%
    group_by(Group) %>%
    summarise(
      mean_expr = mean(`Relative Expression`, na.rm = TRUE),
      sem_expr = ifelse(n() > 1, sd(`Relative Expression`, na.rm = TRUE) / sqrt(n()), NA),
      ymin = mean_expr - sem_expr,
      ymax = mean_expr + sem_expr,
      .groups = "drop")
  
  # plot
  plot <- ggplot() +
    geom_bar(data = summary_df, aes(x = Group, y = mean_expr, fill = Group),
             stat = "identity", width = 0.6, color = "black") +
    geom_errorbar(data = summary_df,
                  aes(x = Group, ymin = ymin, ymax = ymax),
                  width = 0.2, color = "black", linewidth = 1) +
    geom_point(data = df, aes(x = Group, y = `Relative Expression`),
               size = 3, color = "black", position = position_jitter(width = 0.1, height = 0)) +
    scale_fill_manual(values = my_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)),
      limits = c(0, NA)) +
    labs(title = gene_name,
      x = "Passage", y = expression(bold("Relative Expression (2"^{-ΔΔCq}*")"))) +
    theme_classic(base_size = 16) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      axis.title.x = element_text(face = "bold", size = 14), axis.title.y = element_text(face = "bold", size = 14),
      axis.text = element_text(size = 12),
      legend.position = "none")
  
  return(plot)
}

# File paths
trpm5_path  <- "~/Desktop/SE Work for SM Paper/Tuft/Data/TRPM5_replicates_processed.xlsx"
sox9_path   <- "~/Desktop/SE Work for SM Paper/Tuft/Data/SOX9_replicates_processed.xlsx"
dclk1_path  <- "~/Desktop/SE Work for SM Paper/Tuft/Data/DCLK1_replicates_processed.xlsx"
pou2f3_path <- "~/Desktop/SE Work for SM Paper/Tuft/Data/POU2F3_replicates_processed.xlsx"
# Generate plots
trpm5_plot  <- plot_gene(trpm5_path,  "Trpm5")
sox9_plot   <- plot_gene(sox9_path,   "Sox9")
dclk1_plot  <- plot_gene(dclk1_path,  "Dclk1")
pou2f3_plot <- plot_gene(pou2f3_path, "Pou2f3")
# Print each one
print(trpm5_plot)
print(sox9_plot)
print(dclk1_plot)
print(pou2f3_plot)
# save
ggsave("trpm5_plot.png", plot = trpm5_plot, width = 5, height = 6, dpi = 600)
ggsave("sox9_plot.png", plot = sox9_plot, width = 5, height = 6, dpi = 600)
ggsave("dclk1_plot.png", plot = dclk1_plot, width = 5, height = 6, dpi = 600)
ggsave("pou2f3_plot.png", plot = pou2f3_plot, width = 5, height = 6, dpi = 600)

# Put 4 in a row; then use state from the data Satoshi provided (in illustrator)
final = dclk1_plot | sox9_plot | trpm5_plot | pou2f3_plot
ggsave("final_tuft.png", plot = final, width = 15, height = 4, dpi = 600)

