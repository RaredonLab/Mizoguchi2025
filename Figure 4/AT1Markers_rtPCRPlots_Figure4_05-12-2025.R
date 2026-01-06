
## MEMO: Plotting RT-PCR data for ATI-related genes, Mizoguchi Manuscript - Figure 4 Panel
# Author: Sophie Edelstein
# Date: 05-12-2026

# close all, clear all
graphics.off()  
rm(list = ls())

# Load packages
library(Seurat)
library(ggplot2)
library(SeuratObject)
library(dplyr)
library(tidyr)
library(readxl) # for reading excel files (.xlsx)
library(ggpubr)

# Set working directory locally
setwd("~/Desktop/SE Work for SM Paper/Data/AT1")
# Load in data
file_path <- file.choose()
### Select data (through pop-up)

# load sheet names (these are the tabs on the excel sheet)
sheets <- excel_sheets(file_path)

# read all sheets into a named list
pcr_data_list <- lapply(sheets, function(sheet) read_excel(file_path, sheet = sheet))
names(pcr_data_list) <- sheets  # Assign sheet names as list names

# can now use indexing to call sheet (gene) we want; names each list element according to its sheet name (e.g., "Pdpn", "Ager")
# example
pcr_data_list[["Pdpn"]]
pcr_data_list[["Ager"]]
pcr_data_list[["Ctgf"]]

# Define plot function where we use ddCq expression and add jittered points for each replciate, as well as bar and error bars
# AND P VALUES
plot_ddCq_expression <- function(sheet_name) {   # Load the data from the specific (selected) sheet
  # Read and filter
  df <- readxl::read_excel(file_path, sheet = sheet_name)
  df <- df %>% dplyr::filter(Group %in% c("AT1", "Control")) # Filter for the rel. groups only (here we want AT1 and control)
  df$`ddCq Expression` <- as.numeric(df$`ddCq Expression`)   # Have to convert ddCq values to numeric b/c they're stored as text
  df <- df %>% dplyr::filter(!is.na(`ddCq Expression`))   # Remove rows with missing values
  
  # Rename and reorder groups
  df$Group <- dplyr::recode(df$Group, "AT1" = "DCIR+L", "Control" = "LPM-3D") # rename groups for display on plot
  df$Group <- factor(df$Group, levels = c("LPM-3D", "DCIR+L")) # need to be a factor variable 
  # Order groups consistently
  
  # Data frame with summary of data and statistics - mean and standard error
  df_summary <- df %>%
    dplyr::group_by(Group) %>%
    dplyr::summarise(
      mean_expr = mean(`ddCq Expression`),
      se = sd(`ddCq Expression`) / sqrt(n()),
      .groups = "drop")
  
  # plot
  plot <- ggplot2::ggplot(df_summary, ggplot2::aes(x = Group, y = mean_expr, fill = Group)) +
    ggplot2::geom_col(width = 0.6, color = "black", linewidth = 1) + # Bar plot
    ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_expr - se, ymax = mean_expr + se), # error bars included
                           width = 0.2, color = "black", linewidth = 1) + # individual data points
    ggplot2::geom_jitter(
      data = df,
      ggplot2::aes(x = Group, y = `ddCq Expression`),
      width = 0.1, shape = 21, size = 3, stroke = 0.8,
      color = "black", fill = "black") +
    ggplot2::labs(
      title = sheet_name,
      y = expression(bold("2"^{-Delta * Delta * CT} * " / LPM-3D")), # specific math expression syntax (not latex), but clarity helped with this 
      x = NULL) +
    ggplot2::scale_fill_manual(values = c("LPM-3D" = "#66B3FF", "DCIR+L" = "#FF6666")) + # specific colors Satoshi wants
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::theme_classic(base_size = 16, base_family = "Arial") +
    ggplot2::theme(
      plot.title = element_text(hjust = 0.5, face = "bold", family = "Arial", color = "black"),
      axis.title.y = element_text(face = "bold", family = "Arial", color = "black"),
      axis.title.x = element_text(face = "bold", family = "Arial", color = "black"),
      axis.text = element_text(face = "bold", family = "Arial", color = "black"),
      axis.ticks = element_line(color = "black", linewidth = 0.8),
      legend.position = "none")
  
  return(plot)
}

# view each plot and save each
pdpn = plot_ddCq_expression("Pdpn")
ggsave("pdpn_ddCq_plot.png", plot = pdpn, width = 4, height = 5, dpi = 600)
ager = plot_ddCq_expression("Ager")
# print example
ager
ggsave("ager_ddCq_plot.png", plot = ager, width = 4, height = 5, dpi = 600)
Ankrd1 = plot_ddCq_expression("Ankrd1")
ggsave("ankrd1_ddCq_plot.png", plot = Ankrd1, width = 4, height = 5, dpi = 600)
clic5 = plot_ddCq_expression("Clic5")
ggsave("clic5_ddCq_plot.png", plot = clic5, width = 4, height = 5, dpi = 600)
ctgf = plot_ddCq_expression("Ctgf")
ggsave("ctgf_ddCq_plot.png", plot = ctgf, width = 4, height = 5, dpi = 600)
cyr61 = plot_ddCq_expression("Cyr61")
ggsave("cyr61_ddCq_plot.png", plot = cyr61, width = 4, height = 5, dpi = 600)

# Save all
all_at1 = (pdpn + ager + Ankrd1) / (clic5 + ctgf + cyr61)
ggsave("all_at1_ddCq_plot.png", plot = all_at1, width = 8, height = 7, dpi = 600)

# Do stats one more time to check
file_path <- file.choose()
sheet_names <- readxl::excel_sheets(file_path)
# Function to compute Wilcoxon p-value - this is a non-parametric test because we do have a relatively small sample size
# non-parametric assumes non-normal distribution; small sample size; outliers distort estimates
get_wilcoxon_p <- function(sheet_name) {
  df <- read_excel(file_path, sheet = sheet_name)
  # ensure correct filtering and column formatting
  df <- df %>% filter(Group %in% c("AT1", "Control"))
  df$`ddCq` <- as.numeric(df$`ddCq`)
  # return NA if not enough data - this is my try catch
  if (any(is.na(df$`ddCq`)) || length(unique(df$Group)) < 2) return(NA)
  # Run the wilcox test
  wilcox.test(ddCq ~ Group, data = df)$p.value
}

# run for all sheets and store results in data-frame to access/save for later
wilcoxon_results <- data.frame(
  Gene = sheet_names,
  p_value = sapply(sheet_names, get_wilcoxon_p))

# can add significance label; but will add manually in adobe illustrator
wilcoxon_results <- wilcoxon_results %>%
  mutate(signif = case_when(
    p_value < 0.001 ~ "***",
    p_value < 0.01  ~ "**",
    p_value < 0.05  ~ "*",
    TRUE ~ "ns"))
# save these results
wilcoxon_results
write.csv(wilcoxon_results, "Wilcoxon_ddCq_results.csv", row.names = FALSE)
