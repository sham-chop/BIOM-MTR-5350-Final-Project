##============================================================================##
# Olinking_FINAL.R
# Comparative plasma and serum proteomics in pediatric sepsis, MIS-C, and CRS
# BIOM/MTR 5350 Final (abridged version of CCE manuscript)
##============================================================================##


# Load packages
library(tidyverse)
library(dplyr)
library(here)

## Load and process data
set.seed(3158)
olinking_df <- read_csv("../P00_Final_Project_Data/final_df_meta_FINAL.csv")
olinking_df <- olinking_df %>% mutate(case_control = case_when(
  Condition=="COVID_healthy" ~ "Control",
  Condition=="COVID_minimal" ~ "Case",
  Condition=="COVID_MISC" ~ "Case",
  Condition=="COVID_severe" ~ "Case",
  Condition=="CRS_minimal" ~ "Case",
  Condition=="CRS_severe" ~ "Case",
  Condition=="Sepsis_Healthy Control" ~ "Control",
  Condition=="Sepsis_MODS" ~ "Case"))
olinking_df$case_control <- factor(olinking_df$case_control, levels=c("Case", "Control"))

# Impute IL6 and IL6R a priori
olinking_df <- olinking_df %>% select(-"IL6R", -"IL6")

# Select the peak timepoint for each patient
# Peak timepoint is Timepoint=="1" for most patients (time of diagnosis and enrollment)
# CRS patients with pre-CAR-T (Timepoint=="1") and post-CAR-T (Timepoint=="2") samples per protocol
# Timepoint=="3" is onset of CRS, some severe CRS patients reach peak at Timepoint=="4" per Penn Scale
olinking_df <- olinking_df %>% mutate(peak_timepoint = case_when(
  Condition=="COVID_healthy" & Timepoint=="1" ~ "Peak",
  Condition=="COVID_minimal" & Timepoint=="1" ~ "Peak",
  Condition=="COVID_MISC" & Timepoint=="1" ~ "Peak",
  Condition=="COVID_severe" & Timepoint=="1" ~ "Peak",
  Condition=="CRS_minimal" & Timepoint=="3" ~ "Peak",
  Condition=="CRS_severe" & Timepoint=="3" ~ "Peak",
  Condition=="CRS_severe" & Timepoint=="4" & analysis_sample == TRUE ~ "Peak",
  Condition=="Sepsis_Healthy Control" & Timepoint=="0" ~ "Peak",
  Condition=="Sepsis_MODS" & Timepoint=="1" ~ "Peak"))
olinking_df %>% group_by(peak_timepoint) %>% count()
olinking_df %>% group_by(peak_timepoint, Condition) %>% count()
olinking_df_peak <- filter(olinking_df, peak_timepoint=="Peak")

olinking_data_labels <- read_csv("../P00_Final_Project_Data/olink_data_labels.csv")
olinking_data_labels <- olinking_data_labels %>% filter(Assay != "IL6")
olinking_df_peak_long <- olinking_df_peak %>%
  pivot_longer(cols = where(is.numeric), names_to = "Assay", values_to = "NPX")
olinking_df_peak_long <- left_join(olinking_df_peak_long, olinking_data_labels)
rm(olinking_data_labels)

olinking_df_peak_wide <- olinking_df_peak_long %>%
  select("SubjectID", "Condition", "case_control", "Assay", "NPX") %>%
  distinct() %>%                                       
  pivot_wider(names_from = Assay, values_from = NPX)

table(olinking_df_peak_wide$Condition)

##----------------------------------------------------------------------------##

## Run ssGSVA and prepare matrix for heatmap
library("GSVA")
library("msigdbr")

# Define gene set
hallmark_immune_pathways <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING"
)

hallmark_msigdb <- msigdbr(species = "Homo sapiens", category = "H")
GSEA_gene_list <- split(hallmark_msigdb$gene_symbol, hallmark_msigdb$gs_name)
GSEA_gene_list <- lapply(GSEA_gene_list, unique)
GSEA_gene_list <- GSEA_gene_list[hallmark_immune_pathways]

# Create matrix
proteomic_matrix <- olinking_df_peak_long %>%
  select(SubjectID, Assay, NPX) %>%
  distinct() %>%
  pivot_wider(names_from = Assay, values_from = NPX) %>%
  column_to_rownames("SubjectID") %>%
  as.matrix()

common_genes <- intersect(rownames(proteomic_matrix), unlist(GSEA_gene_list))
length(common_genes)

GSEA_matrix <- t(proteomic_matrix)

# Create the parameter object
param <- gsvaParam(
  exprData = GSEA_matrix,
  geneSets = GSEA_gene_list,
  kcdf = "Gaussian"
)

# Run GSVA
gsva_scores <- gsva(param)

# Convert gsva_scores to dataframe
gsva_df <- as.data.frame(t(gsva_scores))

# Align metadata to GSVA sample order
sample_ids <- colnames(gsva_scores)

meta <- olinking_df_peak_wide %>%
  select(SubjectID, Condition)

meta_ordered <- meta[match(sample_ids, meta$SubjectID), ]

# Add condition vector to GSVA df
condition_vector <- dplyr::recode(
  meta_ordered$Condition,
  
  # COVID groups
  "COVID_minimal" = "COVID Minimal (n=26)",
  "COVID_severe" = "COVID Severe (n=15)",
  "COVID_MISC" = "MISC (n=22)",
  
  # CRS groups
  "CRS_minimal" = "CRS Minimal (n=13)",
  "CRS_severe" = "CRS Severe (n=13)",
  
  # Sepsis groups
  "Sepsis_Healthy Control" = "Healthy Controls (n=26)",
  "Sepsis_MODS" = "Sepsis (n=35)"
)

gsva_df$Condition <- factor(
  condition_vector,
  levels = c(
    "Healthy Controls (n=26)",
    "COVID Minimal (n=26)",
    "CRS Minimal (n=13)",
    "Sepsis (n=35)",
    "COVID Severe (n=15)",
    "MISC (n=22)",
    "CRS Severe (n=13)"
  )
)

# Label pathway columns
hallmark_cols <- grep("^HALLMARK_", names(gsva_df), value = TRUE)

# Kruskal-Wallis omnibus test
library(rstatix)
library(tidyr)

gsva_long <- gsva_df %>%
  select(all_of(hallmark_cols), Condition) %>%
  pivot_longer(cols = all_of(hallmark_cols), names_to = "pathway", values_to = "score")

kw_results <- gsva_long %>%
  group_by(pathway) %>%
  kruskal_test(score ~ Condition) %>%
  ungroup()

fdr_method <- "BH"

kw_results$p_adj <- p.adjust(kw_results$p, method = fdr_method)
kw_results <- kw_results %>% arrange(p_adj)
kw_results

library(writexl)
write_xlsx(kw_results, here::here("output", "Supplemental Digital content 2.xlsx"))

# Dunn's post-hoc cross-condition pairwise comparisons w/ BH correction
dunn_raw <- gsva_long %>%
  group_by(pathway) %>%
  dunn_test(score ~ Condition, p.adjust.method = "none") %>%
  ungroup()

dunn_raw$p_adj_global <- p.adjust(dunn_raw$p, method = fdr_method)

dunn_results <- dunn_raw %>% arrange(p_adj_global)
dunn_results

dunn_results %>% filter(p_adj_global < 0.05)

write_xlsx(dunn_results, here::here("output", "Supplemental Digital content 3.xlsx"))

# Row normalize and then create heatmap
# Define row-wise min-max normalization function
min_max_scale <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (rng[1] == rng[2]) return(rep(0, length(x)))  # Avoid division by zero
  return(2 * (x - rng[1]) / (rng[2] - rng[1]) - 1)
}

# Apply to each row of the matrix
gsva_scores_rescaled <- apply(gsva_scores, 1, min_max_scale)

# Create the heatmap
library(ComplexHeatmap)
library(circlize)
library(grid)

# Subset and rename matrix rows
gsva_scores_rescaled <- t(gsva_scores_rescaled)

# Define condition factor for column splitting and relabel
condition_factor <- factor(
  olinking_df_peak_wide$Condition,
  levels = c(
    "Sepsis_Healthy Control", "COVID_minimal", "CRS_minimal", "Sepsis_MODS",
    "COVID_severe", "COVID_MISC", "CRS_severe"
  )
)

levels(condition_factor) <- c(
  "Healthy Controls (n=26)",
  "COVID Minimal (n=26)",
  "CRS Minimal (n=13)",
  "Sepsis (n=35)",
  "COVID Severe (n=15)",
  "MISC (n=22)",
  "CRS Severe (n=13)"
)

# Define group colors
group_colors <- c(
  "CRS Severe (n=13)" = "#CC33FF",
  "Sepsis (n=35)" = "#E6004C",
  "MISC (n=22)" = "#FF9900",
  "COVID Severe (n=15)" = "#FFCC00",
  "COVID Minimal (n=26)" = "#33CC33",
  "CRS Minimal (n=13)" = "#33CCCC",
  "Healthy Controls (n=26)" = "#3399FF"
)

# Create column & row annotation
col_fun <- colorRamp2(c(-1, 0, 1), c("blue", "white", "red"))

ha_col <- HeatmapAnnotation(
  Condition = condition_factor,
  col = list(Condition = group_colors),
  annotation_name_side = "left",
  show_legend = TRUE
)

# Define condition levels explicitly
condition_levels <- c(
  "Healthy Controls (n=26)",
  "COVID Minimal (n=26)",
  "CRS Minimal (n=13)",
  "Sepsis (n=35)",
  "COVID Severe (n=15)",
  "MISC (n=22)",
  "CRS Severe (n=13)"
)

condition_factor <- factor(condition_factor, levels = condition_levels)

# Sort columns within each group by average NES (from blue to red)
column_order_by_nes <- unlist(lapply(levels(condition_factor), function(group) {
  group_cols <- which(condition_factor == group)
  avg_nes <- colMeans(gsva_scores_rescaled[, group_cols, drop = FALSE])
  group_cols[order(avg_nes)]  # ascending: blue to red
}))

# Reorder all inputs
gsva_scores_ordered <- gsva_scores_rescaled[, column_order_by_nes]
condition_factor_ordered <- condition_factor[column_order_by_nes]
ha_col_ordered <- ha_col[column_order_by_nes]
      
# Plot with manual order (no additional clustering to maintain in-group sorting)
ComplexHeatmap::Heatmap(gsva_scores_ordered,
    name = "NES",
    col = colorRamp2(c(-1, 0, 1), c("blue", "white", "red")),
    top_annotation = ha_col_ordered,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    column_split = condition_factor_ordered,
    cluster_column_slices = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    column_names_gp = gpar(fontsize = 12),
    row_names_gp = gpar(fontsize = 12),
    row_dend_gp = gpar(lwd = 3),
    heatmap_legend_param = list(title = "Normalized NES", legend_height = unit(4, "cm")))

## Radar graph to see overlap between Sepsis, MIS-C, and CRS Severe
library(fmsb)

# Convert GSVA matrix to long format
GSVA_df_long <- gsva_scores_ordered %>%
  as.data.frame() %>%
  t() %>% 
  as.data.frame() %>%
  mutate(Condition = condition_factor_ordered) %>%
  group_by(Condition) %>%
  summarise(across(everything(), mean)) %>%
  as.data.frame()

df_radar <- GSVA_df_long %>% 
  filter(Condition %in% c("Healthy Controls (n=26)", "Sepsis (n=35)", "MISC (n=22)", "CRS Severe (n=13)"))                        

# Extract only numeric pathway columns
pathway_values <- df_radar %>% select(-Condition)

# Create max/min rows
max_row <- apply(pathway_values, 2, max)
min_row <- apply(pathway_values, 2, min)

# Build final radar df
df_radar_final <- rbind(max_row, min_row, pathway_values)
rownames(df_radar_final) <- c("max", "min", df_radar$Condition)

# Create the radar graph
radarchart(
  df_radar_final,
  axistype = 1,
  pcol = c("#3399FF", "#E6004C", "#FF9900", "#CC33FF"),
  pfcol = c("#3399FF40", "#E6004C40", "#FF990040", "#CC33FF40"),
  plwd = 3,
  plty = 1,
  cglcol = "grey80",
  cglty = 1,
  cglwd = 0.6,
  axislabcol = "grey20",
  vlcex = 0.5,
  cex = 1.2
)

legend(
  x = 1.35, y = 1,   # move legend far to the right
  legend = rownames(df_radar_final)[3:5],
  col = c("#3399FF", "#E6004C", "#FF9900", "#CC33FF"),
  lwd = 3,
  bty = "n",
  cex = 1.4
)
