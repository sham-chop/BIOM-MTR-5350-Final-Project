## BIOM-MTR-5350-Final-Project
BIOM/MTR 5350 final project analyzing proteomic data from pediatric sepsis, MIS-C, and CAR-T cytokine release syndrome

# Background
This study addresses an important problem in precision critical care: how to interpret systemic inflammation across overlapping clinical syndromes. Pediatric sepsis, MIS-C, and cytokine release syndrome after CAR-T therapy are distinct clinical entities, yet in the intensive care setting they converge on shock, organ dysfunction, and systemic hyperinflammation. As biomarker-guided endotyping and immunomodulatory strategies move closer to clinical implementation, it is essential to determine whether these clinical syndromes reflect a common inflammatory state or distinct host-response programs.

# Contents
- "install_packages.R" - install packages before running "Olinking_Final.R"
- "Olinking_FINAL.R" - full analysis script
- "README.md" - this file

# Data
Proteomic and clinical data were obtained from each of the parent studies with approval by the CHOP IRB. Proteomic data were generated using Olink Explore 1536/384 and Olink Immuno-Oncology 96 Target panels. Data are stored in CoCalc in P00_Final_Project_Data/.
- "final_df_meta_FINAL.csv" - protein NPX values and clinical metadata
- "olink_data_labels.csv" - protein labels

# Analysis steps
1. Load and clean data (exclude IL6 and IL6R a priori, select peak timepoint)
2. ssGSVA scores for MSigDB Hallmark immune pathways
3. KWallis and Dunn post-hoc tests across conditions
4. Heatmap of immune pathways across conditions
5. Radar plot comparing high severity conditions with healthy

# Display item
Figure 1 (multipanel with A depicting the heatmap and B depicting the radar plot).

# How to run
Load and run in CoCalc (R 4.5.2) from the folder containing the script: Rscript Olinking_FINAL.R

# Required R packages
tidyverse, GSVA, msigdbr, rstatix, writexl, ComplexHeatmap, circlize, fmsb
