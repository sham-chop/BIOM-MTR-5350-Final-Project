# install_packages.R
# Installs all R packages required by Olinking_FINAL.R for BIOM/MTR 5350 Final
# Run once before the analysis: Rscript install_packages.R

# CRAN packages
cran <- c("tidyverse", "msigdbr", "rstatix", "writexl", "circlize", "fmsb", "BiocManager")
install.packages(setdiff(cran, rownames(installed.packages())),
                 repos = "https://cloud.r-project.org")

# Bioconductor packages
bioc <- c("GSVA", "ComplexHeatmap")
BiocManager::install(setdiff(bioc, rownames(installed.packages())),
                     update = FALSE, ask = FALSE)