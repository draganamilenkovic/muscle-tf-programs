# =====================================================================
# setup.R  —  one-time environment setup. Run once:  source("setup.R")
# =====================================================================

# 1) Reproducibility: lock package versions with renv (recommended).
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
#   renv::init()        # first time: create project library + renv.lock
#   renv::snapshot()    # after a clean run: freeze exact versions (commit renv.lock)
#   renv::restore()     # a collaborator reproduces the environment

# 2) CRAN packages
cran <- c("dplyr","tidyr","readr","tibble","stringr","purrr",
          "ggplot2","ggrepel","patchwork","pheatmap","RColorBrewer","scales",
          "matrixStats","statmod","msigdbr","readxl","knitr","rmarkdown",
          "UpSetR","igraph","ggraph","future","future.apply","BiocManager","renv")
new_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(new_cran)) install.packages(new_cran)

# 3) Bioconductor packages
bioc <- c("limma","edgeR","fgsea","decoupleR","OmnipathR","AnnotationDbi","org.Hs.eg.db","GEOquery")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
new_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

# 4) Optional: MuSiC (GitHub only) for reference-based deconvolution.
#    The pipeline uses a reference-free marker score by default, so this is optional.
# if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
# remotes::install_github("xuranw/MuSiC")

message("Setup done. Next: source('00_download_data.R'), then source('run_all.R') or knit the report.")
