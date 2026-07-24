# =====================================================================
# 00_download_data.R  —  fetch raw inputs into data/. Run once.
# Makes the repo self-bootstrapping (no local files required).
# =====================================================================
dir.create("data", showWarnings = FALSE)
stopifnot(requireNamespace("GEOquery", quietly = TRUE))

# --- Sarcopenia (MEMOSA): GSE111006 / 010 / 016 NCBI raw-count tables ---
for (acc in c("GSE111006","GSE111010","GSE111016")) {
  message("Downloading ", acc, " ...")
  GEOquery::getGEOSuppFiles(acc, baseDir = "data", makeDirectory = FALSE)
}
# Rename the downloaded NCBI count files to match CONFIG$paths in R/01_foundation.R, e.g.
#   data/GSE111006_raw_counts_GRCh38.p13_NCBI.tsv   (010, 016 likewise)

# --- Myositis: GSE220915 (estimated counts, hg38, in supplementary) ---
message("Downloading GSE220915 ...")
GEOquery::getGEOSuppFiles("GSE220915", baseDir = "data", makeDirectory = FALSE)
# Rename to  data/GSE220915_anonym_counts_hg38.tsv.gz

# --- Manual inputs ---------------------------------------------------
#  data/MEMOSA_samplesheet.csv           : phenotype / cohort / age / sex (from study records)
#  data/Human.MitoCarta3.0.xls           : https://www.broadinstitute.org/mitocarta
#  data/GSE220915_sample_diagnosis.csv   : OPTIONAL external label map (columns: idx,diagnosis).
#                                          If absent, labels come from GEO titles (primary) and are
#                                          audited against the hard-coded block map (Gate A stops on mismatch).
message("Place MEMOSA_samplesheet.csv and Human.MitoCarta3.0.xls in data/. ",
        "Myositis diagnosis labels are pulled from GEO titles and audited (Gate A).")
