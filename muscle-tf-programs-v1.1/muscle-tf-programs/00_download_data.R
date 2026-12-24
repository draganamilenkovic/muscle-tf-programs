# =====================================================================
# 00_download_data.R  -  fetch the public inputs into data/. Run once.
# =====================================================================
dir.create("data", showWarnings = FALSE)
stopifnot(requireNamespace("GEOquery", quietly = TRUE))
options(timeout = max(600, getOption("timeout")))

# --- Sarcopenia (MEMOSA): NCBI-generated raw counts ---------------------
# These are the counts computed by NCBI, not the authors' own supplementary files.
for (acc in c("GSE111006", "GSE111010", "GSE111016")) {
  out <- file.path("data", paste0(acc, "_raw_counts_GRCh38.p13_NCBI.tsv"))
  if (file.exists(out)) { message(out, " already exists - skipped"); next }
  message("Downloading ", acc, " ...")
  gz <- tempfile(fileext = ".tsv.gz")
  download.file(paste0("https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=", acc,
                       "&format=file&file=", acc, "_raw_counts_GRCh38.p13_NCBI.tsv.gz"), gz, mode = "wb")
  writeLines(readLines(gz), out)
}

# --- Myositis: authors' estimated counts (supplementary file) -----------
myo <- "data/GSE220915_anonym_counts_hg38.tsv.gz"
if (!file.exists(myo)) {
  GEOquery::getGEOSuppFiles("GSE220915", baseDir = "data", makeDirectory = FALSE)
  if (!file.exists(myo))
    warning("Expected ", myo, ". Files now in data/: ", paste(list.files("data"), collapse = ", "),
            ". Rename the counts file to match.")
}

# --- Sarcopenia sample sheet, built from the public GEO annotation ------
# GEO lists sarcopenia status and age for every sample. Low muscle mass and low
# strength/performance are listed for GSE111006 and GSE111010 only, so in GSE111016
# every non-sarcopenic sample is assigned to "healthy".
sheet <- "data/MEMOSA_samplesheet.csv"
if (!file.exists(sheet)) {
  cohorts <- c(GSE111006 = "HSS", GSE111010 = "JSS", GSE111016 = "SSS")
  one <- function(acc) {
    p   <- Biobase::pData(GEOquery::getGEO(acc, GSEMatrix = TRUE, getGPL = FALSE)[[1]])
    get <- function(field) {
      x <- p[[paste0(field, ":ch1")]]
      if (is.null(x)) rep(NA_character_, nrow(p)) else trimws(x)
    }
    status <- get("sarcopenia status")
    mass   <- get("low muscle mass")
    perf   <- get("low muscle strength and/or low physical performance")
    group  <- ifelse(status == "yes", "sarcopenia",
              ifelse(mass %in% "yes", "low_muscle_mass_only",
              ifelse(perf %in% "yes", "low_strength_or_perf_only", "healthy")))
    data.frame(bio_sample = p$geo_accession, series = acc, cohort_center = cohorts[[acc]],
               age = as.numeric(get("age (yr)")), sex = tolower(get("Sex")), group = group)
  }
  ss <- do.call(rbind, lapply(names(cohorts), one))
  stopifnot(nrow(ss) == 119, !anyNA(ss[c("age", "sex", "group")]))
  write.csv(ss, sheet, row.names = FALSE)
  print(table(ss$cohort_center, ss$group))
}

# --- MitoCarta 3.0 (optional gene sets) ---------------------------------
mito <- "data/Human.MitoCarta3.0.xls"
if (!file.exists(mito))
  try(download.file("https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls",
                    mito, mode = "wb"))

# --- Report -------------------------------------------------------------
need <- c("data/GSE111006_raw_counts_GRCh38.p13_NCBI.tsv", "data/GSE111010_raw_counts_GRCh38.p13_NCBI.tsv",
          "data/GSE111016_raw_counts_GRCh38.p13_NCBI.tsv", myo, sheet, mito)
for (f in need) message(if (file.exists(f)) "found:   " else "MISSING: ", f)
