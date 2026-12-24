# =====================================================================
# 01_foundation.R  —  Part 1: Config, data loading, DE engine, dataset registry
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : First. Nothing precedes it.
# PRODUCES  : Objects: datasets, results, res_sarc/res_myo, deg_sarc, conds; tables/deg_summary.csv, tables/dataset_provenance.*
#
# NOTE: Same code as in report/rad_revised.Rmd. Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- session preamble (from the Rmd setup chunk) --------------------
options(stringsAsFactors = FALSE)
try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)  # non-ASCII plot labels on Windows
set.seed(2026)

# ---- packages ----------------------------------------------------------
# 0 Packages
.required <- c("dplyr","tidyr","readr","tibble","stringr","purrr",
               "ggplot2","ggrepel","patchwork","pheatmap","RColorBrewer","scales",
               "limma","edgeR","matrixStats","msigdbr","fgsea","decoupleR",
               "AnnotationDbi","org.Hs.eg.db")
.missing <- .required[!vapply(.required, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing)) stop("Install first: ", paste(.missing, collapse = ", "))
invisible(lapply(.required, library, character.only = TRUE))

have_geoquery <- requireNamespace("GEOquery", quietly = TRUE)
have_readxl   <- requireNamespace("readxl",   quietly = TRUE)
have_upset    <- requireNamespace("UpSetR",   quietly = TRUE)
have_ggraph   <- requireNamespace("ggraph",   quietly = TRUE) &&
                 requireNamespace("igraph",   quietly = TRUE)

# ---- config ------------------------------------------------------------
# 1 Config 
CONFIG <- list(
  seed = 2026,
  collapse_by = "maxcount", # Here duplicate gene symbols are resolved: "maxcount" | "maxvar"
  de   = list(fdr = 0.05, lfc = 1), # DEG-calling thresholds
  gsea = list(fdr_exploratory = 0.25, minSize = 15, maxSize = 500),
  ulm  = list(minsize = 5, lowconf = 15), # minsize excludes tiny regulons; lowconf flags small-but-kept ones
  perm = list(nperm = 1000, workers = 2, sided = "two"),  # use 100 only for a quick test run
  qc   = list(lib_frac_flag = 0.5, lib_frac_hard = 0.2),  # QC decision thresholds (fraction of median library size)
  dirs = list(tables = "tables", checkpoints = "checkpoints", plots = "plots"),
  paths = list(
    myo_counts  = "data/GSE220915_anonym_counts_hg38.tsv.gz",
    myo_blockmap= "data/GSE220915_sample_diagnosis.csv",  # optional external label map (overrides hard-coded ranges)
    sarc_111006 = "data/GSE111006_raw_counts_GRCh38.p13_NCBI.tsv",
    sarc_111010 = "data/GSE111010_raw_counts_GRCh38.p13_NCBI.tsv",
    sarc_111016 = "data/GSE111016_raw_counts_GRCh38.p13_NCBI.tsv",
    samplesheet = "data/MEMOSA_samplesheet.csv",
    mitocarta   = "data/Human.MitoCarta3.0.xls"
  )
)
set.seed(CONFIG$seed)
for (d in CONFIG$dirs) dir.create(d, showWarnings = FALSE)

# ---- helpers -----------------------------------------------------------
# 2 Shared helper functions
# Cached results carry a short tag built from the settings that affect them, so changing
# CONFIG or a dataset design never silently reuses an old result. Downloaded resources
# (collectri_net, progeny_net, pw_*) do not depend on the settings and are not tagged.
# Changing the INPUT DATA is not detected: delete checkpoints/ after replacing files in data/.
config_tag <- function() {
  designs <- if (exists("DATASETS")) lapply(DATASETS, function(d) list(deparse(d$design), d$contrasts, d$id_type))
  tmp <- tempfile(); on.exit(unlink(tmp))
  writeLines(deparse(list(CONFIG[c("seed","collapse_by","gsea","ulm")], designs)), tmp)
  substr(unname(tools::md5sum(tmp)), 1, 8)
}
ckpt_path <- function(n) {
  static <- grepl("^(collectri_net|progeny_net|pw_)", n)
  file.path(CONFIG$dirs$checkpoints, paste0(n, if (!static) paste0("_", config_tag()), ".rds"))
}
ckpt_save <- function(o, n) saveRDS(o, ckpt_path(n))
ckpt_load <- function(n) { p <- ckpt_path(n); if (file.exists(p)) readRDS(p) else NULL }

# Answers: is this gene a DEG? Used by every count/overlap chunk.
count_degs <- function(deg, fdr = CONFIG$de$fdr, lfc = CONFIG$de$lfc)
  sum(deg$adj.P.Val < fdr & abs(deg$logFC) > lfc, na.rm = TRUE)
deg_genes  <- function(deg, fdr = CONFIG$de$fdr, lfc = CONFIG$de$lfc)
  deg$gene[deg$adj.P.Val < fdr & abs(deg$logFC) > lfc]

# Per-contrast DE summary at the configured thresholds: up / down / total.
# Same FDR + |logFC| everywhere (CONFIG$de) unless a section explicitly says otherwise.
deg_summary_table <- function(results, fdr = CONFIG$de$fdr, lfc = CONFIG$de$lfc) {
  purrr::imap_dfr(results, function(res, ds) {
    purrr::imap_dfr(res$deg, function(d, contrast) {
      sig <- d$adj.P.Val < fdr & abs(d$logFC) > lfc
      data.frame(dataset = ds, contrast = contrast,
                 n_up    = sum(sig & d$logFC > 0, na.rm = TRUE),
                 n_down  = sum(sig & d$logFC < 0, na.rm = TRUE),
                 n_total = sum(sig, na.rm = TRUE))
    })
  })
}

disease_colors <- c(Sarcopenia = "#e07b39", `normal muscle` = "#4c72b0",
                    IMNM = "#dd8452", DM = "#55a868", AS = "#c44e52", IBM = "#8172b2")
dir_colors <- c(activated = "#c44e52", repressed = "#4c72b0",
                Up = "#c44e52", Down = "#4c72b0", NS = "#bdbdbd")

nice_theme <- function(b = 12) ggplot2::theme_minimal(base_size = b) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(linewidth = 0.25),
        axis.title = ggplot2::element_text(face = "bold"),
        plot.title = ggplot2::element_text(face = "bold"),
        legend.title = ggplot2::element_text(face = "bold"),
        strip.text = ggplot2::element_text(face = "bold"))

# ---- generic_loaders ---------------------------------------------------
# 3 Generic loaders (dataset-agnostic)
# 3a. Collapse probe/gene IDs to unique HGNC symbols.
# collapse_by = "maxcount" keeps the most highly expressed probe per symbol
# (most reliably measured); "maxvar" keeps the most variable.
# Exposed as a CONFIG option so the rule is documented, not buried.
collapse_to_symbol <- function(counts, keytype, collapse_by = CONFIG$collapse_by) {
  ids    <- rownames(counts)
  lookup <- if (keytype == "ENSEMBL") sub("\\..*$", "", ids) else ids
  # strip Ensembl version suffix
  sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = lookup, column = "SYMBOL",
                               keytype = keytype, multiVals = "first")
  keep   <- !is.na(sym) & sym != ""
  n_drop <- sum(!keep)
  counts <- counts[keep, , drop = FALSE]; sym <- sym[keep]
  n_ids_sym <- length(sym)
  n_multi   <- sum(table(sym) > 1) # symbols mapped by >1 id
  # Collapse-rule choice (documented, not buried): 'maxcount' keeps, per symbol,
  # the most highly expressed id -> most reliably measured, conservative against
  # low-count noisy duplicates; 'maxvar' keeps the most variable id -> maximises
  # signal but can chase outliers. maxcount is the default because these are bulk
  # libraries where read depth is a better reliability proxy than variance. The
  # collapse_sensitivity() helper below quantifies how much this choice matters.
  metric <- switch(collapse_by,
                   maxcount = rowSums(counts),
                   maxvar   = matrixStats::rowVars(counts),
                   stop("CONFIG$collapse_by must be 'maxcount' or 'maxvar'"))
  ord    <- order(metric, decreasing = TRUE)
  counts <- counts[ord, , drop = FALSE]; sym <- sym[ord]
  first  <- !duplicated(sym)
  counts <- counts[first, , drop = FALSE]; rownames(counts) <- sym[first]
  n_collapsed <- n_ids_sym - nrow(counts)      # duplicate ids discarded by collapsing
  attr(counts, "collapse_stats") <- c(n_input = length(ids), n_no_symbol = n_drop,
                                      n_multi_symbols = n_multi, n_collapsed = n_collapsed,
                                      n_symbols = nrow(counts))
  message(sprintf("[collapse_to_symbol] %d ids -> %d symbols | dropped %d (no symbol); collapsed %d duplicate ids across %d multi-mapped symbols (rule: %s)",
                  length(ids), nrow(counts), n_drop, n_collapsed, n_multi, collapse_by))
  counts
}

# Sensitivity of the duplicate-symbol collapse: does maxcount vs maxvar change which
# id represents each symbol, and does it move the aggregate expression? Reports the
# fraction of symbols with an identical representative and the Spearman correlation
# of per-symbol mean expression between the two rules.
collapse_sensitivity <- function(files, id_type) {
  if (identical(id_type, "SYMBOL")) {
    cat("[collapse_sensitivity] id_type=SYMBOL: no collapsing needed\n"); return(invisible(NULL))
  }
  raw <- do.call(cbind, lapply(files, function(f)
    as.matrix(read.delim(f, row.names = 1, check.names = FALSE))))
  a <- collapse_to_symbol(raw, id_type, "maxcount")
  b <- collapse_to_symbol(raw, id_type, "maxvar")
  sh <- intersect(rownames(a), rownames(b))
  same_rep <- mean(vapply(sh, function(g) identical(unname(a[g, ]), unname(b[g, ])), logical(1)))
  rho <- suppressWarnings(cor(rowMeans(a[sh, ]), rowMeans(b[sh, ]), method = "spearman"))
  cat(sprintf("[collapse_sensitivity] %s: %d shared symbols | identical representative for %.1f%% | Spearman(mean expr) = %.4f\n",
              id_type, length(sh), 100 * same_rep, rho))
  invisible(list(same_rep = same_rep, rho = rho, n = length(sh)))
}

# 3b. Read one or many count matrices and merge on shared genes, then collapse.
# Using intersect() (not identical-rownames) makes it robust to any GEO matrices
# not just the pre-aligned NCBI ones.
load_counts <- function(files, id_type = c("ENSEMBL","ENTREZID","SYMBOL"),
                        collapse_by = CONFIG$collapse_by) {
  id_type <- match.arg(id_type)
  mats <- lapply(files, function(f)
    as.matrix(read.delim(f, row.names = 1, check.names = FALSE)))
  if (length(mats) > 1) {
    common_g <- Reduce(intersect, lapply(mats, rownames))
    stopifnot(length(common_g) > 0)
    mats <- lapply(mats, function(m) m[common_g, , drop = FALSE])
  }
  counts <- do.call(cbind, mats)
  if (id_type == "SYMBOL") counts else collapse_to_symbol(counts, id_type, collapse_by)
}

# ---- diagnosis_label_myo -----------------------------------------------
# 4 Diagnosis-label resolution for myositis
# GEO-derived labels are now PRIMARY; the hardcoded block map is a documented offline fallback only.
# This removes the silent-misalignment risk that the old script only *checked* after the fact.
try_geo_labels <- function(accession, idx) {
  if (!have_geoquery) return(NULL)
  gse <- try(GEOquery::getGEO(accession, GSEMatrix = TRUE)[[1]], silent = TRUE)
  if (inherits(gse, "try-error")) return(NULL)
  ttl   <- Biobase::pData(gse)$title
  g_idx <- as.integer(stringr::str_extract(ttl, "(?<=sample_)\\d+"))
  g_dx  <- toupper(stringr::str_extract(ttl, "[A-Za-z]+$"))
  g_map <- setNames(dplyr::recode(g_dx, NT = "normal muscle"), g_idx)
  unname(g_map[as.character(idx)])
}

resolve_myo_labels <- function(idx, spec) {
  geo <- try_geo_labels(spec$geo_accession, idx)
  blk <- spec$block_map(idx)
  if (!is.null(geo) && !anyNA(geo)) {
    # MANDATORY audit (Gate A): GEO is primary, but it MUST agree with the offline
    # block map. Disagreement means one label source is wrong -> stop rather than
    # silently mislabel samples.
    # An incomplete map must also stop: which() drops NA, so NA labels would otherwise pass.
    if (length(blk) != length(geo) || anyNA(blk))
      stop("[Gate A] Block map is incomplete. If data/GSE220915_sample_diagnosis.csv exists, ",
           "check that its columns are named sample_index and diagnosis.")
    mism <- which(geo != blk)
    if (length(mism))
      stop(sprintf("[Gate A] GEO vs block-map label MISMATCH at %d sample(s): %s. Manually verify before interpretation.",
                   length(mism), paste(idx[mism], collapse = ", ")))
    message("[labels] GEO-derived diagnosis (primary); Gate A PASS (block map agrees)")
    return(geo)
  }
  warning("[labels] GEO labels unavailable -> using UNAUDITED offline block map. ",
          "These labels are hard-coded sample-index ranges and MUST be verified before interpretation.")
  blk
}

# Optional audit: agreement between GEO labels and the offline block map.
gate_A_report <- function(idx, spec) {
  geo <- try_geo_labels(spec$geo_accession, idx)
  if (is.null(geo)) { cat("[Gate A] GEOquery unavailable — cannot audit.\n"); return(invisible(NULL)) }
  blk <- spec$block_map(idx)
  tab <- table(block_map = blk, geo_title = geo)
  diag_ok <- !anyNA(blk) && !anyNA(geo) && all(blk == geo)
  cat("[Gate A] block-map vs GEO-title cross-tab:\n"); print(tab)
  cat(if (diag_ok) "[Gate A] PASS — perfect agreement.\n"
      else "[Gate A] MISMATCH — investigate before trusting the block map.\n")
  invisible(list(table = tab, diagonal = diag_ok))
}

# ---- per_dataset_builders ----------------------------------------------
# 5 Per-dataset builders
build_meta_sarc <- function(counts, spec) {
  ss <- read.csv(spec$meta_file)
  ss <- ss[!duplicated(ss$bio_sample), ]; rownames(ss) <- ss$bio_sample
  common <- intersect(colnames(counts), rownames(ss))
  stopifnot(length(common) == ncol(counts))
  meta <- ss[common, ]
  meta$cohort_center <- factor(meta$cohort_center)
  meta$age           <- as.numeric(meta$age)
  meta$group         <- factor(meta$group)
  list(counts = counts[, common, drop = FALSE], meta = meta)
}

build_meta_myo <- function(counts, spec) {
  idx <- as.integer(sub("sample_", "", colnames(counts)))
  dx  <- resolve_myo_labels(idx, spec)
  meta <- data.frame(sample_id = colnames(counts),
                     diagnosis  = factor(dx, levels = spec$diag_levels),
                     row.names  = colnames(counts))
  stopifnot(!anyNA(meta$diagnosis))
  list(counts = counts, meta = meta)
}

# ---- dataset_registry --------------------------------------------------
# 6 DATASET Registry - add a disease = add an entry here.
# Design asymmetry across datasets is driven by AVAILABLE METADATA, not by choice:
#   * SARCOPENIA pools 3 cohorts, so cohort_center + age exist and are real
#     confounders that MUST be adjusted for;
#   * MYOSITIS ships only a diagnosis label per sample - no centre or
#     age columns exist - so those terms cannot be modelled. The design reflects the
#     data that exists; this asymmetry is restated in the Limitations section.
DATASETS <- list(

  sarcopenia = list(
    label        = "Sarcopenia (GSE111006/010/016)",
    counts_files = with(CONFIG$paths, c(sarc_111006, sarc_111010, sarc_111016)),
    id_type      = "ENTREZID",
    meta_file    = CONFIG$paths$samplesheet,
    meta_builder = build_meta_sarc,
    group_col    = "group",
    design       = ~ 0 + group + cohort_center + age,
    contrasts    = c(Sarcopenia_vs_Healthy  = "groupsarcopenia - grouphealthy",
                     LowMass_vs_Healthy      = "grouplow_muscle_mass_only - grouphealthy",
                     LowStrength_vs_Healthy  = "grouplow_strength_or_perf_only - grouphealthy"),
    batch        = list(col = "cohort_center", covar = "age")
  ),

  myositis = list(
    label         = "Myositis (GSE220915)",
    counts_files  = CONFIG$paths$myo_counts,
    id_type       = "ENSEMBL",
    meta_builder  = build_meta_myo,
    group_col     = "diagnosis",
    geo_accession = "GSE220915",
    diag_levels   = c("normal muscle","IMNM","DM","AS","IBM"),
    # Offline diagnosis map for GSE220915. PROVENANCE: sample order follows the GEO
    # series matrix; the index ranges below were transcribed from the study sample
    # table. This hard-coded block is a DOCUMENTED FALLBACK only -- if the external
    # file data/GSE220915_sample_diagnosis.csv (columns: sample_index,diagnosis)
    # exists it takes precedence, keeping the mapping version-controlled, not in code.
    block_map     = function(idx) {
      ext <- CONFIG$paths$myo_blockmap
      if (!is.null(ext) && file.exists(ext)) {
        tab <- utils::read.csv(ext)
        if (!all(c("sample_index","diagnosis") %in% names(tab)))
          stop("[labels] ", ext, " must have columns sample_index and diagnosis")
        dx  <- setNames(as.character(tab$diagnosis), as.character(tab$sample_index))
        return(unname(dx[as.character(idx)]))
      }
      dx <- rep(NA_character_, 165)
      dx[1:44]<-"IMNM"; dx[45:60]<-"IBM"; dx[61:78]<-"AS"; dx[79:96]<-"DM"
      dx[97:129]<-"normal muscle"; dx[130:143]<-"DM"; dx[144:153]<-"IMNM"; dx[154:165]<-"DM"
      dx[idx]
    },
    design    = ~ 0 + diagnosis,
    contrasts = c(IMNM_vs_Control = "diagnosisIMNM - diagnosisnormal.muscle",
                  DM_vs_Control   = "diagnosisDM - diagnosisnormal.muscle",
                  AS_vs_Control   = "diagnosisAS - diagnosisnormal.muscle",
                  IBM_vs_Control  = "diagnosisIBM - diagnosisnormal.muscle"),
    batch     = NULL
  )
)

# Global condition order used across figures (derived, not hardcoded twice).
conds <- c("Sarcopenia","IMNM","DM","AS","IBM")

# ---- orchestrators -----------------------------------------------------
# 7 Orchestrators - load and process any registry entry identically
build_dataset <- function(name, spec = DATASETS[[name]]) {
  ck <- ckpt_load(paste0("dataset_", name)); if (!is.null(ck)) return(ck)
  counts <- load_counts(spec$counts_files, spec$id_type)
  built  <- spec$meta_builder(counts, spec)
  stopifnot(identical(colnames(built$counts), rownames(built$meta)))
  out <- c(built, list(spec = spec, name = name))
  ckpt_save(out, paste0("dataset_", name)); out
}

# Thresholds/behaviour come from spec+CONFIG. 
# save.plot=TRUE stores the mean-variance data so QC can render it.

process_dataset <- function(ds) {
  counts <- ds$counts; meta <- ds$meta; spec <- ds$spec
  design <- model.matrix(spec$design, data = meta); colnames(design) <- make.names(colnames(design))
  dge  <- edgeR::DGEList(counts = counts)
  keep <- edgeR::filterByExpr(dge, design = design)
  dge  <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  message(sprintf("[%s] genes after filterByExpr: %d / %d", spec$label, sum(keep), length(keep)))
  v   <- limma::voomWithQualityWeights(dge, design, normalize.method = "none",
                                       plot = FALSE, save.plot = TRUE)
  cm  <- limma::makeContrasts(contrasts = unname(spec$contrasts), levels = design)
  colnames(cm) <- names(spec$contrasts)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design), cm))
  deg <- lapply(setNames(colnames(cm), colnames(cm)), function(co)
    limma::topTable(fit, coef = co, number = Inf, sort.by = "none") |>
      tibble::rownames_to_column("gene"))
  logcpm_viz <- v$E
  if (!is.null(spec$batch)) {
    keepf <- all.vars(spec$design)[1] # variable of interest to preserve
    logcpm_viz <- limma::removeBatchEffect(
      v$E, batch = meta[[spec$batch$col]],
      covariates = if (!is.null(spec$batch$covar)) meta[[spec$batch$covar]] else NULL,
      design = model.matrix(reformulate(keepf), data = meta))
  }
  list(design = design, dge = dge, v = v, fit = fit, deg = deg,
       logcpm = v$E, logcpm_viz = logcpm_viz, contrasts = colnames(cm), spec = spec)
}

# ---- run_setup ---------------------------------------------------------
# 8 Run every dataset through the same engine (registry-driven)
datasets <- lapply(setNames(names(DATASETS), names(DATASETS)), build_dataset)
results  <- lapply(names(datasets), function(nm) {
  r <- ckpt_load(paste0("res_", nm))
  if (is.null(r)) { r <- process_dataset(datasets[[nm]]); ckpt_save(r, paste0("res_", nm)) }
  r
})
names(results) <- names(datasets)

# Named handles for the datasets/results used in later sections
res_sarc <- results$sarcopenia
res_myo  <- results$myositis
sarc     <- datasets$sarcopenia
myo      <- datasets$myositis
deg_sarc <- res_sarc$deg$Sarcopenia_vs_Healthy

# ---- dataset_provenance ------------------------------------------------
dataset_provenance <- function() {
  static <- list(
    sarcopenia = list(accession  = "GSE111006 / GSE111010 / GSE111016",
                      platform   = "bulk RNA-seq, GRCh38.p13 (NCBI raw counts, ENTREZ)",
                      comparison = "sarcopenia & sub-phenotypes vs healthy",
                      harmonisation = "3 cohorts merged on shared genes, symbol-collapsed",
                      batch      = "cohort_center (+ age covariate)"),
    myositis   = list(accession  = "GSE220915",
                      platform   = "bulk RNA-seq, hg38 (Ensembl)",
                      comparison = "IMNM / DM / AS / IBM vs normal muscle",
                      harmonisation = "single cohort, 4 subtypes (no centre/age metadata)",
                      batch      = "none available"))
  do.call(rbind, lapply(names(datasets), function(nm) {
    d <- datasets[[nm]]; st <- static[[nm]]
    data.frame(dataset = d$spec$label, accession = st$accession,
               n_samples = ncol(d$counts), n_genes = nrow(d$counts),
               platform = st$platform, comparison = st$comparison,
               harmonisation = st$harmonisation, batch = st$batch)
  }))
}
knitr::kable(dataset_provenance(), caption = "Dataset provenance (sample/gene counts computed post symbol-collapse).")

# ---- collapse_sensitivity_run ------------------------------------------
# Identifier-collapsing sensitivity: maxcount vs maxvar, per dataset.
invisible(lapply(names(DATASETS), function(nm)
  collapse_sensitivity(DATASETS[[nm]]$counts_files, DATASETS[[nm]]$id_type)))

# ---- deg_summary -------------------------------------------------------
knitr::kable(deg_summary_table(results),
             caption = sprintf("DEGs per contrast (BH FDR < %.2f, |log2FC| > %g)", CONFIG$de$fdr, CONFIG$de$lfc))

