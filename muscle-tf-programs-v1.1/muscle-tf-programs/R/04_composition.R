# =====================================================================
# 04_composition.R  —  Part 4: Cell-composition estimation + confounder sensitivity
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 01_foundation.R
# PRODUCES  : Immune scores, immune-vs-OXPHOS, metabolic-axis NES before/after immune adjustment (the robustness result).
#
# NOTE: Same code as in report/rad_revised.Rmd. Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- marker_signature --------------------------------------------------
# 0 Marker signatures
CELL_SIGNATURES <- list(
  T_cell       = c("CD3D","CD3E","CD3G","CD2","CD8A","CD8B","CD4","IL7R"),
  B_cell       = c("CD19","MS4A1","CD79A","CD79B"),
  Plasma_cell  = c("MZB1","JCHAIN","DERL3","TNFRSF17","XBP1"),
  Macrophage   = c("CD68","CD163","CSF1R","MRC1","LYZ","C1QA","C1QB"),
  NK_cell      = c("NCAM1","KLRD1","NKG7","GNLY","KLRF1"),
  Endothelial  = c("PECAM1","VWF","CDH5","CLDN5","EGFL7"),
  Fibro_adipo  = c("COL1A1","COL1A2","LUM","PDGFRA","DCN","APOD"),
                  # fibro-adipogenic (fat/fibrosis)
  Myofiber     = c("ACTA1","MYH1","MYH2","TTN","CKM","MYL1","NEB")
)
IMMUNE_TYPES <- c("T_cell","B_cell","Plasma_cell","Macrophage","NK_cell")
 
# self-contained module score (mean z over a gene set),
# so this file doesn't depend on trend.R being sourced.
.mod_score <- function(logcpm, genes) {
  g <- intersect(genes, rownames(logcpm)); if (!length(g)) return(rep(NA_real_, ncol(logcpm)))
  z <- t(scale(t(logcpm[g, , drop = FALSE]))); z[is.na(z)] <- 0
  colMeans(z)
}

# ---- per_sample_scores -------------------------------------------------
# 1 Per sample cell type scores + an aggregate immune-infiltration score
cell_scores <- function(res, sigs = CELL_SIGNATURES) {
  sc <- vapply(sigs, function(g) .mod_score(res$logcpm, g), numeric(ncol(res$logcpm)))
  rownames(sc) <- colnames(res$logcpm)
  as.data.frame(sc)
}
 
immune_score <- function(sc, types = IMMUNE_TYPES)
  rowMeans(sc[, intersect(types, colnames(sc)), drop = FALSE])
 
# convenience: scores for every dataset in one call
cell_scores_all <- function() lapply(results, cell_scores)

# ---- plot_composition --------------------------------------------------
# 2 Visualise composition + motivate the adjustment
# (a) immune score by group — should be high in myositis subtypes;
# (b) immune vs OXPHOS module score — expect NEGATIVE
# (infiltrate dilutes myofiber signal) which is exactly why we must adjust.
plot_composition <- function(name, sc) {
  ds <- datasets[[name]]; res <- results[[name]]
  grp <- ds$meta[[ds$spec$group_col]]
  imm <- immune_score(sc)
  oxphos <- .mod_score(res$logcpm, get_oxphos_set())
  df1 <- data.frame(group = grp, immune = imm)
  p1 <- ggplot(df1, aes(group, immune, fill = group)) + geom_boxplot(alpha = .8, outlier.size = .5) +
    labs(title = paste0("Immune infiltration score — ", ds$spec$label), x = NULL, y = "Immune score (mean z)") +
    nice_theme() + theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
  df2 <- data.frame(immune = imm, oxphos = oxphos, group = grp)
  r <- cor(df2$immune, df2$oxphos, method = "spearman")
  p2 <- ggplot(df2, aes(immune, oxphos, color = group)) + geom_point(size = 2, alpha = .8) +
    labs(title = sprintf("Immune vs OXPHOS (Spearman r = %.2f)", r),
         subtitle = "Negative = infiltrate dilutes myofiber metabolism -> adjust for it",
         x = "Immune score", y = "OXPHOS module score") + nice_theme()
  patchwork::wrap_plots(p1, p2, nrow = 1)
}
 
get_oxphos_set <- function() {
  h <- ckpt_load("pw_hallmark")
  if (is.null(h)) { hm <- msigdbr::msigdbr(species="Homo sapiens", db_species="HS", collection="H")
                    h <- split(hm$gene_symbol, hm$gs_name); ckpt_save(h, "pw_hallmark") }
  h[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]]
}

# ---- de_adjusted -------------------------------------------------------
# 3 Re-run DE with composition covariate(s)
# The disease-vs-control contrasts keep their coefficient names, so
# spec$contrasts still apply — we only add nuisance columns.
run_de_adjusted <- function(name, add) {
  ds <- datasets[[name]]; spec <- ds$spec
  meta <- ds$meta
  add  <- add[rownames(meta), , drop = FALSE]
  meta <- cbind(meta, add)
  form <- stats::as.formula(paste(deparse(spec$design, width.cutoff = 500),
                                  "+", paste(colnames(add), collapse = " + ")))
  design <- model.matrix(form, meta); colnames(design) <- make.names(colnames(design))
  dge  <- edgeR::DGEList(ds$counts)
  keep <- edgeR::filterByExpr(dge, design = design)
  dge  <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  v    <- limma::voomWithQualityWeights(dge, design, plot = FALSE)
  cm   <- limma::makeContrasts(contrasts = unname(spec$contrasts), levels = design)
  colnames(cm) <- names(spec$contrasts)
  fit  <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, design), cm))
  lapply(setNames(colnames(cm), colnames(cm)), function(co)
    limma::topTable(fit, coef = co, number = Inf, sort.by = "none") |>
      tibble::rownames_to_column("gene"))
}

# ---- robustness_check --------------------------------------------------
# 4 Robustness Check + comparisons
# Does the metabolic axis survive composition adjustment?
# Compare OXPHOS / fatty-acid / MitoCarta NES, unadjusted vs adjusted, for every disease contrast.
# If NES stays negative & significant, the signal is not explained by immune markers alone.
# It does NOT show that the change is intrinsic to muscle fibres (fibrosis, fat, vessels, fibre type).
axis_robustness <- function(name, sc,
                            adjust_types = IMMUNE_TYPES) {
  h <- ckpt_load("pw_hallmark"); if (is.null(h)) { get_oxphos_set(); h <- ckpt_load("pw_hallmark") }
  sets <- list(OXPHOS = h[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]],
               FattyAcid = h[["HALLMARK_FATTY_ACID_METABOLISM"]])
  if (file.exists(CONFIG$paths$mitocarta) && have_readxl) {
    mc <- readxl::read_excel(CONFIG$paths$mitocarta, sheet = "A Human MitoCarta3.0")
    sets$MitoCarta <- unique(mc$Symbol)
  }
  gsea_on <- function(deg_list) purrr::imap_dfr(deg_list, function(d, co) {
    r <- sort(setNames(d$t, d$gene), decreasing = TRUE); r <- r[!is.na(r)]
    fg <- fgsea::fgsea(sets, r, minSize = 10, maxSize = 1500, eps = 0)  # NES can be NA when nearly all genes shift one way
    data.frame(contrast = co, set = fg$pathway, NES = fg$NES, padj = fg$padj)
  })
 
  add <- as.data.frame(scale(sc[, adjust_types, drop = FALSE]))   # standardized covariates
  unadj <- gsea_on(results[[name]]$deg)
  adj   <- gsea_on(run_de_adjusted(name, add))
  out <- dplyr::inner_join(
    dplyr::rename(unadj, NES_unadj = NES, padj_unadj = padj),
    dplyr::rename(adj,   NES_adj   = NES, padj_adj   = padj), by = c("contrast","set"))
  # collinearity note per contrast: how much of immune score is disease-explained
  out$name <- name
  message("[axis_robustness] adjusted for: ", paste(adjust_types, collapse = ", "))
  out
}
 
plot_axis_robustness <- function(rob) {
  long <- tidyr::pivot_longer(rob, c(NES_unadj, NES_adj),
                              names_to = "model", values_to = "NES")
  long$model <- factor(dplyr::recode(long$model, NES_unadj = "unadjusted", NES_adj = "immune-adjusted"),
                       levels = c("unadjusted","immune-adjusted"))
  ggplot(long, aes(NES, contrast, color = model)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_line(aes(group = contrast), colour = "grey75") +
    geom_point(size = 3) +
    facet_wrap(~ set) +
    scale_color_manual(values = c(unadjusted = "grey55", `immune-adjusted` = "#c44e52"), name = NULL) +
    labs(title = "Metabolic axis before vs after immune-composition adjustment",
         subtitle = "NES staying negative = signal persists after adjustment for immune markers (it can still be weaker)",
         x = "NES", y = NULL) + nice_theme()
}

# ---- music -------------------------------------------------------------
# 5 MuSiC with COARSE cell classes (to be added eventually)
run_music_coarse <- function(bulk_counts, sc_eset, coarse_col = "coarse_type") {
  if (!requireNamespace("MuSiC", quietly = TRUE))
    stop("install MuSiC (xuranw/MuSiC) to use deconvolution")
  # sc_eset must carry a COARSE label column (e.g. myofiber/immune/endo/fibro-adipo).
  MuSiC::music_prop(bulk.mtx = as.matrix(bulk_counts),
                    sc.sce  = sc_eset,
                    clusters = coarse_col,
                    samples = "sample_id")$Est.prop.weighted
}

# ---- composition -------------------------------------------------------
cs  <- cell_scores_all() # per-sample cell-type scores, both datasets
plot_composition("myositis", cs$myositis)

rob <- axis_robustness("myositis", cs$myositis)
# OXPHOS/metabolic: unadjusted vs immune-adjusted
rob$pct_change <- round(-100 * (1 - rob$NES_adj / rob$NES_unadj))  # -100 = signal gone, below -100 = sign flipped
print(rob[, c("contrast","set","NES_unadj","NES_adj","pct_change","padj_adj")])
utils::write.table(rob, file.path(CONFIG$dirs$tables, "composition_robustness.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
plot_axis_robustness(rob)

# Stricter check: also adjust for endothelial and fibro-adipogenic markers
rob_ext <- axis_robustness("myositis", cs$myositis,
                           adjust_types = c(IMMUNE_TYPES, "Endothelial", "Fibro_adipo"))
print(rob_ext[, c("contrast","set","NES_unadj","NES_adj","padj_adj")])
utils::write.table(rob_ext, file.path(CONFIG$dirs$tables, "composition_robustness_extended.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)

