# =====================================================================
# 03_trend.R  —  Part 3: Sarcopenia severity-gradient (dose-response)
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 01_foundation.R (+02 optional)
# PRODUCES  : Trend test, module dose-response, trend heatmap, Hallmark trend GSEA, mass-vs-strength sub-phenotype scatter.
#
# NOTE: Same code as in report/rad_revised.Rmd. Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- severity_map ------------------------------------------------------
# 0 Ordinal severity map
# declarative — belongs conceptually in the registry;
# healthy=0, single deficit=1, both mass+function=2.
SARC_SEVERITY <- c(healthy = 0,
                   low_muscle_mass_only = 1,
                   low_strength_or_perf_only = 1,
                   sarcopenia = 2)
SARC_ORDER <- c("healthy","low_muscle_mass_only","low_strength_or_perf_only","sarcopenia")
 
# Cached Hallmark fetch (centralised properly in Part 5.
# Local copy so Part 3 runs alone)
get_hallmark <- function() {
  h <- ckpt_load("pw_hallmark")
  if (is.null(h)) {
    hm <- msigdbr::msigdbr(species = "Homo sapiens", db_species = "HS", collection = "H")
    h  <- split(hm$gene_symbol, hm$gs_name); ckpt_save(h, "pw_hallmark")
  }
  h
}

# ---- trend_test --------------------------------------------------------
# 1 Trend test
run_trend <- function(name = "sarcopenia",
                      severity_map = SARC_SEVERITY,
                      adjust = c("cohort_center","age")) {
  ds <- datasets[[name]]; meta <- ds$meta
  sev  <- severity_map[as.character(meta[[ds$spec$group_col]])]
  keep <- !is.na(sev)
  for (a in adjust) keep <- keep & !is.na(meta[[a]])
  meta   <- droplevels(meta[keep, , drop = FALSE])
  counts <- ds$counts[, keep, drop = FALSE]
  meta$severity <- as.numeric(sev[keep])
 
  design <- model.matrix(reformulate(c("severity", adjust)), data = meta)
  dge  <- edgeR::DGEList(counts)
  k    <- edgeR::filterByExpr(dge, design = design)
  dge  <- edgeR::calcNormFactors(dge[k, , keep.lib.sizes = FALSE])
  v    <- limma::voomWithQualityWeights(dge, design, plot = FALSE)
  fit  <- limma::eBayes(limma::lmFit(v, design))
  tt   <- limma::topTable(fit, coef = "severity", number = Inf, sort.by = "none") |>
            tibble::rownames_to_column("gene")
  message(sprintf("[trend] %d samples across severity {%s}; %d genes tested",
                  ncol(counts), paste(sort(unique(meta$severity)), collapse = ","), nrow(tt)))
  list(tt = tt, v = v, meta = meta, logcpm = v$E,
       group_col = ds$spec$group_col, order = intersect(SARC_ORDER, levels(meta[[ds$spec$group_col]])))
}
 
trend_summary <- function(tr, fdr = CONFIG$de$fdr) {
  sig <- tr$tt[tr$tt$adj.P.Val < fdr, ]
  cat(sprintf("Trend genes at FDR<%.2f: %d  (up-with-severity %d / down %d)\n",
              fdr, nrow(sig), sum(sig$logFC > 0), sum(sig$logFC < 0)))
  cat("Note: 'logFC' here = change in log2-CPM per severity step (slope), not a two-group fold-change.\n")
  invisible(sig)
}

# ---- sarc_module_score -------------------------------------------------
# 2 Per sample module score - mean z-scored expression over a gene set
module_score <- function(logcpm, genes) {
  g <- intersect(genes, rownames(logcpm)); if (!length(g)) return(rep(NA, ncol(logcpm)))
  z <- t(scale(t(logcpm[g, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

# ---- dose_response -----------------------------------------------------
# 3 Dose response of biological modules across the ordered groups
# OXPOS should decline monotonically (the shared metabolic axis)
# Antrophy should rise. 
plot_dose_response <- function(tr,
                               sets = NULL) {
  hm <- get_hallmark()
  if (is.null(sets)) sets <- list(
    OXPHOS       = hm[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]],
    Atrophy_UPS  = MARKER_SETS$atrophy$genes,
    Immune       = MARKER_SETS$immune$genes,
    FattyAcidOx  = hm[["HALLMARK_FATTY_ACID_METABOLISM"]])
  grp <- factor(tr$meta[[tr$group_col]], levels = tr$order)
  df <- purrr::imap_dfr(sets, function(g, nm)
    data.frame(set = nm, group = grp, score = module_score(tr$logcpm, g)))
  df$set <- factor(df$set, levels = names(sets))
  ggplot(df, aes(group, score, fill = group)) +
    geom_boxplot(alpha = .8, outlier.size = .5) +
    stat_summary(fun = median, geom = "line", aes(group = 1), colour = "grey20", linewidth = .6) +
    facet_wrap(~ set, scales = "free_y") +
    labs(title = "Module dose-response across sarcopenia severity",
         subtitle = "OXPHOS/fatty-acid expected to decline. atrophy expected to rise",
         x = NULL, y = "Module score (mean z)") +
    nice_theme() + theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
}

# ---- trend_gene_heatmap ------------------------------------------------
# 4 Trend gene heatmap - top |t| genes, mean z per ordered group.
plot_trend_heatmap <- function(tr, n = 40) {
  top <- tr$tt |> dplyr::arrange(dplyr::desc(abs(t))) |> dplyr::slice_head(n = n) |> dplyr::pull(gene)
  grp <- factor(tr$meta[[tr$group_col]], levels = tr$order)
  z   <- t(scale(t(tr$logcpm[top, , drop = FALSE])))
  grp_mean <- sapply(levels(grp), function(g) rowMeans(z[, grp == g, drop = FALSE]))
  pheatmap::pheatmap(grp_mean, cluster_cols = FALSE, clustering_method = "ward.D2",
                     color = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdBu")))(100),
                     main = sprintf("Top %d trend genes (mean z by severity group)", n),
                     fontsize_row = 7)
}

# ---- run_trend_gsea ----------------------------------------------------
# 5 Pathway level trend - GSEA on the trend t-ranked list
# Adds MitoCarta too.
run_trend_gsea <- function(tr, fdr = CONFIG$gsea$fdr_exploratory, plot = TRUE) {
  hm <- get_hallmark()
  sets <- hm
  if (file.exists(CONFIG$paths$mitocarta) && have_readxl) {
    mc <- readxl::read_excel(CONFIG$paths$mitocarta, sheet = "A Human MitoCarta3.0")
    sets[["MITOCARTA_ALL"]] <- unique(mc$Symbol)
  }
  r  <- sort(setNames(tr$tt$t, tr$tt$gene), decreasing = TRUE); r <- r[!is.na(r)]
  gs <- fgsea::fgsea(sets, r, minSize = CONFIG$gsea$minSize, maxSize = CONFIG$gsea$maxSize, eps = 0) |>
        tibble::as_tibble() |> dplyr::arrange(padj)
  if (plot) {
    sig <- gs |> dplyr::filter(padj < fdr) |>
      dplyr::mutate(pathway = gsub("HALLMARK_", "", pathway),
                    pathway = factor(pathway, levels = pathway[order(NES)]),
                    dir = ifelse(NES > 0, "Up with severity", "Down with severity"))
    print(ggplot(sig, aes(NES, pathway, fill = dir)) + geom_col(alpha = .9) + geom_vline(xintercept = 0) +
      scale_fill_manual(values = c(`Up with severity` = "#c44e52", `Down with severity` = "#4c72b0"), name = NULL) +
      labs(title = "Hallmark trend across sarcopenia severity", x = "NES (severity trend)", y = NULL) +
      nice_theme())
  }
  gs
}

# ---- compare_subphenotypes ---------------------------------------------
# 6 Sub-phenotype dissection
compare_subphenotypes <- function(res = res_sarc, lfc = CONFIG$de$lfc, label_n = 12) {
  mass <- res$deg$LowMass_vs_Healthy;  str <- res$deg$LowStrength_vs_Healthy
  m <- dplyr::inner_join(
    dplyr::select(mass, gene, lfc_mass = logFC, p_mass = adj.P.Val),
    dplyr::select(str,  gene, lfc_str  = logFC, p_str  = adj.P.Val), by = "gene")
  m$class <- dplyr::case_when(
    abs(m$lfc_mass) > lfc & abs(m$lfc_str) > lfc & sign(m$lfc_mass) == sign(m$lfc_str) ~ "shared",
    abs(m$lfc_mass) > lfc & abs(m$lfc_str) <= lfc ~ "mass-specific",
    abs(m$lfc_str)  > lfc & abs(m$lfc_mass) <= lfc ~ "strength-specific",
    abs(m$lfc_mass) > lfc & abs(m$lfc_str) > lfc & sign(m$lfc_mass) != sign(m$lfc_str) ~ "divergent",
    TRUE ~ "ns")
  r <- cor(m$lfc_mass, m$lfc_str, method = "spearman", use = "complete.obs")
  cat(sprintf("Mass-axis vs strength-axis logFC Spearman r = %.2f\n", r))
  print(table(m$class))
  lab <- m |> dplyr::filter(class != "ns") |>
    dplyr::mutate(mag = abs(lfc_mass) + abs(lfc_str)) |>
    dplyr::slice_max(mag, n = label_n)
  pal <- c(shared = "#8172b2", `mass-specific` = "#c44e52",
           `strength-specific` = "#55a868", divergent = "#e07b39", ns = "grey85")
  ggplot(m, aes(lfc_mass, lfc_str, color = class)) +
    geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(size = 1, alpha = .5) +
    ggrepel::geom_text_repel(data = lab, aes(label = gene), size = 2.8, max.overlaps = 20) +
    scale_color_manual(values = pal, name = NULL) +
    labs(title = "Muscle-mass axis vs strength axis",
         subtitle = sprintf("Each gene's logFC vs healthy, Spearman r = %.2f", r),
         x = "logFC  Low-mass vs Healthy", y = "logFC  Low-strength vs Healthy") +
    nice_theme()
}

# ---- trend -------------------------------------------------------------
tr <- run_trend()               # ordinal severity trend test
trend_summary(tr)
utils::write.table(tr$tt, file.path(CONFIG$dirs$tables, "sarcopenia_severity_trend_genes.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)
plot_dose_response(tr)          # OXPHOS/fatty-acid down, atrophy up across severity
plot_trend_heatmap(tr, n = 40)  # monotonic gradients
run_trend_gsea(tr)              # pathway-level trend (+ MitoCarta if present)
compare_subphenotypes()         # mass axis vs strength axis

