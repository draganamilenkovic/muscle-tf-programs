# =====================================================================
# 06_functional_extra.R  —  Part 5b: leading-edge, PROGENy, TF dot plot, table export
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 05_functional.R (needs enr, tf_long)
# PRODUCES  : Object: prog. Figures: OXPHOS leading-edge, PROGENy activity, TF dot plot. Writes tables/ supplementary files.
#
# NOTE: Extracted verbatim from rad_revised.Rmd (code unchanged). Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- leading_edge ------------------------------------------------------
# 1 Leading edge genes for a pathway
pathway_leading_edge <- function(pathway = "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                                 min_diseases = 4) {
  hm   <- get_hallmark(); stopifnot(pathway %in% names(hm))
  degs <- deg_by_condition()
  le <- lapply(degs, function(d) {
    r  <- sort(setNames(d$t, d$gene), decreasing = TRUE); r <- r[!is.na(r)]
    fg <- fgsea::fgsea(hm[pathway], r, minSize = 10, maxSize = 1500, eps = 0)
    fg$leadingEdge[[1]]
  })
  freq <- sort(table(unlist(le)), decreasing = TRUE)
  core <- names(freq)[freq >= min_diseases]
  mat  <- sapply(degs, function(d) setNames(d$logFC, d$gene)[core])
  message(sprintf("[leading-edge] %s: %d genes in leading edge of >=%d/%d diseases",
                  pathway, length(core), min_diseases, length(degs)))
  list(core = core, freq = freq, logFC = mat)
}
 
plot_leading_edge <- function(le, title = "OXPHOS leading-edge drivers (logFC)") {
  m <- le$logFC[, conds, drop = FALSE]
  m <- m[order(rowMeans(m)), , drop = FALSE]
  lim <- max(abs(m), na.rm = TRUE)
  pheatmap::pheatmap(m, cluster_rows = FALSE, cluster_cols = FALSE,
                     color = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdBu")))(100),
                     breaks = seq(-lim, lim, length.out = 101),
                     main = title, fontsize_row = 7)
}

# ---- progen_signalling -------------------------------------------------
# 2 PROGENy signalling pathway activity
get_progeny <- function() cache_or("progeny_net", function()
  decoupleR::get_progeny(organism = "human", top = 500))
 
build_t_matrix <- function() {
  degs   <- deg_by_condition()
  common <- Reduce(intersect, lapply(degs, function(d) d$gene))
  m <- sapply(degs, function(d) setNames(d$t, d$gene)[common])
  m[, conds, drop = FALSE]
}
 
run_progeny <- function() {
  net <- get_progeny(); tm <- build_t_matrix()
  decoupleR::run_mlm(mat = tm, network = net, .source = "source",
                     .target = "target", .mor = "weight", minsize = 5) |>
    dplyr::filter(statistic == "mlm") |>
    dplyr::mutate(condition = factor(condition, levels = conds),
                  adj_p = p.adjust(p_value, "BH"))
}
 
plot_progeny <- function(prog) {
  lim <- max(abs(prog$score), na.rm = TRUE)
  prog$source <- factor(prog$source, levels = rev(sort(unique(prog$source))))
  ggplot(prog, aes(condition, source, fill = score)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(adj_p < 0.05, "*", "")), vjust = .78, size = 5) +
    scale_fill_gradient2(low = "#4c72b0", mid = "white", high = "#c44e52",
                         midpoint = 0, limits = c(-lim, lim), name = "activity") +
    labs(title = "PROGENy signalling-pathway activity",
         subtitle = "Red = activated; * = FDR<0.05. Immune pathways should split myositis from sarcopenia",
         x = NULL, y = NULL) +
    nice_theme() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
}

# ---- tf_dotplot --------------------------------------------------------
# 3 Significance aware TF dot plot
FOCUS_TFS <- c("STAT1","IRF1","NFKB1","RELA","SPI1",         # immune axis
               "ESRRA","NRF1","PPARGC1A","MEF2C",            # metabolic axis
               "SP1","SMAD3","CEBPA","TP53")                 # shared / general
plot_tf_dotplot <- function(tf_long, tfs = FOCUS_TFS) {
  d <- dplyr::filter(tf_long, source %in% tfs)
  d$source <- factor(d$source, levels = rev(tfs[tfs %in% d$source]))
  lim <- max(abs(d$score), na.rm = TRUE)
  ggplot(d, aes(condition, source, color = score, size = -log10(adj_p + 1e-6))) +
    geom_point() +
    scale_color_gradient2(low = "#4c72b0", mid = "white", high = "#c44e52",
                          midpoint = 0, limits = c(-lim, lim), name = "ULM score") +
    scale_size(range = c(1, 8), name = "-log10 adj p") +
    labs(title = "TF activity (size = significance)", x = NULL, y = NULL) +
    nice_theme() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
}

# ---- supplementary -----------------------------------------------------
export_functional_tables <- function(enr, tf_long, prog = NULL) {
  enr_out <- enr |> dplyr::filter(padj < 0.25) |>
    dplyr::mutate(leadingEdge = vapply(leadingEdge, function(x) paste(x, collapse = ","), character(1)))
  utils::write.table(enr_out, file.path(CONFIG$dirs$tables, "enrichment_significant.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(tf_long, file.path(CONFIG$dirs$tables, "tf_activity_all_conditions.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  if (!is.null(prog))
    utils::write.table(prog, file.path(CONFIG$dirs$tables, "progeny_activity.tsv"),
                       sep = "\t", quote = FALSE, row.names = FALSE)
  message("[export] wrote enrichment / TF / PROGENy tables to ", CONFIG$dirs$tables, "/")
}

# ---- functional_extra --------------------------------------------------
le <- pathway_leading_edge("HALLMARK_OXIDATIVE_PHOSPHORYLATION", min_diseases = 4)
plot_leading_edge(le)

prog <- run_progeny()
plot_progeny(prog)

plot_tf_dotplot(tf_long)

export_functional_tables(enr, tf_long, prog)

