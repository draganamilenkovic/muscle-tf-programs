# =====================================================================
# 08_usf1.R  —  Part 7: USF1 target-gene landscape (exploratory) + sessionInfo
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 05_functional.R (needs collectri_net, results)
# PRODUCES  : USF1 target dot plot, focus-TF target-gene Jaccard overlap, sessionInfo().
#
# NOTE: Same code as in report/rad_revised.Rmd. Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- usf1_pergroup -----------------------------------------------------
summ_groups <- function(mat, groups, genes) {
  genes <- intersect(genes, rownames(mat))
  m     <- mat[genes, , drop = FALSE]
  z     <- t(scale(t(m))); z[is.na(z)] <- 0 # per-gene z across this dataset
  med   <- matrixStats::rowMedians(m)
  above <- m > med                          # each gene vs its own median
  g <- factor(as.character(groups))
  purrr::map_dfr(levels(g), function(lv) {
    j <- which(g == lv); if (!length(j)) return(NULL)
    data.frame(gene = genes, group = lv,
               meanz     = rowMeans(z[, j, drop = FALSE]),
               pct_above = 100 * rowMeans(above[, j, drop = FALSE]))
  })
}

# ---- usf1 landscape ----------------------------------------------------
usf1_landscape <- function(tf = "USF1", top_n = 20) {
  tg     <- unique(collectri_net$target[collectri_net$source == tf])
  sarc_l <- results$sarcopenia$logcpm; myo_l <- results$myositis$logcpm
  g_common <- Reduce(intersect, list(tg, rownames(sarc_l), rownames(myo_l)))
  cat(sprintf("%s targets present in both datasets: %d\n", tf, length(g_common)))
 
  sarc_part <- summ_groups(sarc_l, datasets$sarcopenia$meta$group, g_common) |>
    dplyr::filter(group %in% c("healthy","sarcopenia")) |>
    dplyr::mutate(group = dplyr::recode(group, healthy = "Healthy", sarcopenia = "Sarcopenia"))
  myo_part  <- summ_groups(myo_l, datasets$myositis$meta$diagnosis, g_common) |>
    dplyr::mutate(group = dplyr::recode(group, `normal muscle` = "Normal muscle"))
 
  dot <- dplyr::bind_rows(sarc_part, myo_part)
  col_levels <- c("Healthy","Sarcopenia","Normal muscle","IMNM","DM","AS","IBM")
  dot$group  <- factor(dot$group, levels = col_levels); dot <- dplyr::filter(dot, !is.na(group))
 
  myo_grp_mean <- sapply(split(seq_len(ncol(myo_l)), datasets$myositis$meta$diagnosis),
                         function(j) rowMeans(myo_l[g_common, j, drop = FALSE]))
  rng <- apply(myo_grp_mean, 1, function(x) diff(range(x)))
  top <- names(sort(rng, decreasing = TRUE))[seq_len(min(top_n, length(rng)))]
  d   <- dplyr::filter(dot, gene %in% top); d$gene <- factor(d$gene, levels = rev(top))
  list(data = d, top = top, n_targets = length(g_common))
}
 
plot_usf1_landscape <- function(land) {
  ggplot(land$data, aes(group, gene, color = pmax(pmin(meanz, 2), -2), size = pct_above)) +
    geom_point() +
    scale_color_gradient2(low = "#4c72b0", mid = "white", high = "#c44e52", midpoint = 0,
                          limits = c(-2, 2), name = "Mean z") +
    scale_size(range = c(1, 8), limits = c(0, 100), name = "% above median") +
    labs(title = "USF1 target genes across muscle diseases",
         subtitle = "Top targets by myositis expression range (EXPLORATORY - see caveat)",
         x = NULL, y = NULL) +
    nice_theme() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

# ---- usf1_tf_overlap ---------------------------------------------------
plot_target_overlap <- function(tfs = c("STAT1","IRF1","NFKB1","SP1","SMAD3","TP53",
                                        "USF1","CEBPA","ESRRA","PPARGC1A","NRF1")) {
  reg <- split(collectri_net$target, collectri_net$source)[tfs]
  reg <- reg[lengths(reg) >= 5]
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  J <- outer(names(reg), names(reg), Vectorize(function(i, j) jac(reg[[i]], reg[[j]])))
  dimnames(J) <- list(names(reg), names(reg))
  pheatmap::pheatmap(J, display_numbers = TRUE, number_format = "%.2f", clustering_method = "ward.D2",
                     color = colorRampPalette(RColorBrewer::brewer.pal(9, "Purples"))(100),
                     main = "Target-gene overlap between focus TFs (Jaccard)", fontsize_number = 8)
  cat("USF1 targets:", length(reg[["USF1"]]),
      "| most overlapping:", names(sort(J["USF1", setdiff(colnames(J), "USF1")], decreasing = TRUE))[1], "\n")
}

# ---- usf1 --------------------------------------------------------------
land <- usf1_landscape("USF1"); plot_usf1_landscape(land)
plot_target_overlap()

# ---- session -----------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(CONFIG$dirs$tables, "sessionInfo.txt"))
sessionInfo()
