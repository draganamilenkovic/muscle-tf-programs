# =====================================================================
# 02_qc.R  —  Part 2: Quality control (diagnostic only)
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 01_foundation.R
# PRODUCES  : QC panels: library/detection, voom mean-variance, RLE, PCA, PC~covariate association, marker controls (both datasets).
#
# NOTE: Same code as in report/rad_revised.Rmd. Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- biological_control ------------------------------------------------
# 0 Biological control panel - positive/negative controls
MARKER_SETS <- list(
  muscle  = list(genes = c("ACTA1","MYH1","MYH2","MYH7","MYL1","TTN"),
                 expect = "high_expression"),
                # confirms tissue identity
  mito    = list(genes = c("PPARGC1A","ESRRA","NRF1","TFAM","NDUFA1","COX5A","ATP5F1A","SDHA"),
                 expect = "down"),
                # metabolic axis: expect repression
  atrophy = list(genes = c("FBXO32","TRIM63","FOXO3","FOXO1","MSTN"),
                 expect = "up"),
                # ubiquitin-proteasome atrophy program
  immune  = list(genes = c("CD68","CD4","CD8A","PTPRC","HLA-DRA","CD3E"),
                 expect = "up")
                # infiltration (myositis)
)

# ---- text_summary ------------------------------------------------------
# 1 Generalised QC Report
qc_text_summary <- function(ds) {
  counts <- ds$counts; meta <- ds$meta; grp <- ds$spec$group_col
  stopifnot(identical(colnames(counts), rownames(meta)))
  lib <- colSums(counts); det <- colSums(counts > 0)
  is_int <- all(abs(counts - round(counts)) < 1e-8)
  cat(sprintf("\n== QC: %s ==\n%d genes x %d samples | integer counts: %s\n",
              ds$spec$label, nrow(counts), ncol(counts), is_int))
  cat(sprintf("Library size: median %.2e | smallest = %.0f%% of median | median genes detected: %d\n",
              median(lib), 100 * min(lib) / median(lib), median(det)))
  print(table(meta[[grp]]))
  frac  <- lib / median(lib)
  small <- names(lib)[frac < CONFIG$qc$lib_frac_flag]
  hardl <- names(lib)[frac < CONFIG$qc$lib_frac_hard]
  cat(sprintf("Decision rule: FLAG library < %.0f%% of median (retain by default); removal CANDIDATE only if < %.0f%% of median AND it drives PC1/RLE (checked below).\n",
              100*CONFIG$qc$lib_frac_flag, 100*CONFIG$qc$lib_frac_hard))
  cat(if (length(small)) paste0("FLAGGED (retained, not removed): ", paste(small, collapse = ", "), "\n")
      else "OK - no sample below the flag threshold.\n")
  if (length(hardl)) cat("REMOVAL CANDIDATE (verify against PCA/RLE): ", paste(hardl, collapse = ", "), "\n")
  invisible(list(lib = lib, det = det, small = small, hard = hardl, is_integer = is_int))
}

# Per-sample QC table: library size, detection, %mito, flag, retained.
# 'flagged' is NOT 'removed' - policy is flag-and-retain; full table written to tables/.
qc_sample_table <- function(ds, flag = CONFIG$qc$lib_frac_flag, hard = CONFIG$qc$lib_frac_hard) {
  counts <- ds$counts; meta <- ds$meta; grp <- ds$spec$group_col
  lib <- colSums(counts); det <- colSums(counts > 0); med <- median(lib)
  mt  <- grep("^MT-", rownames(counts), value = TRUE)
  pct_mito <- if (length(mt)) round(100 * colSums(counts[mt, , drop = FALSE]) / lib, 2) else NA_real_
  tab <- data.frame(
    sample            = colnames(counts),
    group             = as.character(meta[[grp]]),
    library_size      = lib,
    genes_detected    = det,
    pct_of_median_lib = round(100 * lib / med, 1),
    pct_mito_reads    = pct_mito,
    flag = ifelse(lib < hard * med, "<20% median (removal candidate)",
           ifelse(lib < flag * med, "<50% median (flagged)", "")),
    retained = TRUE, # flagged samples are retained, not auto-removed
    row.names = NULL)
  utils::write.table(tab, file.path(CONFIG$dirs$tables, paste0("qc_persample_", ds$name, ".tsv")),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  tab
}

# ---- lib_detection -----------------------------------------------------
# 2 Library size & detection distributions, split by group
plot_lib_detection <- function(ds) {
  grp <- ds$spec$group_col
  df <- data.frame(sample = colnames(ds$counts),
                   group  = ds$meta[[grp]],
                   library_size    = colSums(ds$counts),
                   genes_detected  = colSums(ds$counts > 0))
  p1 <- ggplot(df, aes(group, library_size, fill = group)) +
    geom_boxplot(alpha = .8, outlier.size = .6) +
    scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    labs(title = "Library size by group", x = NULL, y = "Total counts (log10)") +
    nice_theme() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
  p2 <- ggplot(df, aes(group, genes_detected, fill = group)) +
    geom_boxplot(alpha = .8, outlier.size = .6) +
    labs(title = "Genes detected by group", x = NULL, y = "# genes with count > 0") +
    nice_theme() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
  patchwork::wrap_plots(p1, p2, nrow = 1)
}

# ---- voom --------------------------------------------------------------
# 3 voom mean-variance trend  (needs save.plot=TRUE in process_dataset)
# A well-behaved trend = decreasing curve.
# A hook or flat tail flags residual heteroscedasticity / bad filtering.
plot_voom_trend <- function(res) {
  xy <- res$v$voom.xy; ln <- res$v$voom.line
  if (is.null(xy)) { message("voom.xy missing — set save.plot=TRUE in process_dataset."); return(NULL) }
  ggplot() +
    geom_point(aes(xy$x, xy$y), size = .35, alpha = .25, colour = "grey40") +
    geom_line(aes(ln$x, ln$y), colour = "#c44e52", linewidth = 1) +
    labs(title = paste0("voom mean-variance trend — ", res$spec$label),
         x = "log2( count + 0.5 )", y = "sqrt( residual SD )") + nice_theme()
}

# ---- rle ---------------------------------------------------------------
# 4 RLE (Relative Log Expression)
# Each sample's logCPM minus the per-gene median.
# Boxes should sit on 0 with similar spread.
# A shifted or wide box flags a problem sample. Ordered by group.
plot_rle <- function(res, ds, max_label = 0) {
  E   <- res$logcpm
  rle <- E - matrixStats::rowMedians(E)
  grp <- ds$meta[[ds$spec$group_col]]
  ord <- order(grp)
  long <- data.frame(
    sample = factor(rep(colnames(rle)[ord], each = nrow(rle)),
                    levels = colnames(rle)[ord]),
    group  = rep(grp[ord], each = nrow(rle)),
    value  = as.vector(rle[, ord]))
  ggplot(long, aes(sample, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, linewidth = .2) +
    geom_hline(yintercept = 0, colour = "grey30") +
    coord_cartesian(ylim = c(-2, 2)) +
    labs(title = paste0("RLE — ", res$spec$label),
         subtitle = "Boxes centred on 0 with similar spread = clean", x = NULL, y = "Relative log expression") +
    nice_theme() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}

# ---- pca ---------------------------------------------------------------
# 5 PCA (on the visualization matrix.
# It is batch-removed if the dataset declared a batch, so groups are shown on the cleaned view).

run_pca <- function(mat, n_top = 2000) {
  tv <- order(matrixStats::rowVars(mat), decreasing = TRUE)[seq_len(min(n_top, nrow(mat)))]
  p  <- prcomp(t(mat[tv, ]))
  list(scores = p$x, var_exp = round(100 * p$sdev^2 / sum(p$sdev^2), 1))
}

plot_pca <- function(res, ds, color_col = ds$spec$group_col, pal = NULL, use_viz = TRUE) {
  mat <- if (use_viz) res$logcpm_viz else res$logcpm
  pc  <- run_pca(mat)
  df  <- data.frame(PC1 = pc$scores[, 1], PC2 = pc$scores[, 2], ds$meta)
  g <- ggplot(df, aes(PC1, PC2, color = .data[[color_col]])) +
    geom_point(size = 3, alpha = .9) +
    labs(title = paste0("PCA — ", res$spec$label),
         x = paste0("PC1 (", pc$var_exp[1], "%)"), y = paste0("PC2 (", pc$var_exp[2], "%)")) +
    nice_theme()
  if (!is.null(pal)) g <- g + scale_color_manual(values = pal)
  g
}

# ---- pc_covariate_assoc ------------------------------------------------
# 6 PC vs covariate association.
# For each top PC and each covariate, R^2 = fraction of that PC's
# variance explained by the covariate (lm(PC ~ covar)).
# Uses the RAW model-space logCPM (NOT batch-removed) so real drivers show.
# If cohort/age/library dominate PC1, that JUSTIFIES the design formula.
pc_covariate_assoc <- function(res, ds, n_pc = 5) {
  pc <- run_pca(res$logcpm) # raw, model-space
  scores <- pc$scores[, seq_len(min(n_pc, ncol(pc$scores))), drop = FALSE]
  colnames(scores) <- paste0("PC", seq_len(ncol(scores)))

  meta <- ds$meta
  covars <- data.frame(row.names = rownames(meta))
  for (cn in colnames(meta)) {
    x <- meta[[cn]]; if (is.character(x)) x <- factor(x)
    # an identifier (one level per sample) always gives R2 = 1 and is not informative
    ok <- (is.factor(x) && nlevels(droplevels(x)) > 1 && nlevels(droplevels(x)) < nrow(meta)) || (is.numeric(x) && length(unique(x)) > 1)
    if (ok) covars[[cn]] <- x
  }
  covars$library_size <- colSums(ds$counts) # technical covariates
  covars$detect_rate  <- colSums(ds$counts > 0)

  grid <- expand.grid(PC = colnames(scores), covar = colnames(covars),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grid$r2 <- NA_real_; grid$p <- NA_real_
  for (i in seq_len(nrow(grid))) {
    s <- summary(lm(scores[, grid$PC[i]] ~ covars[[grid$covar[i]]]))
    grid$r2[i] <- s$r.squared
    f <- s$fstatistic
    grid$p[i]  <- if (!is.null(f)) stats::pf(f[1], f[2], f[3], lower.tail = FALSE) else NA_real_
  }
  grid$PC    <- factor(grid$PC, levels = colnames(scores))
  grid$covar <- factor(grid$covar, levels = rev(colnames(covars)))
  list(table = grid, var_exp = pc$var_exp)
}

plot_pc_covariate <- function(assoc, res) {
  ve <- assoc$var_exp
  lab <- levels(assoc$table$PC)
  x_labs <- setNames(paste0(lab, "\n(", ve[seq_along(lab)], "%)"), lab)
  ggplot(assoc$table, aes(PC, covar, fill = r2)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", r2)), size = 3) +
    scale_fill_gradient(low = "white", high = "#c44e52", limits = c(0, 1), name = expression(R^2)) +
    scale_x_discrete(labels = x_labs) +
    labs(title = paste0("PC ~ covariate association — ", res$spec$label),
         subtitle = "R2 = variance of each PC explained by the covariate", x = NULL, y = NULL) +
    nice_theme()
}

# Text read-out of the PC~covariate association:
# For each top PC, name the dominant covariate and state whether it is already in the design - which is what justifies (or challenges) the model.
# Uses RAW model-space PCA so true drivers are visible even when the cleaned PCA looks resolved.
interpret_pc_covariate <- function(assoc, res, top_pc = 3) {
  tab <- assoc$table; ve <- assoc$var_exp
  design_vars <- all.vars(res$spec$design)
  cat(sprintf("\n[PC~covariate] %s - interpretation:\n", res$spec$label))
  for (pcn in levels(tab$PC)[seq_len(min(top_pc, nlevels(tab$PC)))]) {
    rows <- tab[tab$PC == pcn, ]; rows <- rows[order(-rows$r2), ]; top <- rows[1, ]
    idx <- as.integer(sub("PC", "", pcn))
    in_model <- as.character(top$covar) %in% design_vars
    cat(sprintf("  %s (%.1f%% var): dominated by '%s' (R2=%.2f, p=%.1e) -> %s\n",
                pcn, ve[idx], as.character(top$covar), top$r2, top$p,
                if (in_model) "already adjusted for in the design (good)"
                else "NOT in the design - add it or justify the omission"))
  }
  invisible(NULL)
}

# ---- sex_check ---------------------------------------------------------
# 7 Sex check
# Silently skips if no sex column or markers absent, so it never breaks a dataset that lacks them
sex_check <- function(res, ds, sex_col = "sex") {
  meta <- ds$meta; logcpm <- res$logcpm
  if (!sex_col %in% colnames(meta)) { cat("[sex_check] no sex column — skipped\n"); return(invisible(NULL)) }
  yk <- intersect(c("RPS4Y1","UTY","DDX3Y"), rownames(logcpm)); xk <- intersect("XIST", rownames(logcpm))
  if (!length(yk) || !length(xk)) { cat("[sex_check] markers absent — skipped\n"); return(invisible(NULL)) }
  inferred <- ifelse(colMeans(logcpm[yk, , drop = FALSE]) > logcpm[xk[1], ], "M", "F")
  mm <- rownames(meta)[substr(toupper(meta[[sex_col]]), 1, 1) != inferred]
  cat("[sex_check] recorded vs inferred:\n"); print(table(recorded = meta[[sex_col]], inferred = inferred))
  if (length(mm)) cat("[WARNING] possible sample swap:", paste(mm, collapse = ", "), "\n")
  invisible(list(inferred = inferred, mismatch = mm))
}

# ---- marker_control ----------------------------------------------------
# 8 Marker control
# Grades each marker set against its expected direction, across every contrast of the dataset
marker_report <- function(res, ds) {
  # (a) tissue-identity: muscle markers should be top-expressed
  expr_rank <- rank(rowMeans(res$logcpm)) / nrow(res$logcpm) * 100
  mus <- intersect(MARKER_SETS$muscle$genes, names(expr_rank))
  cat(sprintf("[%s] muscle-marker expression percentile (expect ~high):\n", res$spec$label))
  print(round(sort(expr_rank[mus], decreasing = TRUE), 1))

  # (b) directional markers across all contrasts
  long <- purrr::imap_dfr(res$deg, function(d, contrast) {
    purrr::imap_dfr(MARKER_SETS, function(set, set_name) {
      g <- intersect(set$genes, d$gene)
      if (!length(g)) return(NULL)
      dd <- d[match(g, d$gene), ]
      data.frame(contrast = contrast, set = set_name, expect = set$expect,
                 gene = g, logFC = dd$logFC, adj.P = dd$adj.P.Val)
    })
  }) |> dplyr::filter(set != "muscle")

  # verdict: fraction of genes matching expected sign per set x contrast
  verdict <- long |>
    dplyr::mutate(match = dplyr::case_when(
      expect == "up"   & logFC > 0 ~ TRUE,
      expect == "down" & logFC < 0 ~ TRUE,
      TRUE ~ FALSE)) |>
    dplyr::group_by(contrast, set, expect) |>
    dplyr::summarise(pct_expected = round(100 * mean(match), 0),
                     mean_logFC = round(mean(logFC), 2), .groups = "drop")
  cat("\nDirectional control verdict (pct genes matching expected sign):\n")
  print(as.data.frame(verdict), row.names = FALSE)

  plt <- ggplot(long, aes(contrast, gene, fill = logFC)) +
    geom_tile(colour = "white") +
    scale_fill_gradient2(low = "#4c72b0", mid = "white", high = "#c44e52", midpoint = 0) +
    facet_grid(set ~ ., scales = "free_y", space = "free_y") +
    labs(title = paste0("Marker controls — ", res$spec$label),
         subtitle = "mito: expect blue (down). atrophy/immune: expect red (up)", x = NULL, y = NULL) +
    nice_theme() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  invisible(list(table = long, verdict = verdict, plot = plt))
}

# ---- run_qc ------------------------------------------------------------
# 9 Run QC
qc_panel <- function(name) {
  ds  <- datasets[[name]]; res <- results[[name]]
  cat(strrep("=", 70), "\n")
  summ   <- qc_text_summary(ds)
  assoc  <- pc_covariate_assoc(res, ds)
  interpret_pc_covariate(assoc, res)
  markers<- marker_report(res, ds)
  sx     <- sex_check(res, ds)
  list(
    summary      = summ,
    qc_table     = qc_sample_table(ds),
    libdet_plot  = plot_lib_detection(ds),
    voom_plot    = plot_voom_trend(res),
    rle_plot     = plot_rle(res, ds),
    pca_plot     = plot_pca(res, ds),
    assoc_plot   = plot_pc_covariate(assoc, res),
    assoc_table  = assoc$table,
    marker_plot  = markers$plot,
    marker_verdict = markers$verdict,
    sex          = sx
  )
}

# ---- qc_panel ----------------------------------------------------------
qc_sarc <- qc_panel("sarcopenia")
qc_myo  <- qc_panel("myositis")

# Per-sample QC tables (flagged != removed; full tables in tables/)
knitr::kable(head(qc_sarc$qc_table, 12), caption = "Per-sample QC - Sarcopenia (first 12; flagged samples retained, full table in tables/)")
knitr::kable(head(qc_myo$qc_table, 12),  caption = "Per-sample QC - Myositis (first 12; flagged samples retained, full table in tables/)")

# Sarcopenia
qc_sarc$libdet_plot
qc_sarc$voom_plot
qc_sarc$rle_plot
qc_sarc$pca_plot
qc_sarc$assoc_plot
qc_sarc$marker_plot

# Myositis
qc_myo$libdet_plot
qc_myo$voom_plot
qc_myo$rle_plot
qc_myo$pca_plot
qc_myo$assoc_plot
qc_myo$marker_plot

