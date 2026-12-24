# =====================================================================
# 07_comparison.R  —  Part 6: cross-disease correlation, Gate B null, Gate C, shortlist, synthesis
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 05_functional.R (needs score_mat, tf_myo, enr)
# PRODUCES  : Objects: gb, conc, pan. Figures: TF/pathway correlation, Gate B violin, cross-disease shortlist, two-axis synthesis. Writes tables/CrossDisease_TF_shortlist.tsv.
#
# NOTE: Same code as in report/rad_revised.Rmd. Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- comparison_setup --------------------------------------------------
have_future <- requireNamespace("future", quietly = TRUE) &&
               requireNamespace("future.apply", quietly = TRUE)
 
# Disease class annotation (descriptive clinical grouping) used in the heatmaps.
CLASS_ANN <- data.frame(
  Class = c(Sarcopenia = "Ageing/Degenerative", IMNM = "Immune/Necrotising",
            DM = "Immune/Interferon", AS = "Immune/Antisynthetase", IBM = "Degenerative"),
  row.names = conds)

# ---- spearman ----------------------------------------------------------
# 1 Cross disease TF-activity correlation (Spearman)
# Spearman = compares the RANKING of TF activity, robust to scale
# differences between diseases. High values are EXPECTED (shared tissue)
# -> this heatmap sets up the baseline that Gate B must beat.
plot_tf_correlation <- function() {
  cc <- cor(score_mat, method = "spearman")
  pheatmap::pheatmap(cc, display_numbers = TRUE, number_format = "%.2f",
                     clustering_method = "ward.D2",
                     annotation_row = CLASS_ANN, annotation_col = CLASS_ANN,
                     color = colorRampPalette(c("#4c72b0","white","#c44e52"))(100),
                     breaks = seq(-1, 1, length.out = 101),
                     main = "TF-activity correlation (Spearman)")
}
 
# Pathway-level correlation, from the multi-DB enrichment table (default Hallmark).
plot_pathway_correlation <- function(enr, collection = "Hallmark") {
  m <- enr |> dplyr::filter(collection == !!collection) |>
    dplyr::select(condition, pathway, NES) |>
    tidyr::pivot_wider(names_from = condition, values_from = NES) |>
    tibble::column_to_rownames("pathway") |> as.matrix()
  m <- m[stats::complete.cases(m), intersect(conds, colnames(m)), drop = FALSE]
  pheatmap::pheatmap(cor(m, method = "spearman"), display_numbers = TRUE, number_format = "%.2f",
                     clustering_method = "ward.D2",
                     annotation_row = CLASS_ANN, annotation_col = CLASS_ANN,
                     color = colorRampPalette(c("#4c72b0","white","#c44e52"))(100),
                     breaks = seq(-1, 1, length.out = 101),
                     main = paste0("Pathway NES correlation (", collection, ") - baseline: tissue"))
}

# ---- (run) -------------------------------------------------------------
# 2 Label-permutation null within cohort
# Shuffle healthy/sarcopenia labels WITHIN each cohort (preserving cohort
# structure), recompute the sarcopenia TF profile, correlate with the FIXED
# myositis profile. Observed r above the null -> convergence beyond tissue.
# voom weights are fixed and labels permuted on top (standard, efficient;
# weights are ~label-invariant). Refs: Phipson & Smyth 2010.
run_gate_B <- function(nperm = CONFIG$perm$nperm,
                       sided  = CONFIG$perm$sided,
                       workers = CONFIG$perm$workers) {
  cache <- ckpt_load(sprintf("gate_B_%d_%s", nperm, sided)); if (!is.null(cache)) return(cache)
  ds <- datasets$sarcopenia
  idx <- which(ds$meta$group %in% c("healthy","sarcopenia") & !is.na(ds$meta$age))
  meta_hs   <- droplevels(ds$meta[idx, , drop = FALSE])
  counts_hs <- ds$counts[, idx, drop = FALSE]
  obs_lab   <- factor(meta_hs$group, levels = c("healthy","sarcopenia"))
 
  # voom once, on the two-group subset (binary design)
  base_d <- model.matrix(~ 0 + group + cohort_center + age, meta_hs); colnames(base_d) <- make.names(colnames(base_d))
  dge <- edgeR::DGEList(counts_hs); dge <- edgeR::calcNormFactors(dge[edgeR::filterByExpr(dge, base_d), ])
  v_hs <- limma::voomWithQualityWeights(dge, base_d, plot = FALSE)
  net  <- net_for(rownames(v_hs))
  myo_fixed <- score_mat[, c("IMNM","DM","AS","IBM"), drop = FALSE]
 
  t_from_labels <- function(lab) {
    d <- model.matrix(~ 0 + lab + cohort_center + age, data = cbind(meta_hs, lab = lab))
    colnames(d) <- make.names(colnames(d))
    cm  <- limma::makeContrasts("labsarcopenia - labhealthy", levels = d)
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v_hs, d), cm))
    fit$t[, 1]
  }
  shuffle_within_cohort <- function() {
    lab <- obs_lab
    for (co in levels(meta_hs$cohort_center)) { j <- which(meta_hs$cohort_center == co); lab[j] <- sample(lab[j]) }
    lab
  }
  set.seed(CONFIG$seed)
  labs <- c(list(obs_lab), replicate(nperm, shuffle_within_cohort(), simplify = FALSE))
  names(labs) <- c("obs", sprintf("p%04d", seq_len(nperm)))
 
  if (have_future) {
    future::plan(future::multisession, workers = workers)
    Tmat <- future.apply::future_vapply(labs, t_from_labels, numeric(nrow(v_hs)), future.seed = TRUE)
    future::plan(future::sequential)
  } else {
    message("[Gate B] future/future.apply not installed - running sequentially (slower)")
    Tmat <- vapply(labs, t_from_labels, numeric(nrow(v_hs)))
  }
  rownames(Tmat) <- rownames(v_hs)
 
  ulm <- decoupleR::run_ulm(mat = Tmat, network = net, .source = "source",
                            .target = "target", .mor = "mor", minsize = CONFIG$ulm$minsize) |>
    dplyr::filter(statistic == "ulm") |>
    dplyr::select(source, condition, score) |>
    tidyr::pivot_wider(names_from = condition, values_from = score) |>
    tibble::column_to_rownames("source") |> as.matrix()
  ulm <- ulm[, names(labs), drop = FALSE]
 
  sh   <- intersect(rownames(ulm), rownames(myo_fixed))
  cmat <- cor(ulm[sh, ], myo_fixed[sh, ], method = "spearman", use = "complete.obs")
  r_obs    <- cmat["obs", ]
  null_mat <- cmat[setdiff(rownames(cmat), "obs"), , drop = FALSE]; colnames(null_mat) <- colnames(myo_fixed)
 
  emp_p <- sapply(colnames(null_mat), function(s) {
    if (sided == "one") (sum(null_mat[, s] >= r_obs[s]) + 1) / (nperm + 1)
    else                (sum(abs(null_mat[, s]) >= abs(r_obs[s])) + 1) / (nperm + 1)
  })
  q <- if (sided == "one") 0.95 else 0.975
  summ <- data.frame(
    subtype  = colnames(null_mat),
    r_obs    = r_obs[colnames(null_mat)],
    null_q   = apply(null_mat, 2, quantile, q),
    emp_p    = emp_p,
    verdict  = ifelse(emp_p < 0.05, "beyond tissue", "n.s. (tissue)"))
  out <- list(summary = summ, null = null_mat, nperm = nperm, sided = sided)
  ckpt_save(out, sprintf("gate_B_%d_%s", nperm, sided)); out
}
 
plot_gate_B <- function(gb) {
  print(gb$summary, row.names = FALSE)
  null_long <- as.data.frame(gb$null) |> tidyr::pivot_longer(dplyr::everything(),
                                                             names_to = "subtype", values_to = "r")
  ggplot(null_long, aes(r, subtype)) +
    geom_violin(fill = "grey85", color = NA) +
    geom_point(data = gb$summary, aes(r_obs, subtype, color = verdict), size = 4) +
    scale_color_manual(values = c(`beyond tissue` = "#c44e52", `n.s. (tissue)` = "grey40"), name = NULL) +
    labs(title = sprintf("sarcopenia<->myositis TF similarity vs null (%d perms, %s-sided)",
                         gb$nperm, gb$sided),
         subtitle = "Grey = within-cohort shuffled null; dot = observed correlation",
         x = "Spearman r (Sarcopenia vs subtype)", y = NULL) + nice_theme()
}

# ---- per_cohort_concordance --------------------------------------------
# 3 Per cohort concordance (robustness)
# A TF counts only if its direction agrees across ALL sarcopenia cohorts.
cohort_concordance <- function() {
  cache <- ckpt_load("cohort_concordance"); if (!is.null(cache)) return(cache)
  ds <- datasets$sarcopenia
  mini_tf <- function(sub_counts, sub_meta) {
    d <- model.matrix(~ 0 + group + age, data = sub_meta); colnames(d) <- make.names(colnames(d))
    dge <- edgeR::DGEList(sub_counts); dge <- edgeR::calcNormFactors(dge[edgeR::filterByExpr(dge, d), ])
    v  <- limma::voomWithQualityWeights(dge, d, plot = FALSE)
    cm <- limma::makeContrasts("groupsarcopenia - grouphealthy", levels = d)
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(v, d), cm))
    tt <- limma::topTable(fit, number = Inf, sort.by = "none")
    r <- decoupleR::run_ulm(matrix(tt$t, ncol = 1, dimnames = list(rownames(tt), "s")),
                            net_for(rownames(tt)), .source = "source", .target = "target",
                            .mor = "mor", minsize = CONFIG$ulm$minsize) |>
      dplyr::filter(statistic == "ulm")
    setNames(r$score, r$source)
  }
  cohort_tf <- lapply(levels(ds$meta$cohort_center), function(co) {
    j <- which(ds$meta$cohort_center == co & ds$meta$group %in% c("healthy","sarcopenia") & !is.na(ds$meta$age))
    mini_tf(ds$counts[, j], droplevels(ds$meta[j, ]))
  })
  names(cohort_tf) <- levels(ds$meta$cohort_center)
  tf_shared  <- Reduce(intersect, lapply(cohort_tf, names))
  cohort_mat <- sapply(cohort_tf, function(v) v[tf_shared]); rownames(cohort_mat) <- tf_shared
  n_coh   <- ncol(cohort_mat)
  agree_n <- apply(sign(cohort_mat), 1, function(sg) max(table(sg)))  # size of largest same-sign group
  concordant <- tf_shared[agree_n == n_coh]                           # strict: ALL cohorts agree
  majority   <- tf_shared[agree_n >  n_coh / 2]                       # relaxed: > half agree
  discordant <- tf_shared[agree_n <  n_coh]                           # >=1 cohort disagrees
  # Gate C is CONSERVATIVE by design:
  # All-cohort agreement trades sensitivity for cross-cohort reproducibility,
  # so a shortlisted TF cannot be an artefact of one cohort.
  # With k cohorts, 2 * 0.5^k of TFs agree in sign by chance alone (25% for k = 3), so
  # concordance is combined with significance in pan_disease_shortlist().
  # The majority rule is only informative with 4 or more cohorts: with 3 it always holds.
  # Discordant TFs are kept for inspection (heterogeneity), not discarded.
  message(sprintf("[Gate C] %d cohorts | shared: %d | all-concordant: %d | majority: %d | discordant: %d",
                  n_coh, length(tf_shared), length(concordant), length(majority), length(discordant)))
  out <- list(cohort_tf = cohort_tf, cohort_mat = cohort_mat,
              concordant_tfs = concordant, majority_tfs = majority, discordant_tfs = discordant,
              attrition = c(shared = length(tf_shared), majority = length(majority),
                            all_concordant = length(concordant), discordant = length(discordant)))
  ckpt_save(out, "cohort_concordance"); out
}

# ---- pan_disease_shortlist ---------------------------------------------
# 4 Cross-disease shortlist
# significant & same-direction in >=2 myositis subtypes
# AND concordant across all sarcopenia cohorts.
pan_disease_shortlist <- function(conc) {
  myo_sig <- tf_myo |> dplyr::filter(adj_p < 0.05) |> dplyr::group_by(source) |>
    dplyr::summarise(n_myo = dplyr::n_distinct(condition),
                     myo_dir = ifelse(length(unique(direction)) == 1, unique(direction), "mixed"),
                     .groups = "drop") |>
    dplyr::filter(n_myo >= 2, myo_dir != "mixed")
  cm <- conc$cohort_mat
  pan <- myo_sig |> dplyr::filter(source %in% conc$concordant_tfs) |>
    dplyr::left_join(dplyr::select(tf_sarc, source, sarc_adj_p = adj_p), by = "source") |>
    dplyr::mutate(tier = ifelse(!is.na(sarc_adj_p) & sarc_adj_p < 0.05, "supported", "exploratory"),
                  sarc_dir = ifelse(rowMeans(cm[source, , drop = FALSE]) > 0, "activated", "repressed"),
                  axis = dplyr::case_when(
                    sarc_dir == myo_dir & sarc_dir == "repressed" ~ "shared-repressed",
                    sarc_dir == myo_dir                           ~ "shared-activated",
                    TRUE                                          ~ "discordant"))
  utils::write.table(pan, file.path(CONFIG$dirs$tables, "CrossDisease_TF_shortlist.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Cross-disease shortlist: %d TFs | supported (also FDR < 0.05 in sarcopenia, same direction): %d | written to tables/\n",
              nrow(pan), sum(pan$tier == "supported" & pan$axis != "discordant")))
  pan
}
 
plot_pan_disease <- function(pan) {
  d <- dplyr::filter(pan, axis != "discordant")
  d$source <- factor(d$source, levels = d$source[order(d$axis, d$source)])
  ggplot(d, aes(source, tier, fill = axis)) + geom_tile(color = "white") +
    scale_fill_manual(values = c(`shared-activated` = "#c44e52", `shared-repressed` = "#4c72b0")) +
    labs(title = "Cross-disease regulator shortlist",
         subtitle = "supported = also significant in sarcopenia; exploratory = same direction only",
         x = NULL, y = NULL, fill = NULL) +
    nice_theme() + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
}

# ---- 2axis -------------------------------------------------------------
# 5 Two axis synthesis
# immune/interferon activity vs metabolic activity
plot_two_axis <- function() {
  immune_ax <- intersect(c("STAT1","IRF1","NFKB1","SPI1","RELA"), rownames(score_mat))
  metab_ax  <- intersect(c("ESRRA","PPARGC1A","NRF1","MEF2C"),    rownames(score_mat))
  df <- data.frame(condition = conds,
                   immune    = colMeans(score_mat[immune_ax, conds, drop = FALSE]),
                   metabolic = colMeans(score_mat[metab_ax,  conds, drop = FALSE]))
  ggplot(df, aes(immune, metabolic, label = condition, color = condition)) +
    geom_hline(yintercept = 0, color = "grey70") + geom_vline(xintercept = 0, color = "grey70") +
    geom_point(size = 5) + ggrepel::geom_text_repel(size = 4.5, fontface = "bold") +
    scale_color_manual(values = disease_colors, guide = "none") +
    labs(title = "Two axes, five diseases",
         subtitle = "x = immune/interferon TF activity; y = metabolic TF activity",
         x = "Immune axis (activated ->)", y = "Metabolic axis (<- repressed)") + nice_theme()
}

# ---- comparison --------------------------------------------------------
plot_tf_correlation()                      # the tissue baseline, visualized
plot_pathway_correlation(enr)              # same at pathway level

gb <- run_gate_B()                        # within-cohort null, CONFIG$perm$nperm permutations
plot_gate_B(gb)

conc <- cohort_concordance()               
if (!is.null(conc$attrition)) { cat("[Gate C] attrition - shared -> majority -> all-concordant:\n"); print(conc$attrition) }
if (!is.null(conc$discordant_tfs) && length(conc$discordant_tfs))
  cat(sprintf("[Gate C] %d cohort-DISCORDANT TFs retained for inspection (heterogeneity), e.g.: %s\n",
              length(conc$discordant_tfs), paste(head(conc$discordant_tfs, 10), collapse = ", ")))
if (!is.null(conc$majority_tfs) && ncol(conc$cohort_mat) > 3)
  cat(sprintf("[Gate C sensitivity] shortlist-eligible TFs - strict(all-cohort): %d | majority(>half): %d\n",
              length(intersect(conc$concordant_tfs, unique(tf_myo$source))),
              length(intersect(conc$majority_tfs,   unique(tf_myo$source)))))
pan  <- pan_disease_shortlist(conc)
plot_pan_disease(pan)
plot_two_axis()                            # synthesis

