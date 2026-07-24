# =====================================================================
# 05_functional.R  —  Part 5: TF activity (ULM/CollecTRI) + multi-database enrichment
# Comparative TF-program analysis: sarcopenia vs idiopathic inflammatory myopathy
#
# RUN ORDER : source after 01_foundation.R
# PRODUCES  : Objects: tf_long, score_mat, tf_sarc, tf_myo, net_*, enr. Figures: TF bar, TF heatmap, metabolic triangulation.
#
# NOTE: Extracted verbatim from rad_revised.Rmd (code unchanged). Sourcing the
#       0X_*.R files in numeric order reproduces the full analysis. Plots are
#       rendered when sourced with print.eval=TRUE (see run_all.R).
# =====================================================================

# ---- cache -------------------------------------------------------------
cache_or <- function(name, fn) { x <- ckpt_load(name); if (is.null(x)) { x <- fn(); ckpt_save(x, name) }; x }

# ---- collectri ---------------------------------------------------------
# 1 CollecTRI regulon + ULM TF-activity scoring
# CollecTRI = signed TF->target network (mor = +1 activation / -1 repression);
# activators and repressors are handled with these signed weights.
# ULM regresses the per-gene moderated t on signed regulon membership
# -> a SIGNED ACTIVITY score per TF.
# IMPORTANT (Section 9): this score reflects the coordinated
# direction of a TF's TARGET genes (inferred regulatory activity)
# it is NOT a measurement of the TF's own mRNA/protein abundance.
# minsize excludes regulons with < CONFIG$ulm$minsize targets in the tested universe
# regulons that pass but stay small (< CONFIG$ulm$lowconf) are kept and flagged confidence = 'low'.
collectri_net <- cache_or("collectri_net", function()
  decoupleR::get_collectri(organism = "human", split_complexes = FALSE) |>
    dplyr::select(source, target, mor) |> dplyr::distinct())
 
net_for <- function(genes) dplyr::filter(collectri_net, target %in% genes)
 
tf_contrast <- function(deg_tbl, net, cond) {
  m <- matrix(deg_tbl$t, ncol = 1, dimnames = list(deg_tbl$gene, cond))
  reg_n <- table(net$source) # regulon size in THIS gene universe
  decoupleR::run_ulm(mat = m, network = net, .source = "source", .target = "target",
                     .mor = "mor", minsize = CONFIG$ulm$minsize) |>
    dplyr::filter(statistic == "ulm") |>
    dplyr::mutate(adj_p = p.adjust(p_value, "BH"),
                  direction  = ifelse(score > 0, "activated", "repressed"),
                  n_targets  = as.integer(reg_n[source]),
                  confidence = ifelse(n_targets < CONFIG$ulm$lowconf, "low", "ok"),
                  condition  = cond) |>
    dplyr::arrange(p_value)
}

# ---- deg_by_condition --------------------------------------------------
# 2 5-Condition DEG List
deg_by_condition <- function() {
  myo <- setNames(lapply(c("IMNM","DM","AS","IBM"),
                         function(s) results$myositis$deg[[paste0(s, "_vs_Control")]]),
                  c("IMNM","DM","AS","IBM"))
  c(list(Sarcopenia = results$sarcopenia$deg$Sarcopenia_vs_Healthy), myo)
}
 
# TF activity for every condition, then a TF x condition score matrix.
tf_all <- function() {
  degs <- deg_by_condition()
  dplyr::bind_rows(purrr::imap(degs, function(d, cond) tf_contrast(d, net_for(d$gene), cond)))
}
 
build_score_mat <- function(tf_long) {
  m <- tf_long |> dplyr::select(source, condition, score) |>
    tidyr::pivot_wider(names_from = condition, values_from = score) |>
    tibble::column_to_rownames("source") |> as.matrix()
  m[stats::complete.cases(m), intersect(conds, colnames(m)), drop = FALSE]
}

# ---- collections -------------------------------------------------------
# Gene-set collections.. Hallmark, Reactome, GO:BP and MitoCarta
# msigdbr wrapper that tolerates the subcollection/subcategory API rename.
# msigdbr wrapper that tolerates the subcollection/subcategory API rename.
.msig <- function(collection, subcollection = NULL) {
  args <- list(species = "Homo sapiens", db_species = "HS", collection = collection)
  if (!is.null(subcollection)) args$subcollection <- subcollection
  out <- tryCatch(do.call(msigdbr::msigdbr, args), error = function(e) {
    if (!is.null(subcollection)) { args$subcollection <- NULL; args$subcategory <- subcollection }
    do.call(msigdbr::msigdbr, args)
  })
  split(out$gene_symbol, out$gs_name)
}
get_hallmark <- function() cache_or("pw_hallmark", function() .msig("H"))
get_reactome <- function() cache_or("pw_reactome", function() .msig("C2", "CP:REACTOME"))
get_gobp     <- function() cache_or("pw_gobp",     function() .msig("C5", "GO:BP"))
 
# MitoCarta: whole inventory + the MitoPathways sub-ontology (best-effort parse).
get_mitocarta_all <- function() {
  if (!(file.exists(CONFIG$paths$mitocarta) && have_readxl)) return(NULL)
  mc <- readxl::read_excel(CONFIG$paths$mitocarta, sheet = "A Human MitoCarta3.0")
  list(MITOCARTA_ALL = unique(mc$Symbol))
}
get_mitopathways <- function() {
  if (!(file.exists(CONFIG$paths$mitocarta) && have_readxl)) return(NULL)
  sheets <- readxl::excel_sheets(CONFIG$paths$mitocarta)
  sh <- grep("MitoPathway", sheets, value = TRUE)[1]; if (is.na(sh)) return(NULL)
  mp <- readxl::read_excel(CONFIG$paths$mitocarta, sheet = sh)
  gene_col <- grep("gene", names(mp), ignore.case = TRUE, value = TRUE)[1]
  path_col <- grep("MitoPathway|Pathway", names(mp), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(gene_col) || is.na(path_col)) return(NULL)
  sets <- setNames(
    lapply(mp[[gene_col]], function(s) trimws(unlist(strsplit(as.character(s), "[ ,;|]+")))),
    mp[[path_col]])
  sets <- sets[lengths(sets) >= 5]
  if (!length(sets)) return(NULL)
  sets
}
 
build_collections <- function(include = c("Hallmark","Reactome","MitoCarta")) {
  coll <- list()
  if ("Hallmark"  %in% include) coll$Hallmark <- get_hallmark()
  if ("Reactome"  %in% include) coll$Reactome <- get_reactome()
  if ("GO_BP"     %in% include) coll$GO_BP    <- get_gobp()
  if ("MitoCarta" %in% include) {
    mp <- get_mitopathways(); if (!is.null(mp)) coll$MitoPathways <- mp
    ma <- get_mitocarta_all(); if (!is.null(ma)) coll$MitoCarta   <- ma
    if (is.null(mp) && is.null(ma)) message("[MitoCarta] file/readxl unavailable — skipped")
  }
  coll
}

# ---- generic_enrichment ------------------------------------------------
# 4 Generic Enrichment Engine - one call runs every collection
run_enrichment <- function(ranks, collections, minSize = 10, maxSize = 1500) {
  purrr::imap_dfr(collections, function(sets, coll) {
    fg <- fgsea::fgsea(sets, ranks, minSize = minSize, maxSize = maxSize, eps = 0)
    dplyr::mutate(tibble::as_tibble(fg), collection = coll)
  })
}

# Enrichment summary table (Section 11): top terms per collection x condition with
# NES, adjusted p, gene-set size and leading-edge gene count. n_leading exposes how
# many genes actually drive each hit (redundancy is visible, not hidden).
enrichment_top_table <- function(enr, fdr = CONFIG$gsea$fdr_exploratory, n_each = 8) {
  enr |> dplyr::filter(padj < fdr) |>
    dplyr::mutate(n_leading = lengths(leadingEdge)) |>
    dplyr::group_by(collection, condition) |>
    dplyr::slice_min(padj, n = n_each, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::transmute(collection, condition, pathway,
                     NES = round(NES, 2), padj = signif(padj, 2), size, n_leading) |>
    dplyr::arrange(collection, condition, padj)
}
 
enrichment_all <- function(include = c("Hallmark","Reactome","MitoCarta")) {
  key <- paste0("enrich_", paste(include, collapse = "_"))
  cache <- ckpt_load(key); if (!is.null(cache)) return(cache)
  coll <- build_collections(include); degs <- deg_by_condition()
  out <- purrr::imap_dfr(degs, function(d, cond) {
    r <- sort(setNames(d$t, d$gene), decreasing = TRUE); r <- r[!is.na(r)]
    dplyr::mutate(run_enrichment(r, coll), condition = cond)
  })
  out$condition <- factor(out$condition, levels = conds)
  ckpt_save(out, key); out
}

# ---- cross_database_check ----------------------------------------------
# 5 Cross database triangulation of the metabolic axis
# Picks canonical oxidative/mitochondrial terms from each database and
# shows NES across all 5 conditions. Concordant repression across
# multiple annotation databases = a metabolic axis that is CONSISTENT across
# annotations and cohorts.
# NOTE: these databases overlap in gene membership, so this is corroboration of one signal, not independent confirmation.
plot_metabolic_triangulation <- function(enr, fdr = CONFIG$gsea$fdr_exploratory) {
  pat <- "OXIDATIVE_PHOSPHOR|ELECTRON_TRANSPORT|RESPIRATORY_ELECTRON|CITRIC_ACID|TCA|OXPHOS|FATTY_ACID_(META|OXID)|MITOCARTA"
  key <- enr |> dplyr::filter(grepl(pat, pathway, ignore.case = TRUE))
  # keep, per collection, the most significant metabolic term (clean figure)
  keep_terms <- key |> dplyr::group_by(collection, pathway) |>
    dplyr::summarise(minp = min(padj, na.rm = TRUE), .groups = "drop") |>
    dplyr::group_by(collection) |> dplyr::slice_min(minp, n = 3, with_ties = FALSE) |>
    dplyr::pull(pathway)
  d <- key |> dplyr::filter(pathway %in% keep_terms) |>
    dplyr::mutate(term = paste0(substr(collection, 1, 4), ": ",
                                gsub("HALLMARK_|REACTOME_|_", " ", pathway) |> trimws()),
                  sig = ifelse(padj < fdr, "*", ""))
  ggplot(d, aes(condition, term, fill = NES)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sig), vjust = .78, size = 5) +
    scale_fill_gradient2(low = "#4c72b0", mid = "white", high = "#c44e52", midpoint = 0, name = "NES") +
    labs(title = "Metabolic axis across annotation databases",
         subtitle = "Blue = repressed; * = FDR-significant. Concordance across (overlapping) DBs = consistent axis (corroboration, not independent proof)",
         x = NULL, y = NULL) +
    nice_theme() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
}

# ---- tf_plotting -------------------------------------------------------
# 6 TF Visualisation
plot_tf_bar <- function(tf_tbl, title, n = 15) {
  # 'top' defined explicitly (Section 10): the n most SIGNIFICANT (smallest BH FDR)
  # TFs among activated and among repressed,
  # shown separately - NOT top-by-effect-size.
  top <- dplyr::bind_rows(
    dplyr::slice_head(dplyr::arrange(dplyr::filter(tf_tbl, score > 0), adj_p), n = n),
    dplyr::slice_head(dplyr::arrange(dplyr::filter(tf_tbl, score < 0), adj_p), n = n))
  top$source <- factor(top$source, levels = top$source[order(top$score)])
  ggplot(top, aes(score, source, fill = direction)) +
    geom_col(alpha = .9) + geom_vline(xintercept = 0) +
    scale_fill_manual(values = dir_colors, name = "TF activity") +
    labs(title = paste0("Top TFs: ", title),
         subtitle = sprintf("n=%d most FDR-significant per direction | red = activated, blue = repressed | x = signed ULM score", n),
         x = "ULM activity score (signed; + activated / - repressed)", y = NULL) + nice_theme()
}
 
plot_tf_heatmap <- function(tf_long, subtypes = c("IMNM","DM","AS","IBM"), n_each = 20) {
  d <- dplyr::filter(tf_long, condition %in% subtypes)
  cand <- unique(unlist(lapply(split(d, d$condition),
                               function(x) dplyr::slice_head(dplyr::filter(x, adj_p < 0.05), n = n_each)$source)))
  mat <- d |> dplyr::filter(source %in% cand) |> dplyr::select(source, condition, score) |>
    tidyr::pivot_wider(names_from = condition, values_from = score) |>
    tibble::column_to_rownames("source") |> as.matrix()
  mat <- mat[, intersect(subtypes, colnames(mat)), drop = FALSE]
  lim <- max(abs(mat), na.rm = TRUE)                        # symmetric breaks centred on 0
  pheatmap::pheatmap(mat, cluster_cols = FALSE, clustering_method = "ward.D2",
                     color = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdBu")))(100),
                     breaks = seq(-lim, lim, length.out = 101),
                     main = "ULM TF score (red=activated, blue=repressed) - myositis", fontsize_row = 8)
}

# ---- build_tf_objects --------------------------------------------------
# 7 Build the objects
tf_long   <- cache_or("tf_long", tf_all)
score_mat <- build_score_mat(tf_long)
tf_sarc   <- dplyr::filter(tf_long, condition == "Sarcopenia")
tf_myo    <- dplyr::filter(tf_long, condition %in% c("IMNM","DM","AS","IBM"))
net_sarc  <- net_for(rownames(results$sarcopenia$logcpm))
net_myo   <- net_for(rownames(results$myositis$logcpm))
 
cat(sprintf("[functional] TFs scored in all 5 conditions: %d\n", nrow(score_mat)))
# TF significance basis (Section 10):
# BH-adjusted p (adj_p) from the per-condition ULM
# fit; adj_p < 0.05 defines 'significant'. Counts below are PRE-concordance.
# The cross-cohort concordance filter (Gate C, Part 6) reports the AFTER count.
sig_by_cond <- tapply(tf_long$adj_p, tf_long$condition, function(pv) sum(pv < 0.05, na.rm = TRUE))
cat("[functional] significant TFs (BH FDR<0.05) per condition, pre-concordance:\n")
print(sig_by_cond[intersect(conds, names(sig_by_cond))])
if ("confidence" %in% names(tf_long))
  cat(sprintf("[functional] low-confidence TFs (regulon < %d targets): %d of %d scored rows\n",
              CONFIG$ulm$lowconf, sum(tf_long$confidence == "low", na.rm = TRUE), nrow(tf_long)))

# ---- functional --------------------------------------------------------
plot_tf_bar(tf_sarc, "Sarcopenia vs Healthy")
plot_tf_heatmap(tf_long)

enr <- enrichment_all(include = c("Hallmark","Reactome","MitoCarta"))
plot_metabolic_triangulation(enr)

# ---- enrichment_table --------------------------------------------------
knitr::kable(enrichment_top_table(enr),
             caption = sprintf("Top enriched terms per collection x condition (fgsea, padj < %.2f). NES = normalised enrichment score; size = genes tested; n_leading = leading-edge genes driving the hit.", CONFIG$gsea$fdr_exploratory))

