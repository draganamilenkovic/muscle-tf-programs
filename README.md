# Comparative TF-Program Analysis — Sarcopenia vs. Idiopathic Inflammatory Myopathy

A modular, reproducible R pipeline that compares skeletal-muscle bulk RNA-seq across
**sarcopenia** and four **myositis** subtypes (IMNM, DM, AS, IBM) to identify
**shared** versus **disease-specific** transcriptional programs at the level of
transcription-factor activity and pathway enrichment.

> **What this pipeline is for.** It prioritises *reproducible regulatory programs*
> that recur across cohorts and annotation sources — it does **not** prove a shared
> disease mechanism. All results are inference from steady-state bulk expression:
> they generate hypotheses, they do not establish causality. Where the TF-activity
> layer and the enrichment layer agree, that is *corroboration of the same
> per-gene signal*, not independent validation.

## Key findings (summary)

- **Shared axis = repressed oxidative phosphorylation (OXPHOS).** Present in every
  disease state and **survives adjustment for immune-cell composition** in all four
  myositis subtypes (e.g. DM NES −3.7 → −2.8, still highly significant) → intrinsic
  to the muscle model, not an infiltration artefact. Fatty-acid metabolism does *not*
  survive robustly (IBM flips sign), so the shared-metabolic claim is narrowed to OXPHOS.
- **Divergent axis = activated immune/interferon**, specific to myositis; separates its subtypes.
- **Cross-disease TF convergence does not exceed the shared-tissue baseline** (Gate B
  within-cohort permutation null, all subtypes n.s.) — reported as a deliberate negative result.
- **Sub-phenotype finding:** in sarcopenia, muscle-mass loss and strength loss are largely
  distinct programs (Spearman r ≈ 0.33).

## Reusability

A **dataset is a config entry, not code.** To compare a new disease, add one entry to
`DATASETS` in `R/01_foundation.R` (paths, ID type, design formula, contrasts) and re-run.
The shared engine (`load_counts` → `process_dataset`) handles the rest.

## Project structure

```
.
├── README.md
├── LICENSE                    # MIT
├── CITATION.cff               # "Cite this repository" metadata
├── renv.lock                  # locked package versions (run renv::snapshot())
├── muscle-tf-programs.Rproj   # RStudio project (sets working dir to root)
├── .gitignore
├── setup.R                    # install CRAN + Bioconductor deps; renv notes
├── 00_download_data.R         # fetch GEO inputs into data/
├── run_all.R                  # sources R/01..08 in order; writes plots/ + tables/
├── R/
│   ├── 01_foundation.R        # config, loaders, label audit (Gate A), registry, DE engine
│   ├── 02_qc.R                # QC panel (diagnostic only)
│   ├── 03_trend.R             # sarcopenia severity dose-response + sub-phenotype dissection
│   ├── 04_composition.R       # cell-composition scores + confounder sensitivity
│   ├── 05_functional.R        # TF activity (ULM/CollecTRI) + multi-DB enrichment
│   ├── 06_functional_extra.R  # leading-edge, PROGENy, TF dot plot, table export
│   ├── 07_comparison.R        # cross-disease correlation, Gate B/C, shortlist, synthesis
│   └── 08_usf1.R              # USF1 exploratory landscape + sessionInfo
├── report/                    # narrative notebook + knitted report
│   ├── rad_revised.Rmd        # human-readable analysis writeup (run/knit for the story)
│   └── rad.html               # knitted HTML report
├── data/                      # raw inputs (not committed) — see "Required input data"
├── checkpoints/               # cached intermediate objects (auto)
├── tables/                    # exported tables (auto)
└── plots/                     # exported figures, one PDF per stage (auto)
```

## Purpose of each script

| Script | Purpose |
|---|---|
| `setup.R` | Install all CRAN + Bioconductor dependencies; documents the `renv` lock/restore cycle. |
| `00_download_data.R` | Download the GEO count tables into `data/`; documents the two manual inputs. |
| `R/01_foundation.R` | `CONFIG` (all thresholds/paths), generic loaders + symbol collapse (+ `collapse_sensitivity`), **Gate A** mandatory label audit, the `DATASETS` registry, the edgeR→voom→limma engine, and the run block that builds `datasets`/`results`. Also `deg_summary_table`, `dataset_provenance`. |
| `R/02_qc.R` | Structured QC (diagnostic only): library/detection, voom mean-variance trend, RLE, PCA, **PC~covariate association**, sex check, marker positive/negative controls. |
| `R/03_trend.R` | Ordinal severity (EWGSOP2) **trend test**, per-module dose-response, trend-gene heatmap, Hallmark trend GSEA, and **mass-axis vs strength-axis** sub-phenotype scatter. |
| `R/04_composition.R` | Reference-free marker cell-type scores, immune-vs-OXPHOS motivation, and the **robustness test**: metabolic NES before vs. after immune-composition adjustment. Optional `run_music_coarse`. |
| `R/05_functional.R` | TF activity via decoupleR **ULM** over **CollecTRI**; multi-database enrichment engine (**Hallmark + Reactome + MitoCarta**); cross-database metabolic triangulation. Builds `tf_long`, `score_mat`, `tf_sarc`, `tf_myo`, `net_*`, `enr`. |
| `R/06_functional_extra.R` | OXPHOS **leading-edge** drivers, **PROGENy** signalling activity, significance-aware TF dot plot, supplementary table export. Builds `prog`. |
| `R/07_comparison.R` | Cross-disease TF/pathway correlation (the tissue baseline), **Gate B** permutation null, **Gate C** per-cohort concordance, pan-disease shortlist, two-axis synthesis. Builds `gb`, `conc`, `pan`. |
| `R/08_usf1.R` | USF1 target-gene landscape (**exploratory**), focus-TF Jaccard overlap, `sessionInfo()`. |

## Required input data (place in `data/`)

| File | Source | Notes |
|---|---|---|
| `GSE111006_raw_counts_GRCh38.p13_NCBI.tsv` (+ 010, 016) | GEO GSE111006/010/016 (MEMOSA; Migliavacca 2019) | Sarcopenia raw counts, Entrez IDs |
| `MEMOSA_samplesheet.csv` | study records | columns incl. `bio_sample`, `cohort_center`, `age`, `group`, `sex` |
| `GSE220915_anonym_counts_hg38.tsv.gz` | GEO GSE220915 (Pinal-Fernandez 2023) | Myositis **estimated counts** (fractional; valid for voom), Ensembl IDs |
| `Human.MitoCarta3.0.xls` | Broad Institute MitoCarta | optional but enables MitoCarta/MitoPathways enrichment |
| `GSE220915_sample_diagnosis.csv` | optional | external label map (`idx,diagnosis`); overrides the hard-coded block ranges |

Diagnosis labels for GSE220915 are taken from **GEO titles (primary)** and audited against the
offline block map; **Gate A stops the pipeline on any mismatch.**

## Package dependencies

Run `source("setup.R")` to install everything. Core packages:

- **Bioconductor:** limma, edgeR, fgsea, decoupleR, AnnotationDbi, org.Hs.eg.db, GEOquery
- **CRAN:** dplyr, tidyr, readr, tibble, stringr, purrr, ggplot2, ggrepel, patchwork, pheatmap,
  RColorBrewer, scales, matrixStats, msigdbr, readxl, knitr, future, future.apply
- **Optional:** UpSetR, igraph, ggraph (extra plots); MuSiC (GitHub; reference-based deconvolution)

Environment used for the reference run: R 4.5.1; decoupleR 2.16, fgsea 1.36, msigdbr 25.1, edgeR 4.8, limma 3.66, ggplot2 4.0.

## Execution order

```r
source("setup.R")           # once: install dependencies (and renv::init/snapshot)
source("00_download_data.R")# once: fetch GEO data into data/ (+ manual inputs)
source("run_all.R")         # runs R/01..08 in order, renders plots, writes tables
```

`run_all.R` sources the numbered scripts into the global environment (so objects persist
across stages) with `print.eval = TRUE`, capturing every figure to `plots/<stage>.pdf`.
You may also source the `R/0X_*.R` files manually **in numeric order** in an interactive
session. Heavy steps (CollecTRI/Reactome download, Gate B permutations) are checkpointed
under `checkpoints/`, so re-runs are fast.

## Expected outputs by script

| Script | Objects created | Files written |
|---|---|---|
| `01_foundation.R` | `datasets`, `results`, `res_sarc`, `res_myo`, `deg_sarc`, `conds` | `checkpoints/dataset_*.rds`, `checkpoints/res_*.rds`; provenance + DEG-summary tables (console/`tables/`) |
| `02_qc.R` | `qc_sarc`, `qc_myo` | QC figures → `plots/02_qc.pdf` |
| `03_trend.R` | `tr` | dose-response, trend heatmap, trend-GSEA, sub-phenotype scatter → `plots/03_trend.pdf` |
| `04_composition.R` | `cs`, `rob` | composition + robustness figures → `plots/04_composition.pdf` |
| `05_functional.R` | `tf_long`, `score_mat`, `tf_sarc`, `tf_myo`, `net_*`, `enr` | `checkpoints/collectri_net.rds`, `pw_*.rds`, `enrich_*.rds`; TF + triangulation figures |
| `06_functional_extra.R` | `le`, `prog` | `tables/enrichment_significant.tsv`, `tables/tf_activity_all_conditions.tsv`, `tables/progeny_activity.tsv`; figures |
| `07_comparison.R` | `gb`, `conc`, `pan` | `checkpoints/gate_B_*.rds`, `checkpoints/cohort_concordance.rds`, `tables/PanDisease_TF_shortlist.tsv`; figures |
| `08_usf1.R` | `land` | USF1 figures; `sessionInfo()` → `plots/08_usf1.pdf` |

## Validation gates

- **Gate A** — per-sample diagnosis labels: GEO titles vs. offline block map; **stops on mismatch**.
- **Gate B** — permutation null against the shared skeletal-muscle baseline (`CONFIG$perm$nperm`;
  currently 100 for speed — set to **1000** for reported results).
- **Gate C** — per-cohort direction concordance replaces pooled-model significance for robustness.

## Limitations (stated explicitly)

- The sarcopenia cohort is **male-only** → findings are male-specific.
- Eleven myositis samples have low library size; flagged (`CONFIG$qc`) but retained.
- Gate B currently uses **100 permutations** (coarse p-floor); rerun at 1000 for the final result.
- The shared-metabolic claim is narrowed to **OXPHOS**; fatty-acid metabolism is partly composition-confounded.
- TF activity is *inferred* (coordinated target-gene direction), not measured TF abundance.

## Notes on the refactor

Code in `R/0X_*.R` is extracted **verbatim** from the analysis notebook, reorganised into
standalone stages with banners and section headers. A few tiny helpers (`get_hallmark`,
`get_oxphos_set`, `cache_or`) are defined where first needed so each stage reads standalone;
they are behaviourally identical wherever they recur.

## Data / method references

Migliavacca et al. 2019 *Nat Commun* (sarcopenia/MEMOSA); Pinal-Fernandez et al. 2023 *Ann Rheum Dis*
(myositis); limma (Ritchie 2015), voom (Law 2014); edgeR (Robinson 2010); decoupleR (Badia-i-Mompel
2022); CollecTRI (Müller-Dott 2023); GSEA/fgsea (Subramanian 2005; Korotkevich 2021); MSigDB Hallmark
(Liberzon 2015); Reactome (Gillespie 2022); MitoCarta 3.0 (Rath 2021); PROGENy (Schubert 2018);
permutation testing (Phipson & Smyth 2010); EWGSOP2 (Cruz-Jentoft 2019).
