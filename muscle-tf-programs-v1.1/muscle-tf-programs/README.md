# Transcription-factor programs in sarcopenia and myositis

**Question:** Which regulatory programs does age-related muscle loss (sarcopenia) share with
inflammatory muscle disease (myositis), and which are disease-specific?

**Data:** 119 muscle biopsies from three sarcopenia cohorts (men only) and 165 biopsies covering
four myositis subtypes (IMNM, DM, AS, IBM) and normal muscle. All inputs are public.

## Main findings

- **Oxidative phosphorylation (OXPHOS) genes are lower in all five conditions.** In sarcopenia
  this reproduces the main result of the original study (Migliavacca et al. 2019) on the same data;
  the comparison with myositis is the new part.
- **How much of the myositis signal remains after adjusting for cell composition depends on the subtype.**
  It stays clear in DM and AS. In IMNM and IBM it is weak after adjusting for immune-cell markers
  and disappears once endothelial and fibro-adipogenic markers are added.
- **Immune and interferon programs are strongly activated in myositis** and only weakly in sarcopenia.
- **Overall transcription-factor similarity between sarcopenia and myositis is not greater than
  expected by chance** (Gate B, 1000 within-cohort permutations, p = 0.23 to 0.32).
- **Single genes change little in sarcopenia:** none passes FDR < 0.05 and |log2FC| > 1, and none follows
  severity at FDR < 0.05. The signal is visible only at pathway level.

OXPHOS enrichment score (NES) against normal muscle:

| Myositis subtype | Unadjusted | + immune markers | + immune, endothelial and fibro-adipogenic markers |
|---|---|---|---|
| DM   | −3.75 | −2.79 | −2.38 |
| AS   | −3.74 | −2.83 | −2.58 |
| IMNM | −3.32 | −1.48 | 0.88 (n.s.) |
| IBM  | −3.85 | −1.33 | −0.85 (n.s.) |

n.s. = not significant (adjusted p > 0.05). In sarcopenia, OXPHOS NES is −2.89 (adjusted p = 4e-23, not composition-adjusted).

![OXPHOS signal before and after adjustment for immune-cell markers](figures/oxphos_composition_adjustment.png)

![Similarity between sarcopenia and each myositis subtype against a permutation null](figures/gate_B_permutation_null.png)

> These results are inferred from bulk gene expression. They generate hypotheses and do not prove a
> shared mechanism. Transcription-factor activity is estimated from target genes, not measured.

## Skills shown

R, limma/voom, decoupleR (CollecTRI, PROGENy), fgsea, permutation testing, quality control,
reproducible analysis from public data.

## How to run

```r
source("setup.R")              # once: install packages
source("00_download_data.R")   # once: download all inputs into data/ (about 35 MB)
source("run_all.R")            # run steps 01-08; writes plots/ and tables/
rmarkdown::render("report/rad_revised.Rmd", output_file = "rad.html")   # rebuild the report
```

The full run takes roughly 40 minutes on a 4-core machine; most of it is Gate B. For a quick test, set
`CONFIG$perm$nperm` to 100 in `R/01_foundation.R`. The numbers above come from a full run on 24 December 2026
(R 4.4.3, decoupleR 2.12, limma 3.62, msigdbr 26.1). Small differences are normal with other package or database versions.
Results are cached in `checkpoints/`:
**delete that folder after changing the code or the files in `data/`.**

`run_all.R` writes the package versions to `tables/sessionInfo.txt`. To lock them, run
`renv::init()` and `renv::snapshot()` and commit `renv.lock`.

## Input data

`00_download_data.R` creates every file below in `data/`, which is not committed.

| File | Source | Notes |
|---|---|---|
| `GSE111006_...`, `GSE111010_...`, `GSE111016_raw_counts_GRCh38.p13_NCBI.tsv` | GEO, counts computed by NCBI | Sarcopenia (MEMOSA), Entrez IDs |
| `MEMOSA_samplesheet.csv` | built from the public GEO sample annotation | `bio_sample`, `series`, `cohort_center`, `age`, `sex`, `group` |
| `GSE220915_anonym_counts_hg38.tsv.gz` | GEO, authors' supplementary file | Myositis estimated counts, Ensembl IDs |
| `Human.MitoCarta3.0.xls` | Broad Institute | Mitochondrial gene sets |
| `GSE220915_sample_diagnosis.csv` | optional, not downloaded | Own label map with columns `sample_index`, `diagnosis` |

Sarcopenia groups: 62 healthy, 10 low muscle mass only, 14 low strength or performance only, 33 sarcopenia.
GEO does not list the two single deficits for GSE111016, so all non-sarcopenic samples there count as healthy.

## Checks built into the pipeline

- **Gate A:** diagnosis labels from GEO titles must match a separate label map. The run stops on any mismatch or missing label.
- **Gate B:** sarcopenia labels are shuffled within each cohort to test whether similarity to myositis exceeds chance.
- **Gate C:** a transcription factor must have the same direction in all three sarcopenia cohorts. About 25% would
  pass by chance, so the shortlist also marks which factors are significant in sarcopenia.

**Gate C result:** of 684 transcription factors scored in every cohort, 250 have the same direction in all three.
62 of these also change consistently in at least two myositis subtypes. Only five are both significant in
sarcopenia and change in the same direction as in myositis: `SP1`, `SMAD3`, `HNF4A`, `STAT1` and `CEBPA` (all with
higher inferred activity). The other 57 are exploratory. The full list is written to `tables/CrossDisease_TF_shortlist.tsv`.

## Limitations

- The sarcopenia cohorts contain only men.
- The myositis series has no sex or age information, so these cannot be adjusted for.
- The low-mass (n = 10) and low-strength (n = 14) groups are small and share one control group. Their
  weak correlation (Spearman r = 0.33) does not show that they are distinct programs.
- Composition is estimated from marker genes. The markers may also absorb real disease effects.
- Most atrophy markers (`FBXO32`, `TRIM63`, `FOXO3`, `FOXO1`, `MSTN`) are lower in myositis, opposite to the expected direction.
- Eleven myositis samples have small libraries. They are flagged and kept.
- There is no external validation cohort.

## Project structure

```
├── 00_download_data.R         # download all inputs into data/
├── setup.R                    # install packages
├── run_all.R                  # run R/01..08 in order
├── R/                         # analysis steps, one file each
├── report/                    # notebook (rad_revised.Rmd) and rendered report (rad.html)
├── figures/                   # figures used in this README
├── data/  checkpoints/  tables/  plots/     # created when you run the pipeline, not committed
├── CITATION.cff
└── LICENSE                    # MIT
```

| Step | Purpose |
|---|---|
| `01_foundation.R` | Settings (`CONFIG`), data loading, Gate A, dataset registry, edgeR and limma/voom models |
| `02_qc.R` | Quality control: library size, PCA, sex check, marker controls |
| `03_trend.R` | Trend across sarcopenia severity; low-mass and low-strength groups |
| `04_composition.R` | Cell-type marker scores; OXPHOS before and after adjustment |
| `05_functional.R` | Transcription-factor activity (ULM, CollecTRI); Hallmark, Reactome and MitoCarta enrichment |
| `06_functional_extra.R` | OXPHOS leading-edge genes, PROGENy pathway activity, exported tables |
| `07_comparison.R` | Cross-disease correlation, Gate B, Gate C, shortlist |
| `08_usf1.R` | Exploratory view of USF1 target genes; package versions |

To add a disease, add one entry to `DATASETS` in `R/01_foundation.R` (paths, ID type, design, contrasts).

## Data / method references

Migliavacca et al. 2019 *Nat Commun* (sarcopenia/MEMOSA); Pinal-Fernandez et al. 2023 *Ann Rheum Dis*
(myositis); limma (Ritchie 2015), voom (Law 2014); edgeR (Robinson 2010); decoupleR (Badia-i-Mompel
2022); CollecTRI (Müller-Dott 2023); GSEA/fgsea (Subramanian 2005; Korotkevich 2021); MSigDB Hallmark
(Liberzon 2015); Reactome (Gillespie 2022); MitoCarta 3.0 (Rath 2021); PROGENy (Schubert 2018);
permutation testing (Phipson & Smyth 2010); EWGSOP2 (Cruz-Jentoft 2019).
