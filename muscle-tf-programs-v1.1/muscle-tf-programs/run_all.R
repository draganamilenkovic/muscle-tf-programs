# =====================================================================
# run_all.R  —  Reproduce the entire analysis by sourcing R/01..08 in order.
# Usage:  setwd(<project root>);  source("run_all.R")
#
# Each stage is sourced into the global environment (objects persist across
# stages) with print.eval = TRUE, so every top-level ggplot / pheatmap in the
# original notebook is rendered — captured here to one PDF per stage in plots/.
# Cached intermediates land in checkpoints/ (re-runs are fast); tables in tables/.
# =====================================================================
stopifnot(dir.exists("R"))
for (d in c("data","tables","checkpoints","plots")) dir.create(d, showWarnings = FALSE)

scripts <- sprintf("R/%s.R", c(
  "01_foundation", "02_qc", "03_trend", "04_composition",
  "05_functional", "06_functional_extra", "07_comparison", "08_usf1"))

run_stage <- function(path) {
  stage <- tools::file_path_sans_ext(basename(path))
  message("\n==== ", stage, " ====")
  pdf(file.path("plots", paste0(stage, ".pdf")), width = 11, height = 7, onefile = TRUE)
  on.exit(try(dev.off(), silent = TRUE), add = TRUE)
  source(path, echo = FALSE, print.eval = TRUE)   # print.eval => top-level plots render to the device
}
invisible(lapply(scripts, run_stage))
message("\nDone. Figures -> plots/<stage>.pdf | tables -> tables/ | cache -> checkpoints/")
