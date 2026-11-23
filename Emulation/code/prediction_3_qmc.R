
# prediction_3_qmc.R -----------------------------------------------------------
# Predictions from the trained single-output emulators on a quasi-Monte Carlo
# (Sobol) design covering the WHOLE input space.
#
# Emulators were trained on rescaled inputs (scenarios/lhc_scenarios_rescaled.csv,
# params in [0,1]), so a QMC design in the unit cube [0,1]^d IS the full input space.
#
# Outputs:
#   Emulation/data/predictions/qmc_design.csv   - the input design itself
#   Emulation/data/predictions/preds_qmc.csv    - inputs + prediction (+ sd/CI) per emulator
#   Emulation/data/figures/qmc_design_dist.png  - marginals of the design
#   Emulation/data/figures/preds_qmc_dist.png   - prediction distribution per emulator
#
# preds_qmc.csv has the same shape as the other preds_*.csv files
# (inputs..., prediction, emulator, sample_id) plus pred_sd/lower95/upper95,
# so plotting_4.R / plots_all.ipynb / gsa_gen.R can read it directly.

# Load libraries ---------------------------------------------------------------
library(ggplot2)
library(dplyr)
library(tidyr)
library(lhs)        # only used as fallback sampler
library(jsonlite)
library(this.path)

# Paths & setup: source setup_paths.R (same folder) ---------------------------
# Sets repo_root/wd, loads config.json (config, config_path, data_path, uq_path)
# and defines source_uq(), which sources Gasp.R via IMPORTED_CODE_DIR, so the
# imported files no longer need hard-coded paths edited per machine.
source(file.path(this.path::this.dir(), "setup_paths.R"))
source_uq()

# Paths ------------------------------------------------------------------------
input_path_rescaled <- paste0(data_path, "scenarios/lhc_scenarios_rescaled.csv")
emul_path           <- paste0(data_path, "emulators/single/")
design_dir          <- paste0(data_path, "designs/")
output_dir          <- paste0(data_path, "predictions/")
figures_path        <- paste0(data_path, "figures/")

invisible(lapply(c(output_dir, figures_path), function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE)
}))

# ---- KNOBS: edit these --------------------------------------------------------
design_method        <- "QMC"       # "QMC" (Sobol) or "LHS"
n_design             <- 2^17        # points; use a power of 2 for QMC (2^14 for a quick test)
seed_design          <- 31          # seed for scrambling / LHS
emulator_uncertainty <- "NO"        # "NO" = emulator mean; "YES" = sample N(mean, sd)

design_method <- match.arg(toupper(design_method), c("QMC", "LHS"))
tag           <- tolower(design_method)                 # "qmc" or "lhs"
out_preds     <- paste0("preds_", tag, ".csv")          # preds_qmc.csv / preds_lhs.csv
out_design    <- paste0(tag, "_design.csv")             # qmc_design.csv / lhs_design.csv
# -------------------------------------------------------------------------------

# Input parameter names (drop scenario id)
input_df_rescaled <- read.csv(input_path_rescaled)
params <- setdiff(names(input_df_rescaled), "scenario")
d <- length(params)

# Design in the unit cube -------------------------------------------------------
make_qmc_design <- function(n, d, params, seed) {
  if (requireNamespace("qrng", quietly = TRUE)) {
    m <- as.data.frame(qrng::sobol(n, d = d, randomize = "digital.shift", seed = seed))
    message("QMC design: randomised Sobol (qrng), n = ", n)
  } else if (requireNamespace("randtoolbox", quietly = TRUE)) {
    m <- as.data.frame(randtoolbox::sobol(n, dim = d, scrambling = 1, seed = seed))
    message("QMC design: scrambled Sobol (randtoolbox), n = ", n)
  } else {
    warning("Neither 'qrng' nor 'randtoolbox' installed - falling back to randomLHS")
    set.seed(seed)
    m <- as.data.frame(lhs::randomLHS(n, d))
  }
  colnames(m) <- params
  m
}

make_lhs_design <- function(n, d, params, seed) {
  set.seed(seed)
  m <- as.data.frame(lhs::randomLHS(n, d))
  message("LHS design: randomLHS, n = ", n)
  colnames(m) <- params
  m
}

make_design <- function(method, n, d, params, seed) {
  switch(method,
         QMC = make_qmc_design(n, d, params, seed),
         LHS = make_lhs_design(n, d, params, seed))
}

design <- make_design(design_method, n_design, d, params, seed_design)
write.csv(design, paste0(design_dir, out_design), row.names = FALSE)

# Diagnostic: marginals of the design
df_long <- design %>%
  pivot_longer(cols = all_of(params), names_to = "variable", values_to = "value")
p <- ggplot(df_long, aes(x = value)) +
  geom_histogram(binwidth = 0.02, boundary = 0, fill = "skyblue", color = "black") +
  facet_wrap(~variable, scales = "free") +
  theme_minimal() +
  labs(title = paste0(design_method, " design over full input space (n = ", n_design, ")"),
       x = "Value (rescaled 0-1)", y = "Count")
ggsave(paste0(figures_path, tag, "_design_dist.png"), p, width = 8, height = 6, dpi = 100)

# Emulator selection ------------------------------------------------------------
# default: all single-output emulators in emulators/single/; restrict e.g.:
emulator_selections <- c("em_RB_GtCO2") #, "em_No_RB_GtCO2", "em_Diff_GtCO2")
#emulator_selections <- tools::file_path_sans_ext(list.files(emul_path, pattern = "\\.rds$"))

# Predict at every QMC point for every emulator ---------------------------------
all_results <- list()

for (selection in emulator_selections) {
  message("Predicting: ", selection)
  emulator <- readRDS(paste0(emul_path, selection, ".rds"))

  # Design must contain the emulator's active inputs by name; qmc_design has all params
  pred <- PredictGasp(design, emulator)

  if (emulator_uncertainty == "YES") {
    prediction <- rnorm(length(pred$mean), mean = pred$mean, sd = pred$sd)
  } else {
    prediction <- pred$mean
  }

  all_results[[selection]] <- cbind(
    design,
    prediction = prediction,
    pred_sd    = pred$sd,
    lower95    = pred$lower95,
    upper95    = pred$upper95,
    emulator   = selection,
    sample_id  = seq_len(nrow(qmc_design))
  )
}

final_results_df <- do.call(rbind, all_results)
rownames(final_results_df) <- NULL

write.csv(final_results_df, paste0(output_dir, out_preds), row.names = FALSE)
message("Saved ", nrow(final_results_df), " rows (", length(emulator_selections),
        " emulators x ", n_design, " ", design_method, " points) to ", paste0(output_dir, out_preds))

# Diagnostic: prediction distribution per emulator
p <- ggplot(final_results_df, aes(x = prediction)) +
  geom_histogram(bins = 60, fill = "skyblue", color = "black") +
  facet_wrap(~emulator, scales = "free") +
  theme_minimal() +
  labs(title = paste0("Emulator predictions across ", design_method, " design"), x = "prediction", y = "Count")
ggsave(paste0(figures_path, "preds_", tag, "_dist.png"), p, width = 10, height = 8, dpi = 100)