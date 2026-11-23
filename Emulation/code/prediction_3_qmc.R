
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

# Set up working directory and source imported code ----------------------------
script_dir <- this.path::this.dir()
wd <- dirname(dirname(script_dir))   # repo root
setwd(wd)

# NOTE: the top of Gasp.R sources hard-coded Windows paths
# (C:/Users/ib400/GitHub/FTT_StandAlone/...); on another machine edit those
# two source() lines at the top of Gasp.R to this repo's imported_code paths.
uq_path <- "Emulation/code/imported_code/UQ/Gasp.R"
source(uq_path)
setwd(wd)

# Config & paths ----------------------------------------------------------------
config <- jsonlite::fromJSON("Emulation/code/config/config.json")

data_path           <- "Emulation/data/"
input_path_rescaled <- paste0(data_path, "scenarios/lhc_scenarios_rescaled.csv")
emul_path           <- paste0(data_path, "emulators/single/")
output_dir          <- paste0(data_path, "predictions/")
figures_path        <- paste0(data_path, "figures/")

invisible(lapply(c(output_dir, figures_path), function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE)
}))

# ---- KNOBS: edit these --------------------------------------------------------
n_qmc                <- 2^15        # QMC points; Sobol balanced at powers of 2 (use 2^14 for a quick test)
seed_qmc             <- 31          # seed for scrambling / LHS fallback
emulator_uncertainty <- "NO"        # "NO" = emulator mean; "YES" = sample N(mean, sd)
out_preds            <- "preds_qmc.csv"
out_design           <- "qmc_design.csv"
# -------------------------------------------------------------------------------

# Input parameter names (drop scenario id)
input_df_rescaled <- read.csv(input_path_rescaled)
params <- setdiff(names(input_df_rescaled), "scenario")
d <- length(params)

# QMC design in the unit cube ---------------------------------------------------
# Prefers scrambled Sobol (qrng, then randtoolbox); falls back to LHS
# (lhs package, already used in prediction_3.R) if neither is installed.
make_qmc_design <- function(n, d, params, seed) {
  if (requireNamespace("qrng", quietly = TRUE)) {
    set.seed(seed)
    m <- as.data.frame(qrng::sobol_seq(n, d))          # scrambled Sobol by default
    message("QMC design: scrambled Sobol (qrng), n = ", n)
  } else if (requireNamespace("randtoolbox", quietly = TRUE)) {
    set.seed(seed)
    m <- as.data.frame(randtoolbox::sobol(n, dim = d, scrambling = 1))
    message("QMC design: Sobol (randtoolbox), n = ", n)
  } else {
    warning("Neither 'qrng' nor 'randtoolbox' installed - falling back to randomLHS")
    set.seed(seed)
    m <- as.data.frame(lhs::randomLHS(n, d))
  }
  colnames(m) <- params
  m
}

qmc_design <- make_qmc_design(n_qmc, d, params, seed_qmc)
write.csv(qmc_design, paste0(output_dir, out_design), row.names = FALSE)

# Diagnostic: marginals of the design
df_long <- qmc_design %>%
  pivot_longer(cols = all_of(params), names_to = "variable", values_to = "value")
p <- ggplot(df_long, aes(x = value)) +
  geom_histogram(binwidth = 0.02, boundary = 0, fill = "skyblue", color = "black") +
  facet_wrap(~variable, scales = "free") +
  theme_minimal() +
  labs(title = paste0("QMC design over full input space (n = ", n_qmc, ")"),
       x = "Value (rescaled 0-1)", y = "Count")
ggsave(paste0(figures_path, "qmc_design_dist.png"), p, width = 8, height = 6, dpi = 100)

# Emulator selection ------------------------------------------------------------
# default: all single-output emulators in emulators/single/; restrict e.g.:
# emulator_selections <- c("em_RB_GtCO2", "em_No_RB_GtCO2", "em_Diff_GtCO2")
emulator_selections <- tools::file_path_sans_ext(list.files(emul_path, pattern = "\\.rds$"))

# Predict at every QMC point for every emulator ---------------------------------
all_results <- list()

for (selection in emulator_selections) {
  message("Predicting: ", selection)
  emulator <- readRDS(paste0(emul_path, selection, ".rds"))

  # Design must contain the emulator's active inputs by name; qmc_design has all params
  pred <- PredictGasp(qmc_design, emulator)

  if (emulator_uncertainty == "YES") {
    prediction <- rnorm(length(pred$mean), mean = pred$mean, sd = pred$sd)
  } else {
    prediction <- pred$mean
  }

  all_results[[selection]] <- cbind(
    qmc_design,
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
        " emulators x ", n_qmc, " QMC points) to ", paste0(output_dir, out_preds))

# Diagnostic: prediction distribution per emulator
p <- ggplot(final_results_df, aes(x = prediction)) +
  geom_histogram(bins = 60, fill = "skyblue", color = "black") +
  facet_wrap(~emulator, scales = "free") +
  theme_minimal() +
  labs(title = "Emulator predictions across QMC design", x = "prediction", y = "Count")
ggsave(paste0(figures_path, "preds_qmc_dist.png"), p, width = 10, height = 8, dpi = 100)
