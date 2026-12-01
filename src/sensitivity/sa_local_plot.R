# sa_local_plot.R --------------------------------------------------------------
# Sensitivity analysis plots for the emulators.
#
# Two analyses, both plotted in the same two-panel style (heatmap + ranked dot
# plot, see sensvarSummaryPlot()):
#   1. OAT (one-at-a-time, "local") sensitivity of every emulator in
#      emulators/single/ - the original sa_gbl.png plot.
#   2. Sobol-style GLOBAL sensitivity (method from sa_global.R in this folder)
#      across ALL "Diff" outputs at once: a bam() surrogate with s() main
#      effects + ti() pairwise interactions is fitted to each emulator's
#      predictions on a QMC design, variance shares are ranked, and every
#      input AND interaction is heatmapped across the Diff outputs - sa_gbl_sobol.png.

# Load libraries ----------------------------------------------------------

library(ggplot2)
library(dplyr)
library(emtools)
library(fields)   # image.plot() used in the summary plot
library(mgcv)     # bam() surrogate for the Sobol-style GSA (as in sa_global.R)


# Paths & setup: source setup_paths.R (same folder) ---------------------------
# Sets cfg (all absolute paths + config.json blocks) and defines source_uq()
# for the imported UQ code - see setup_paths.R header.
source(file.path(this.path::this.dir(), "..", "setup_paths.R"))
source_uq()   # sources Gasp.R from imported_code, then restores wd

# Set up paths -----------------------------------------------------------------
# all paths from cfg (config.json "paths" block, resolved absolute)
input_path <- cfg$data_scen_levels
output_path <- file.path(cfg$data_sim_dir, "emulator_inputs.csv")

input_path_rescaled <- paste0(tools::file_path_sans_ext(input_path), "_rescaled.csv")

# Data paths
emul_path <- cfg$data_emulators_dir
valid_plot_path <- cfg$data_validation_plots_dir
valid_model_path <- cfg$data_validation_models_dir
figures_path <- cfg$data_figures_dir
output_dir <- cfg$data_predictions_dir

# create dirs if doesn't exist
paths <- c(emul_path, valid_plot_path, valid_model_path, figures_path, output_dir)
invisible(lapply(paths, function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE)
}))




# Global (OAT)
gbl_sa_filename <- "sa_gbl.csv"

gbl_plot_title <- "sa_gbl.png"
gbl_plot_path <- paste0(figures_path, gbl_plot_title)

# Global (Sobol-style, all Diff outputs)
gbl_sobol_filename <- "sa_gbl_sobol.csv"
gbl_sobol_plot_path <- file.path(figures_path, "sa_gbl_sobol.png")



# Load input data ---------------------------------------------------------

input_df_rescaled <- read.csv(input_path_rescaled)
inputs <- input_df_rescaled[,2:length(names(input_df_rescaled))]

# Indentify inputs to constrain e.g. cannibalisation rates
inputs_red <- c()
# set the bounds somewhere between 0-1
inputs_red_bounds <- list(min = 0.4, max = 0.6)


# Set up functions --------------------------------------------------------

# Function for plotting
rotate <- function(x) t(apply(x, 2, rev))

# A clean OAT‐sens function
oat_sens_pretrained <- function(ref, emulator, n = 30, lower = 0, upper = 1) {
  # ref: named numeric vector length d, e.g. rep(0.5, d)
  # emulator: what you pass to PredictGasp()
  # n: grid points per parameter
  d <- length(ref)
  varnames <- names(ref)
  sens <- numeric(d)
  names(sens) <- varnames

  # for each parameter i
  for(i in seq_len(d)) {
    # make an n×d matrix all = ref
    X_oat <- matrix(ref, nrow = n, ncol = d, byrow = TRUE)

    # choose bounds for this variable
    if (varnames[i] %in% inputs_red) {
      low_i  <- inputs_red_bounds$min
      high_i <- inputs_red_bounds$max
    } else {
      low_i  <- lower
      high_i <- upper
    }

    # replace column i by its own grid
    X_oat[, i] <- seq(low_i, high_i, length.out = n)
    colnames(X_oat) <- varnames

    # predict: PredictGasp often returns a vector or a list with $mean
    pred <- PredictGasp(as.data.frame(X_oat), emulator)
    m <- pred$mean

    # compute variance
    sens[i] <- var(m)
  }
  sens
}

# Two-panel summary plot, shared by the OAT and the Sobol-style results:
#   LEFT  - heatmap of normalized sensitivity, rows = terms, cols = outputs
#   RIGHT - dot plot of terms ranked by their mean normalized sensitivity
# sens_mat: rows = outputs, cols = terms (input params for OAT; main effects +
#           interactions for the Sobol-style GSA)
# effect:   optional vector ("main"/"interaction") per column of sens_mat - used
#           to colour the dot plot (Sobol terms only)
sensvarSummaryPlot <- function(sens_mat,
                               effect = NULL,
                               xlab = 'mean sensitivity (normalized)',
                               cex_axis = 1.6,
                               col_main = "darkgreen",
                               col_int  = "darkorange") {

  # normalize & average (rows: terms, cols: outputs)
  normsens      <- normalize(t(sens_mat))
  normsens_mean <- rowMeans(normsens)

  ynames <- rownames(sens_mat)    # outputs
  xnames <- colnames(sens_mat)    # terms (params / sobol terms)

  # sort by importance
  sort_ix <- sort(normsens_mean, decreasing = TRUE, index.return = TRUE)$ix
  n_terms <- length(sort_ix)

  # two‐panel layout with bigger left margin
  par(mar = c(15, 20, 5, 1), mfrow = c(1,2))
  layout(matrix(c(1,1,2), ncol = 3, nrow = 1))

  # LEFT: heatmap
  image(rotate(normsens[sort_ix, , drop = FALSE]), axes = FALSE,
        col = colorRampPalette(c("white", "darkgreen"))(100))
  axis(1,
       at     = seq(0,1,length.out = length(ynames)),
       labels = ynames,
       las    = 3, cex.axis = cex_axis)
  axis(2,
       at     = seq(1,0,length.out = n_terms),
       labels = xnames[sort_ix],
       las    = 1, cex.axis = cex_axis)

  # RIGHT: dot‐plot
  vals   <- normsens_mean[sort_ix]
  eff    <- if (is.null(effect)) NULL else effect[sort_ix]
  lab_ix <- seq_len(n_terms) - 0.5
  par(yaxs = 'i', mar = c(15,1,5,5))
  plot(rev(vals), lab_ix,
       xlab = xlab, ylab = '',
       ylim = c(0, n_terms), type = 'n', yaxt = 'n',
       cex.lab = 1.5,
       cex.axis = 1.5)
  abline(h = lab_ix, col = 'grey', lty = 'dashed')
  if (is.null(eff)) {
    points(rev(vals), lab_ix, col = col_main, pch = 19, cex = 1.5)
  } else {
    rv <- rev(vals); re <- rev(eff)
    points(rv[re == "main"],        lab_ix[re == "main"],
           col = col_main, pch = 19, cex = 1.5)
    points(rv[re == "interaction"], lab_ix[re == "interaction"],
           col = col_int,  pch = 17, cex = 1.5)
    legend("bottomright", legend = c("main effect", "interaction"),
           col = c(col_main, col_int), pch = c(19, 17), cex = 1.1, bty = "n")
  }
  image.plot(legend.only = TRUE,
             zlim = c(0,1),
             col = colorRampPalette(c("white", "darkgreen"))(100),
             horizontal = TRUE,
             legend.args = list(text = 'Relative sensitivity',
                                side = 3, line = 1, cex = 1),
             cex.axis = 3)
}

# oat SA plot function (kept so the original OAT call below is unchanged)
oaatSensvarSummaryPlot <- function(oat_sens_mat,
                                   threshold = 0.01) {
  sensvarSummaryPlot(oat_sens_mat,
                     xlab = 'mean oaat variance (normalized)',
                     cex_axis = 1.6)
}



# Set up params and files for SA ------------------------------------------

# Reference grid, default at mean (0.5)
# alter these fixed values to perform SA elsewhere in input space
fixed_value <- 0.5
ref <- setNames(rep(fixed_value, ncol(inputs)), colnames(inputs))

# List all GaSP emulator .rds files. Prefer emulators/single/ (where the
# single-output em_*.rds live after the folder restructure); fall back to
# em_*.rds at the top level of emul_path. NOTE: bam_/gam_ surrogate models
# saved in emul_path are NOT GaSP emulators (PredictGasp can't read them), so
# they are excluded.
single_emul_dir <- cfg$data_emulators_single_dir
if (dir.exists(single_emul_dir) &&
    length(list.files(single_emul_dir, pattern = "\\.rds$")) > 0) {
  rds_files_all <- list.files(single_emul_dir, pattern = "\\.rds$", full.names = TRUE)
} else {
  rds_files_all <- list.files(emul_path, pattern = "^em_.*\\.rds$", full.names = TRUE)
}


# OAT sensitivity analysis ---------------------------------------------
# which emulators to include in SA
global_param_files <- rds_files_all

# Read them into a named list
global_params_list <- setNames(
  lapply(global_param_files, readRDS),
  tools::file_path_sans_ext(basename(global_param_files))
)

# Run OAT sensitivity on each emulator
global_sens_list <- lapply(global_params_list, function(em) {
  oat_sens_pretrained(ref, em, n = 30)
})

# Stack into a matrix - THIS NEEDS EDITING IF VARS ARE EDITED
global_sens_mat <- do.call(rbind, global_sens_list)
# rownames(global_sens_mat) <- c("Emissions 2030", "Emissions 2040")
# colnames(global_sens_mat) <- c("US phaseouts", "US subsidies")

# Save sensitivity matrix
write.csv(global_sens_mat,
          file = paste0(output_dir, gbl_sa_filename),
          row.names = F)

# Plot and save - FIG 2
png(gbl_plot_path, width = 1400, height = 1100, res = 150)
oaatSensvarSummaryPlot(global_sens_mat, threshold = 0.01)
dev.off()



# Sobol-style global SA across all "Diff" outputs ------------------------------
# Same method as sa_global.R (this folder): fit a bam() surrogate with s() main
# effects + ti() pairwise interactions to emulator predictions on a QMC design
# covering the full input space, then take variance shares S = var(term)/var(yhat)
# per term. Here it is done for ALL Diff outputs on the SAME sample and plotted
# in the OAT style above: every input AND interaction ranked, heatmapped across
# the Diff outputs (circles = main effects, triangles = interactions).

# which Diff outputs to include (single-output emulators, as in prediction_3_qmc.R)
diff_outputs <- c("em_Diff_GtCO2", "em_Diff_EngDem_PJ", "em_Diff_GDP")

# knobs
n_sample <- 50000L   # design points to use (qmc_design.csv holds 2^17)
seed     <- 123
trace    <- FALSE

# design over the full input space (inputs are rescaled to the unit cube [0,1]^d,
# so the QMC design in designs/qmc_design.csv IS the full input space)
design_path <- file.path(cfg$data_designs_dir, "qmc_design.csv")
if (file.exists(design_path)) {
  design <- read.csv(design_path)
} else {
  # fallback: random design in the unit cube
  set.seed(seed)
  if (requireNamespace("lhs", quietly = TRUE)) {
    design <- as.data.frame(lhs::randomLHS(n_sample, ncol(inputs)))
  } else {
    design <- as.data.frame(matrix(runif(n_sample * ncol(inputs)), ncol = ncol(inputs)))
  }
  colnames(design) <- colnames(inputs)
}
set.seed(seed)
samp <- design[sample(nrow(design), min(n_sample, nrow(design))), , drop = FALSE]
rownames(samp) <- NULL
message("Sobol-style GSA sample: ", nrow(samp), " design points")

# predict every Diff emulator on the SAME sample (emulator mean)
samp_preds <- lapply(diff_outputs, function(id) {
  message("Predicting: ", id)
  em   <- readRDS(file.path(single_emul_dir, paste0(id, ".rds")))
  pred <- PredictGasp(samp, em)
  data.frame(samp, prediction = pred$mean)
})

# formula: s() main effects + ti() pairwise interactions (as in sa_global.R)
x <- colnames(inputs)
f <- reformulate(
  c(sprintf("s(%s)", x),
    combn(x, 2, FUN = \(z) sprintf("ti(%s,%s)", z[1], z[2]))),
  response = "prediction"
)

# Sobol-style variance shares (same as sa_global.R); normalize = TRUE rescales
# the shares to sum to 1 per output (approximate - inputs are not perfectly
# orthogonal over the sample, see notes in sa_global.R)
sobol <- function(model, newdata, normalize = FALSE) {
  th   <- as.data.frame(predict(model, newdata = newdata, type = "terms"))
  yhat <- predict(model, newdata = newdata, type = "response")
  S <- vapply(th, var, numeric(1)) / var(yhat)
  if (normalize) S / sum(S) else S
}

# fit once, then reuse saved models. Cached under emul_path with a "bam_sa_"
# prefix so the existing bam_model_*.rds files are left untouched.
load_or_fit <- function(path, fit, ...) {
  if (file.exists(path)) return(readRDS(path))
  m <- fit(...)
  saveRDS(m, path)
  m
}

# variance shares per output: matrix with rows = terms, cols = Diff outputs
sobol_mat <- sapply(seq_along(diff_outputs), function(k) {
  d <- samp_preds[[k]]
  m <- load_or_fit(
    file.path(emul_path, paste0("bam_sa_", diff_outputs[k], ".rds")),
    bam, f, data = d,
    method = "fREML", discrete = TRUE, select = TRUE,
    nthreads = max(1, parallel::detectCores() - 1),
    control = gam.control(trace = trace)
  )
  message(diff_outputs[k], ": adj. R2 = ", round(summary(m)$r.sq, 3),
          ", dev. explained = ", round(summary(m)$dev.expl, 3))
  sobol(m, d, normalize = TRUE)
})
colnames(sobol_mat) <- diff_outputs

# term metadata: main vs interaction + clean labels ("s(x)" -> "x", "ti(x,y)" -> "x:y")
terms  <- rownames(sobol_mat)
effect <- ifelse(grepl("^ti\\(", terms), "interaction", "main")
label  <- ifelse(effect == "interaction",
                 gsub("^ti\\(([^,]+),([^)]+)\\)$", "\\1:\\2", terms),
                 sub("^s\\(([^)]+)\\)$", "\\1", terms))

# results table: raw shares per output + mean normalized share + rank
normsobol <- normalize(sobol_mat)   # rows = terms, cols = outputs (same as in the plot)
res <- data.frame(term = terms, label = label, effect = effect,
                  sobol_mat, norm_mean = rowMeans(normsobol),
                  check.names = FALSE)
res <- res[order(-res$norm_mean), ]
res$rank <- seq_len(nrow(res))
head(res, 15)

# main vs interaction shares per output
print(aggregate(res[, diff_outputs], by = list(effect = res$effect), FUN = sum))

# save full table (term, label, effect, share per Diff output, mean, rank)
write.csv(res, file.path(output_dir, gbl_sobol_filename), row.names = FALSE)

# Plot in the OAT style: heatmap of terms x Diff outputs + ranked dot plot of
# the mean normalized share (circles = main effects, triangles = interactions)
sobol_mat_plot <- t(sobol_mat)              # rows = outputs, cols = terms (as the plot fn expects)
colnames(sobol_mat_plot) <- label
png(gbl_sobol_plot_path, width = 2000, height = 1800, res = 150)
sensvarSummaryPlot(sobol_mat_plot, effect = effect,
                   xlab = "mean sobol variance share (normalized)",
                   cex_axis = 1.0)
dev.off()
