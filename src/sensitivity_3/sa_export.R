# gsa_export.R -----------------------------------------------------------------
# Runs a global sensitivity analysis on trained emulators (emulators/single/ and
# emulators/gam/) and exports plain CSVs for the Python plotting script
# (plot_gsa.py). No plotting is done here.
#
# Outputs (in <data_path>/gsa/):
#   gsa_indices.csv       long format: emulator, emulator_type, N, replicate,
#                         realisation, variable, index (S1/ST), value
#   gsa_second_order.csv  optional pairwise S2: emulator, var1, var2, value
#   design_preds.csv      one big Sobol' design + emulator predictions
#                         (for main-effect curves, hexbins, ridgelines)
#   gsa_meta.json         settings used, so Python knows what it is reading
#
# Indices use Jansen's estimator on a Sobol' A/B design: ONE scrambled Sobol'
# sequence with 2d columns, split into A (first d) and B (last d). Repeating
# over several scrambles ("replicates") gives error bars; running at several
# N gives the convergence plot.
 
library(dplyr)
library(jsonlite)
library(this.path)
library(sensitivity)
if (requireNamespace("mgcv", quietly = TRUE)) library(mgcv)   # for gam emulators
 
source(file.path(this.path::this.dir(), "setup_paths.R"))
source_uq()   # provides PredictGasp()
 
# Paths ------------------------------------------------------------------------
input_path_rescaled <- paste0(data_path, "scenarios/lhc_scenarios_rescaled.csv")
emulator_root       <- paste0(data_path, "emulators/")
output_dir          <- paste0(data_path, "gsa/")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
 
# ---- KNOBS: edit these --------------------------------------------------------
# Which emulators: type = subfolder of emulators/ ("single" or "gam"), name = .rds file
emulator_selections <- data.frame(
  type = c("single"),                      # e.g. c("single", "single", "gam")
  name = c("em_RB_GtCO2"),                 # e.g. c("em_RB_GtCO2", "em_No_RB_GtCO2", "em_Diff_GtCO2")
  stringsAsFactors = FALSE
)
 
N_levels   <- 2^(9:12)     # Sobol' base sizes; the largest is the "final" result,
                           # the smaller ones feed the convergence plot.
                           # Each needs N*(d+2) emulator predictions per replicate.
                           # Quick test: 2^(8:10)
n_rep      <- 10           # independent scrambles per N (error bars). Quick test: 3
seed_gsa   <- 31
 
uq_mode    <- "DRAW"       # "NONE"   = emulator mean only
                           # "DRAW"   = one random draw N(mean, sd) per replicate
                           # "BOUNDS" = lower95 / mean / upper95 surfaces
 
do_second_order <- FALSE   # pairwise S2 (noisier and more expensive)
second_order_N  <- 2^11
 
n_sample   <- 2^15         # size of the design saved for the main-effect plots
# -------------------------------------------------------------------------------
 
uq_mode <- match.arg(toupper(uq_mode), c("NONE", "DRAW", "BOUNDS"))
 
input_df_rescaled <- read.csv(input_path_rescaled)
params <- setdiff(names(input_df_rescaled), "scenario")
d <- length(params)
 
# Helpers ----------------------------------------------------------------------
 
# Scrambled Sobol' points in [0,1]^dim
sobol_unit <- function(n, dim, seed) {
  if (requireNamespace("qrng", quietly = TRUE)) {
    qrng::sobol(n, d = dim, randomize = "digital.shift", seed = seed)
  } else if (requireNamespace("randtoolbox", quietly = TRUE)) {
    randtoolbox::sobol(n, dim = dim, scrambling = 1, seed = seed)
  } else {
    stop("Install 'qrng' or 'randtoolbox' for Sobol' sequences.")
  }
}
 
# Predict from either emulator type, in chunks. Returns mean, sd and 95% bounds.
# (Bounds are mean +/- 1.96 sd for both types so they are consistent. For gam
# emulators sd is the standard error of the fitted mean.)
predict_emulator <- function(emulator, X, chunk = 25000) {
  X <- as.data.frame(X)
  idx <- split(seq_len(nrow(X)), ceiling(seq_len(nrow(X)) / chunk))
  parts <- lapply(idx, function(i) {
    Xi <- X[i, , drop = FALSE]
    if (inherits(emulator, "gam")) {
      p <- predict(emulator, newdata = Xi, se.fit = TRUE)
      list(mean = as.numeric(p$fit), sd = as.numeric(p$se.fit))
    } else {
      p <- PredictGasp(Xi, emulator)
      list(mean = as.numeric(p$mean), sd = as.numeric(p$sd))
    }
  })
  m <- unlist(lapply(parts, `[[`, "mean"), use.names = FALSE)
  s <- unlist(lapply(parts, `[[`, "sd"),   use.names = FALSE)
  list(mean = m, sd = s, lower95 = m - 1.96 * s, upper95 = m + 1.96 * s)
}
 
# The output vector(s) the GSA is run on, depending on uq_mode
make_realisations <- function(pred, mode) {
  switch(mode,
    NONE   = list(mean = pred$mean),
    DRAW   = list(draw = rnorm(length(pred$mean), pred$mean, pmax(pred$sd, 0))),
    BOUNDS = list(lower95 = pred$lower95, mean = pred$mean, upper95 = pred$upper95))
}
 
# First-order and total-order indices for one A/B design `x` and output `y`.
# (tell() fills in x by reference in the calling frame, hence the wrapper.)
jansen_indices <- function(x, y) {
  tell(x, y)
  list(S1 = as.numeric(x$S$original), ST = as.numeric(x$T$original))
}
 
split_AB <- function(m, d, params) {
  X1 <- as.data.frame(m[, 1:d, drop = FALSE]);           names(X1) <- params
  X2 <- as.data.frame(m[, (d + 1):(2 * d), drop = FALSE]); names(X2) <- params
  list(X1 = X1, X2 = X2)
}
 
# Main loop --------------------------------------------------------------------
indices_list <- list()
second_list  <- list()
sample_list  <- list()
 
X_sample <- as.data.frame(sobol_unit(n_sample, d, seed_gsa))
names(X_sample) <- params
 
for (k in seq_len(nrow(emulator_selections))) {
  type <- emulator_selections$type[k]
  name <- emulator_selections$name[k]
  message("=== Emulator: ", name, " (", type, ") ===")
  emulator <- readRDS(paste0(emulator_root, type, "/", name, ".rds"))
 
  # Saved design + predictions for main-effect / hexbin / ridgeline plots
  ps <- predict_emulator(emulator, X_sample)
  sample_list[[k]] <- data.frame(
    X_sample,
    prediction = ps$mean, pred_sd = ps$sd, lower95 = ps$lower95, upper95 = ps$upper95,
    emulator = name, emulator_type = type, sample_id = seq_len(n_sample)
  )
 
  # Sobol' indices over N levels x replicates
  for (N in N_levels) {
    for (rep in seq_len(n_rep)) {
      seed <- seed_gsa + rep
      AB <- split_AB(sobol_unit(N, 2 * d, seed), d, params)
      x  <- sensitivity::soboljansen(model = NULL, X1 = AB$X1, X2 = AB$X2, nboot = 0)
 
      Xd <- as.data.frame(x$X); names(Xd) <- params
      pred <- predict_emulator(emulator, Xd)      # one predict call serves all realisations
      set.seed(seed)
      reals <- make_realisations(pred, uq_mode)
 
      for (rn in names(reals)) {
        ind <- jansen_indices(x, reals[[rn]])
        indices_list[[length(indices_list) + 1]] <- data.frame(
          emulator = name, emulator_type = type, N = N, replicate = rep,
          realisation = rn,
          variable = rep(params, 2),
          index    = rep(c("S1", "ST"), each = d),
          value    = c(ind$S1, ind$ST)
        )
      }
    }
    message("  N = ", N, " done (", n_rep, " replicates)")
  }
 
  # Optional pairwise second-order indices (emulator mean, one scramble)
  if (do_second_order) {
    tryCatch({
      AB <- split_AB(sobol_unit(second_order_N, 2 * d, seed_gsa), d, params)
      x  <- sensitivity::sobol(model = NULL, X1 = AB$X1, X2 = AB$X2,
                               order = 2, nboot = 0)
      Xd <- as.data.frame(x$X); names(Xd) <- params
      tell(x, predict_emulator(emulator, Xd)$mean)
      S  <- x$S
      is2 <- grepl("\\*", rownames(S))
      pr  <- do.call(rbind, strsplit(rownames(S)[is2], "\\*"))
      second_list[[length(second_list) + 1]] <- data.frame(
        emulator = name, var1 = pr[, 1], var2 = pr[, 2], value = S$original[is2]
      )
    }, error = function(e) message("  Second-order step failed: ", conditionMessage(e)))
  }
}
 
# Write outputs ----------------------------------------------------------------
write.csv(do.call(rbind, indices_list), paste0(output_dir, "gsa_indices.csv"), row.names = FALSE)
write.csv(do.call(rbind, sample_list),  paste0(output_dir, "design_preds.csv"), row.names = FALSE)
if (length(second_list) > 0) {
  write.csv(do.call(rbind, second_list), paste0(output_dir, "gsa_second_order.csv"), row.names = FALSE)
}
 
jsonlite::write_json(
  list(params = params, uq_mode = uq_mode, N_levels = N_levels, n_rep = n_rep,
       n_sample = n_sample, seed = seed_gsa, emulators = emulator_selections$name),
  paste0(output_dir, "gsa_meta.json"), auto_unbox = TRUE, pretty = TRUE
)
 
message("Saved GSA exports to ", output_dir)
 