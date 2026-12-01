# src/predict_4/pred_plots.R ---------------------------------------------------------
# Predictions needed by the Python plotting script
# src/plot_5/plot_preds.py -- the drop-in Python replacement for
# plot_sobol.py, which tried to evaluate the R .rds emulators from Python.
#
# The .rds emulators can only be evaluated in R (readRDS + PredictGasp, see
# imported_code/UQ/Gasp.R), so this script pre-computes EVERY emulator
# prediction the plots need, on the exact grids the plots use, and writes them
# as CSVs to data/predictions/:
#
#   plot_bg_lhs.csv             - LHS background sample used to marginalise the
#                                 partial-dependence plot (bg_id + ACTIVE[-1])
#   plot_pd_preds.csv           - partial-dependence design: var_pd grid x bg
#                                 (all inputs + prediction, pred_sd, lower95,
#                                  upper95, emulator, grid_value, bg_id)
#   plot_interaction_preds.csv  - 2-D grid over (var_map_x, var_map_y), all
#                                 other inputs fixed (same columns, no bg_id)
#   plot_scenario_preds.csv     - var_pd grid x scenario levels of var_map_x
#                                 (+ reb_level column)
#   plot_combined_preds.csv     - global scenario predictions + policy factor
#                                 columns (input for the plots_old_source.ipynb
#                                 emissions KDE plot; only when make_combined)
#
# The Sobol-index CSV behind the bar chart (1_sobol_bar.png) is NOT produced
# here: it is written by sensitivity_3/sa_global.R to the figures dir and read
# directly by the Python script.
#
# Usage:
#   Rscript src/predict_4/pred_plots.R
# -------------------------------------------------------------------------------

library(lhs)
library(this.path)
library(dplyr)
library(ggplot2)

# Paths & setup: source setup_paths.R (same pattern as the other predict_4/ scripts)
source(file.path(this.path::this.dir(), "..", "setup_paths.R"))
source_uq()   # sources Gasp.R (PredictGasp) from imported_code, then restores wd

# ---- KNOBS: edit these --------------------------------------------------------
# Emulators to predict with (default: every single-output emulator in single/)
emulator_selections <- tools::file_path_sans_ext(
  list.files(cfg$data_emulators_single_dir, pattern = "\\.rds$")) #TODO generalise
emulator_selections <- emulator_selections[c(1:3)]

# The three inputs the plots vary (rescaled 0-1 space); every other input is
# held at ref_value. KEEP IN SYNC with ACTIVE in plot_preds.py.
ACTIVE    <- c("trans_turnover", "trans_rebound", "heat_rebound")
var_pd    <- ACTIVE[1]   # x-axis of the partial-dependence plot & scenario lines
var_map_x <- ACTIVE[2]   # x-axis of the interaction heatmap / uncertainty map
var_map_y <- ACTIVE[1]   # y-axis of the interaction heatmap / uncertainty map
# TODO other inputs currently fixed, do we want to vary?
ref_value <- 0.5         # value for every non-active input 

n_bg        <- 170                      # background LHS size (matches plot_sobol.py)
seed_bg     <- 0
n_grid      <- 60                       # points on the 1-D grids (PD, scenario lines)
n_map       <- 40                       # points per axis on the 2-D grid
scen_levels <- c(0, 1)         # levels of var_map_x for the scenario lines

make_combined <- TRUE                   # also write plot_combined_preds.csv
n_iterations  <- 20000                  # LHS size per fixed rebound scenario (as in pred.R)
seed_scen     <- 1
# -------------------------------------------------------------------------------

# Inputs ------------------------------------------------------------------------
input_path_rescaled <- paste0(tools::file_path_sans_ext(cfg$data_scen_levels),
                              "_rescaled.csv")

lhc_rescaled <- read.csv(input_path_rescaled)
params <- setdiff(names(lhc_rescaled), cfg$vars$id_col)
stopifnot(all(ACTIVE %in% params))

output_dir <- cfg$data_predictions_dir
invisible(dir.create(output_dir, recursive = TRUE, showWarnings = FALSE))
fig_dir <- cfg$data_figures_dir
invisible(dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE))




# Helper: full input data.frame (all params, emulator column order) from the
# three active values (vectors of equal length = n rows)
make_input <- function(v1, v2, v3) {
  m <- as.data.frame(matrix(ref_value, nrow = length(v1), ncol = length(params)))
  names(m) <- params
  m[[ACTIVE[1]]] <- v1
  m[[ACTIVE[2]]] <- v2
  m[[ACTIVE[3]]] <- v3
  m[, params]
}

# ---- Designs ------------------------------------------------------------------

# Background LHS sample over the two active inputs NOT on the PD axis
set.seed(seed_bg)
bg <- as.data.frame(randomLHS(n_bg, length(ACTIVE) - 1))
names(bg) <- ACTIVE[-1]
bg$bg_id <- seq_len(n_bg)
write.csv(bg, file.path(output_dir, "plot_bg_lhs.csv"), row.names = FALSE)

grid <- seq(0, 1, length.out = n_grid)

# 1. partial-dependence design: var_pd grid x background
pd_design <- do.call(rbind, lapply(grid, function(g) {
  d <- make_input(rep(g, n_bg), bg[[ACTIVE[2]]], bg[[ACTIVE[3]]])
  d$grid_value <- g
  d$bg_id      <- bg$bg_id
  d
}))

# 2. 2-D grid over (var_map_x, var_map_y); third active input fixed
gmap <- seq(0, 1, length.out = n_map)
map_design <- make_input(
  rep(gmap, times = n_map),        # var_map_y = ACTIVE[1]
  rep(gmap, each  = n_map),        # var_map_x = ACTIVE[2]
  rep(ref_value, n_map^2)          # ACTIVE[3] fixed
)

# 3. scenario lines: var_pd grid x scenario levels of var_map_x
scen_design <- do.call(rbind, lapply(scen_levels, function(lvl) {
  d <- make_input(grid, rep(lvl, n_grid), rep(ref_value, n_grid))
  d$reb_level <- lvl
  d
}))

# ---- Plot the designs (diagnostics; printed + saved to the figures dir) --------

# base plot: grey cloud = overlay_df (the training design), red/colored = design_df
plot_design <- function(design_df, x_var, y_var, title = "",
                        overlay_df = lhc_rescaled, color_var = NULL) {
  p <- ggplot(design_df, aes(x = .data[[x_var]], y = .data[[y_var]]))
  if (!is.null(overlay_df)) {
    p <- p + geom_point(data = overlay_df,
                        aes(x = .data[[x_var]], y = .data[[y_var]]),
                        inherit.aes = FALSE,
                        color = "grey70", alpha = 0.3, size = 1)
  }
  if (is.null(color_var)) {
    p <- p + geom_point(color = "red", size = 1.2)
  } else {
    p <- p + geom_point(aes(color = factor(.data[[color_var]])), size = 1.2)
  }
  p + labs(x = x_var, y = y_var, color = color_var, title = title) +
    theme_minimal()
}

# 1. background LHS cloud over the two marginalised inputs (its own 2-D space;
#    bg has no ACTIVE[1] column, so it cannot be overlaid on the plots below)
p_bg <- plot_design(bg, ACTIVE[2], ACTIVE[3], overlay_df = NULL,
                    title = paste("Background LHS sample over", ACTIVE[2], "x", ACTIVE[3]))

# 2. PD design: the SWEPT var (ACTIVE[1] == grid_value) must be on an axis,
#    otherwise the 60 stripes are invisible -> x = ACTIVE[1], y = a bg var
p_pd <- plot_design(pd_design, ACTIVE[1], ACTIVE[2],
                    title = paste0("PD design: vertical stripes at each grid value of ",
                                   ACTIVE[1]))

# 3. map design: full lattice over the two mapped vars (x = ACTIVE[2], y = ACTIVE[1])
p_map <- plot_design(map_design, ACTIVE[2], ACTIVE[1],
                     title = paste0("Map design: lattice over (", ACTIVE[2], ", ",
                                    ACTIVE[1], ")"))

# 4. scenario design: swept var on x, scenario level on y, colored by level
#    (on (ACTIVE[2], ACTIVE[3]) every level collapses to one point)
p_scen <- plot_design(scen_design, ACTIVE[1], ACTIVE[2],
                      title = "Scenario design: one horizontal line per rebound level",
                      color_var = "reb_level")

design_plots <- list(plot_design_bg = p_bg, plot_design_pd = p_pd,
                     plot_design_map = p_map, plot_design_scen = p_scen)
for (nm in names(design_plots)) {
  print(design_plots[[nm]])   # shows in RStudio / interactive sessions
  ggsave(file.path(fig_dir, paste0(nm, ".png")), design_plots[[nm]],
         width = 7, height = 6, dpi = 100)
  message("saved ", file.path(fig_dir, paste0(nm, ".png")))
}



# ---- Predict with every selected emulator --------------------------------------
predict_design <- function(design) {
  res <- lapply(emulator_selections, function(sel) {
    message("Predicting ", sel, " on ", nrow(design), " points")
    em <- readRDS(file.path(cfg$data_emulators_single_dir, paste0(sel, ".rds")))
    p  <- PredictGasp(design[, params], em)
    cbind(design,
          prediction = p$mean,
          pred_sd    = p$sd,
          lower95    = p$lower95,
          upper95    = p$upper95,
          emulator   = sel)
  })
  do.call(rbind, res)
}

write.csv(predict_design(pd_design),
          file.path(output_dir, "plot_pd_preds.csv"), row.names = FALSE)
write.csv(predict_design(map_design),
          file.path(output_dir, "plot_interaction_preds.csv"), row.names = FALSE)
write.csv(predict_design(scen_design),
          file.path(output_dir, "plot_scenario_preds.csv"), row.names = FALSE)
message("Wrote plot_pd_preds.csv, plot_interaction_preds.csv, plot_scenario_preds.csv to ",
        output_dir)

# ---- Combined scenario predictions (input for the plots_old_source.ipynb KDE plot) ----
# Same global design as pred.R: rebound params on a 0 / 0.5 / 1 grid,
# power params LHS-sampled; then the policy factors from the original
# plotting_4.R (now archived in Emulation/4_chop/) are added.
if (make_combined) {

  add_policy_factors <- function(df) {
    df %>%
      mutate(
        pw_transition_tri = factor(
          case_when(
            lead_solar == 0 & lead_onshore == 0 &
              cr_solar == 0 & cr_wind == 0 ~ "Fast transition",
            lead_solar == 0.5 & lead_onshore == 0.5 &
              cr_solar == 0.5 & cr_wind == 0.5 ~ "Mid-speed transition",
            lead_solar == 1 & lead_onshore == 1 &
              cr_solar == 1 & cr_wind == 1 ~ "Slow transition"),
          levels = c("Fast transition", "Mid-speed transition", "Slow transition")),
        pw_transition = factor(
          case_when(
            lead_solar <= 0.33 & lead_onshore <= 0.33 &
              cr_solar <= 0.33 & cr_wind <= 0.33 ~ "Fast transition",
            lead_solar > 0.33 & lead_solar <= 0.66 & lead_onshore > 0.33 &
              lead_onshore <= 0.66 & cr_solar > 0.33 & cr_solar <= 0.66 &
              cr_wind > 0.33 & cr_wind <= 0.66 ~ "Mid-speed transition",
            lead_solar > 0.66 & lead_onshore > 0.66 &
              cr_solar > 0.66 & cr_wind > 0.66 ~ "Slow transition"),
          levels = c("Fast transition", "Mid-speed transition", "Slow transition")),
        reb_turn_tri = factor(
          case_when(
            heat_rebound == 0 & trans_rebound == 0 &
              heat_turnover == 0 & trans_turnover == 0 ~ "Low rebound & turnover",
            heat_rebound == 1 & trans_rebound == 1 &
              heat_turnover == 1 & trans_turnover == 1 ~ "High rebound & turnover",
            heat_rebound == 0.5 & trans_rebound == 0.5 &
              heat_turnover == 0.5 & trans_turnover == 0.5 ~ "Mid rebound & turnover",
            heat_rebound == 0 & trans_rebound == 0 &
              heat_turnover == 1 & trans_turnover == 1 ~ "Low rebound, high turnover",
            heat_rebound == 1 & trans_rebound == 1 &
              heat_turnover == 0 & trans_turnover == 0 ~ "High rebound, low turnover"),
          levels = c("High rebound & turnover", "Low rebound & turnover",
                     "Mid rebound & turnover",
                     "Low rebound, high turnover", "High rebound, low turnover")),
        rebound = factor(
          case_when(
            heat_rebound <= 0.33 & trans_rebound <= 0.33 ~ "Low rebound",
            heat_rebound > 0.33 & heat_rebound <= 0.66 & trans_rebound > 0.33 &
              trans_rebound <= 0.66 ~ "Mid rebound",
            heat_rebound > 0.66 & trans_rebound > 0.66 ~ "High rebound",
            .default = "Mixed rebound"),
          levels = c("Low rebound", "Mid rebound", "High rebound", "Mixed rebound")),
        turnover = factor(
          case_when(
            heat_turnover <= 0.33 & trans_turnover <= 0.33 ~ "Low turnover",
            heat_turnover > 0.33 & heat_turnover <= 0.66 & trans_turnover > 0.33 &
              trans_turnover <= 0.66 ~ "Mid turnover",
            heat_turnover > 0.66 & trans_turnover > 0.66 ~ "High turnover",
            .default = "Mixed turnover"),
          levels = c("Low turnover", "Mid turnover", "High turnover", "Mixed turnover")),
        combined = factor(
          paste(rebound, turnover, sep = " - "),
          levels = c(
            "Low rebound - Low turnover", "Low rebound - Mid turnover",
            "Low rebound - High turnover", "Mid rebound - Low turnover",
            "Mid rebound - Mid turnover", "Mid rebound - High turnover",
            "High rebound - Low turnover", "High rebound - Mid turnover",
            "High rebound - High turnover", "Mixed rebound - Mixed turnover",
            "Mixed rebound - High turnover", "Mixed rebound - Mid turnover",
            "Mixed rebound - Low turnover", "High rebound - Mixed turnover",
            "Mid rebound - Mixed turnover", "Low rebound - Mixed turnover")))
  }

  rebound_params <- c("heat_rebound", "trans_rebound", "heat_turnover", "trans_turnover")
  power_params   <- setdiff(params, rebound_params)

  grid_vals <- rbind(c(0, 0, 0, 0), c(0.5, 0.5, 0.5, 0.5), c(1, 1, 1, 1))
  fixed_df  <- as.data.frame(grid_vals)
  names(fixed_df) <- rebound_params

  set.seed(seed_scen)
  input_dfs <- lapply(seq_len(nrow(fixed_df)), function(i) {
    lhs_m <- randomLHS(n_iterations, length(power_params))
    colnames(lhs_m) <- power_params
    fixed_part <- as.data.frame(matrix(rep(unlist(fixed_df[i, ]), n_iterations),
                                       nrow = n_iterations, byrow = TRUE))
    names(fixed_part) <- rebound_params
    cbind(fixed_part, as.data.frame(lhs_m))[, params]
  })
  names(input_dfs) <- paste0("id_", seq_along(input_dfs))

  all_results <- list()
  for (sel in emulator_selections) {
    message("Combined predictions: ", sel)
    em <- readRDS(file.path(cfg$data_emulators_single_dir, paste0(sel, ".rds")))
    for (id_name in names(input_dfs)) {
      input_df <- input_dfs[[id_name]]
      p <- PredictGasp(input_df, em)
      all_results[[paste0(sel, "_", id_name)]] <- cbind(
        input_df, prediction = p$mean, emulator = sel,
        id = id_name, sample_id = seq_len(nrow(input_df)))
    }
  }
  combined <- do.call(rbind, all_results)
  rownames(combined) <- NULL
  combined <- add_policy_factors(combined)

  write.csv(combined, file.path(output_dir, "plot_combined_preds.csv"), row.names = FALSE)
  message("Wrote plot_combined_preds.csv (", nrow(combined), " rows) to ", output_dir)
}
