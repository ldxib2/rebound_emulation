# src/setup_paths.R -------------------------------------------------------------
# Single entry point for path configuration. Source this at the TOP of every
# script instead of hand-rolled setwd()/source() blocks. Scripts live in
# subfolders of this dir (design_1/, train_2/, sensitivity_3/, predict_4/, plot_5/), so:
#
#   source(file.path(this.path::this.dir(), "..", "setup_paths.R"))  # from a subfolder
#   source(file.path(this.path::this.dir(), "setup_paths.R"))       # from src itself
#
# All locations are configured ONCE in the "paths" block of
# config/config.json (at the repo root) as MODULAR entries that are BUILT UP
# here, from the root down (no duplicated "data/..." prefixes in the values):
#   "repo_root": ""                - "" = auto-detect (default), else an absolute path
#   "code_dir": "src/",            - the main folders, relative to repo_root
#   "data_dir": "data/",
#   "code_*": ...                  - relative to code_dir, e.g.
#     "code_imported_code_dir": "imported_code",
#     "code_uq_file": "imported_code/UQ/Gasp.R",
#     "code_data_outputs_dir": "plot_5/data_outputs"
#   "data_*": ...                  - relative to data_dir, e.g.
#     "data_sim_dir": "simulation_data/",
#     "data_scen_levels": "scenarios/lhc_scenarios.csv",
#     "data_predictions_dir": "predictions/"
#   any other entry (e.g. "config_file": "config/config.json") is relative to
#   repo_root - that is where config.json itself now lives.
#
# After sourcing, the calling environment gets ONE config object (plus two small
# extras that the imported code needs):
#   cfg                - everything in one named list:
#                        * every "paths" entry resolved to an ABSOLUTE path, built up
#                          as repo_root -> code_dir/data_dir -> code_*/data_* children
#                          (plus cfg$config_file, the absolute path to config.json)
#                        * the other config.json blocks (parameters, vars, n_scens,
#                          sampling_method, ...) merged in directly
#                        Use these in scripts, e.g. cfg$data_dir, cfg$data_predictions_dir,
#                        file.path(cfg$data_figures_dir, "x.png"), cfg$vars$id_col
#   IMPORTED_CODE_DIR  - absolute path to imported_code; the imported files
#                        (Gasp.R, BuildEmulator*.R) use it as a fallback to locate
#                        their sibling files
#   source_uq()        - sources cfg$code_uq_file (Gasp.R) and restores the wd
# The working directory is also set to cfg$repo_root (repo convention: all other
# paths are relative to the repo root).

# All setup runs inside local() so no helper variables leak into the calling
# environment - only cfg (here), IMPORTED_CODE_DIR and source_uq() remain.
cfg <- local({

  # Locate this file (works under Rscript, source() and RStudio) -------------------
  # This file may be sourced from scripts in subfolders of the code dir, so after
  # getting a starting directory, walk up until we find the folder containing
  # setup_paths.R (i.e. <repo_root>/src).
  find_code_dir <- function(start) {
    d <- normalizePath(start, mustWork = FALSE)
    for (i in seq_len(6)) {
      if (file.exists(file.path(d, "setup_paths.R"))) {
        return(d)
      }
      parent <- dirname(d)
      if (parent == d) break
      d <- parent
    }
    stop("setup_paths.R: could not locate the code dir (setup_paths.R) from: ", start)
  }

  # Repo root auto-detect: the first ancestor of the code dir that contains
  # config/config.json, i.e. <repo_root> itself (this file lives in <repo_root>/src).
  find_repo_root <- function(code_dir) {
    d <- code_dir
    for (i in seq_len(6)) {
      if (file.exists(file.path(d, "config", "config.json"))) {
        return(d)
      }
      parent <- dirname(d)
      if (parent == d) break
      d <- parent
    }
    stop("setup_paths.R: could not locate the repo root (config/config.json) from: ", code_dir)
  }

  if (requireNamespace("this.path", quietly = TRUE)) {
    start <- this.path::this.dir()   # dir of THIS file, even when sourced from a subfolder
  } else {
    # fallback for plain Rscript without the this.path package: start from the
    # top-level script's dir (which may be a subfolder), then walk up
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    start <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
  }
  code_dir <- normalizePath(find_code_dir(start))

  # Config ---------------------------------------------------------------------------
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package 'jsonlite' is required to read config.json - please install it.")
  }
  # Bootstrap: read config.json from the auto-detected repo root
  # (<repo_root>/config/config.json); paths$repo_root can override the root below.
  repo_root_boot <- find_repo_root(code_dir)
  config_boot <- file.path(repo_root_boot, "config", "config.json")
  config <- jsonlite::fromJSON(config_boot)
  paths_cfg <- config$paths
  if (is.null(paths_cfg)) {
    stop("config.json has no \"paths\" block - see the header of setup_paths.R for the expected keys.")
  }

  # Repo root: config override, else auto-detect -------------------------------------
  # This file lives in <repo_root>/src, so auto-detect is the first ancestor of the
  # code dir that contains config/config.json (found above as repo_root_boot).
  repo_root <- paths_cfg$repo_root
  if (is.null(repo_root) || !nzchar(repo_root)) repo_root <- repo_root_boot
  repo_root <- normalizePath(repo_root, mustWork = TRUE)

  # cfg: ONE object with everything ----------------------------------------------------
  # First the non-"paths" blocks of config.json (parameters, vars, n_scens, ...),
  # then every "paths" entry as an ABSOLUTE path built up from the root: the main
  # folders (repo_root, code_dir, data_dir), then every "code_*" entry against
  # code_dir and every "data_*" entry against data_dir (any other entry is taken
  # relative to repo_root). Scripts should use cfg$<name> (e.g. cfg$data_dir,
  # cfg$data_predictions_dir) or file.path(cfg$data_figures_dir, "plot.png")
  # instead of hard-coding prefixes.
  cfg <- config[setdiff(names(config), "paths")]
  cfg$repo_root <- repo_root
  cfg$code_dir  <- file.path(repo_root, paths_cfg$code_dir)
  cfg$data_dir  <- file.path(repo_root, paths_cfg$data_dir)

  path_keys <- setdiff(names(paths_cfg), c("repo_root", "code_dir", "data_dir"))
  for (k in path_keys) {
    parent <- if (startsWith(k, "code_")) {
      cfg$code_dir
    } else if (startsWith(k, "data_")) {
      cfg$data_dir
    } else {
      repo_root
    }
    cfg[[k]] <- file.path(parent, paths_cfg[[k]])
  }
  # absolute path to config.json: normally paths$config_file (resolved against
  # repo_root in the loop above); fall back to the bootstrap location
  if (is.null(cfg$config_file)) cfg$config_file <- config_boot

  cfg   # <- return value of local(): the one config object
})

# Absolute path to imported_code, for the imported files' fallback resolution --------
IMPORTED_CODE_DIR <- cfg$code_imported_code_dir

setwd(cfg$repo_root)   # repo convention: all other paths are relative to the repo root

# Source the UQ/GaSP code (Gasp.R) and restore the working directory ------------------
source_uq <- function() {
  source(cfg$code_uq_file)
  setwd(cfg$repo_root)
  invisible(NULL)
}
