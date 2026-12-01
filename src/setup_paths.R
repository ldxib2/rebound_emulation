# Emulation/code/setup_paths.R ---------------------------------------------------
# Single entry point for path configuration. Source this at the TOP of every
# script instead of hand-rolled setwd()/source() blocks. Scripts live in
# subfolders of this dir (design/, plot/, predict/, sensitivity/, train/), so:
#
#   source(file.path(this.path::this.dir(), "..", "setup_paths.R"))  # from a subfolder
#   source(file.path(this.path::this.dir(), "setup_paths.R"))       # from Emulation/code itself
#
# All locations are configured ONCE in the "paths" block of
# Emulation/code/config/config.json as MODULAR entries that are BUILT UP here,
# from the root down (no duplicated "Emulation/data/..." prefixes in the values):
#   "repo_root": ""                - "" = auto-detect (default), else an absolute path
#   "code_dir": "Emulation/code",  - the main folders, relative to repo_root
#   "data_dir": "Emulation/data",
#   "code_*": ...                  - relative to code_dir, e.g.
#     "code_config_file": "config/config.json",
#     "code_uq_file": "imported_code/UQ/Gasp.R",
#     "code_data_outputs_dir": "plot/data_outputs"
#   "data_*": ...                  - relative to data_dir, e.g.
#     "data_sim_dir": "simulation_data",
#     "data_scen_levels": "scenarios/lhc_scenarios.csv",
#     "data_predictions_dir": "predictions"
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
  # getting a starting directory, walk up until we find the folder containing both
  # setup_paths.R and config/config.json (i.e. <repo_root>/Emulation/code).
  find_code_dir <- function(start) {
    d <- normalizePath(start, mustWork = FALSE)
    for (i in seq_len(6)) {
      if (file.exists(file.path(d, "setup_paths.R")) &&
          file.exists(file.path(d, "config", "config.json"))) {
        return(d)
      }
      parent <- dirname(d)
      if (parent == d) break
      d <- parent
    }
    stop("setup_paths.R: could not locate the code dir (setup_paths.R + config/config.json) from: ", start)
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
  config <- jsonlite::fromJSON(file.path(code_dir, "config", "config.json"))
  paths_cfg <- config$paths
  if (is.null(paths_cfg)) {
    stop("config.json has no \"paths\" block - see the header of setup_paths.R for the expected keys.")
  }

  # Repo root: config override, else auto-detect -------------------------------------
  # This file lives in <repo_root>/Emulation/code, so auto-detect is TWO levels up
  # from code_dir (dirname(code_dir) would be <repo_root>/Emulation - one too low).
  repo_root <- paths_cfg$repo_root
  if (is.null(repo_root) || !nzchar(repo_root)) repo_root <- dirname(dirname(code_dir))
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
  cfg$config_file <- file.path(code_dir, "config", "config.json")  # absolute path to this config.json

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
