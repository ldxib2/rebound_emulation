# Emulation/code/setup_paths.R ---------------------------------------------------
# Single entry point for path configuration. Source this at the TOP of every
# script instead of hand-rolled setwd()/source() blocks:
#
#   source(file.path(this.path::this.dir(), "setup_paths.R"))
#
# All locations are configured in Emulation/code/config/config.json:
#   "paths"."repo_root"      absolute path to the repo root; "" = auto-detect
#                            (this file lives in <repo_root>/Emulation/code)
#   "paths"."imported_code"  location of the imported UQ/BuildEmulator code
#   "paths"."uq_file"        GaSP entry point sourced by source_uq()
#   "paths"."data"           data directory
#   "scen_levels_path"       raw scenario levels csv (top level; used by
#                            prediction_3.R / bases_prediction_3b.R)
# Everything except "repo_root" is relative to the repo root.
#
# After sourcing, the following are available in the calling environment:
#   repo_root, script_dir, wd  - absolute repo root, this code dir, alias for repo_root
#   config, config_path        - parsed config.json and its path
#   imported_code_path, uq_path, data_path - repo-root-relative paths (as before)
#   IMPORTED_CODE_DIR          - absolute path to imported_code; the imported
#                                files (Gasp.R, BuildEmulator*.R) use it as a
#                                fallback to locate their sibling files
#   source_uq()                - sources uq_path (Gasp.R) and restores wd

# Locate this file (works under Rscript, source() and RStudio) -------------------
if (requireNamespace("this.path", quietly = TRUE)) {
  script_dir <- this.path::this.dir()
} else {
  # fallback for plain Rscript without the this.path package
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
}
script_dir <- normalizePath(script_dir)
code_dir   <- script_dir

# Config --------------------------------------------------------------------------
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Package 'jsonlite' is required to read config.json - please install it.")
}
config_path <- file.path(code_dir, "config", "config.json")
config <- jsonlite::fromJSON(config_path)
paths_cfg <- config$paths
if (is.null(paths_cfg)) {
  stop("config.json has no \"paths\" block - see the header of setup_paths.R for the expected keys.")
}

# Repo root: config override, else auto-detect ------------------------------------
# This file lives in <repo_root>/Emulation/code, so auto-detect is TWO levels up
# from code_dir (dirname(code_dir) would be <repo_root>/Emulation - one too low).
repo_root <- paths_cfg$repo_root
if (is.null(repo_root) || !nzchar(repo_root)) repo_root <- dirname(dirname(code_dir))
repo_root <- normalizePath(repo_root, mustWork = TRUE)
wd <- repo_root
setwd(repo_root)   # repo convention: all other paths are relative to the repo root

# Paths used throughout the scripts (repo-root relative, as before) ---------------
imported_code_path <- paths_cfg$imported_code
uq_path   <- paths_cfg$uq_file
data_path <- paste0(paths_cfg$data, "/")   # trailing slash: scripts use paste0(data_path, "predictions/") etc.

# Absolute path to imported_code, for the imported files' fallback resolution -----
IMPORTED_CODE_DIR <- file.path(repo_root, imported_code_path)

# Source the UQ/GaSP code (Gasp.R) and restore the working directory ---------------
source_uq <- function() {
  source(uq_path)
  setwd(repo_root)
  invisible(NULL)
}
