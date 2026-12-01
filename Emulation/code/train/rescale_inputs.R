## Script for normalising inputs
## Run once then save input_df_rescaled in main code
## TODO refine set up code
# Load libraries ----

library(this.path)

# Paths & setup: source setup_paths.R (same folder) ---------------------------
# Sets cfg (all absolute paths + config.json blocks) and defines source_uq()
# for the imported UQ code - see setup_paths.R header.
source(file.path(this.path::this.dir(), "..", "setup_paths.R"))
source_uq()   # sources Gasp.R from imported_code, then restores wd

# Set up paths -----------------------------------------------------------------

# main paths TODO: are any unnecessary
input_path <- cfg$data_scen_levels
input_path_rescaled <- paste0(tools::file_path_sans_ext(input_path), "_rescaled.csv")

## load input
input_df <- read.csv(input_path)
#input_df_rescaled <- read.csv(input_path_rescaled)

# Normalise inputs (only first time, after use input_df_rescaled) MOVE TO SEPERATE SCRIPT?--------------------------------------------------------

id <- cfg$vars$id_col
# get input names and remove scenario numbers
col_names <- names(input_df)
# categorical vars which don't need normalising
vars_ignore <- c(id) #, "reb_switch")
col_names <- col_names[!col_names %in% vars_ignore]

# load input parameter ranges and format
ranges <- lapply(cfg$parameters, function(x) list(min = x[1], max = x[2]))

# Copy input_df for rescaling
input_df_rescaled <- input_df

# Function for rescaling
rescale_column <- function(column, range) {
  (column - range$min) / (range$max - range$min)
}

## TODO CHECK THAT COLS_TECH IS NOT A TYPO IN ORIGINAL CODE
# Rescale specified columns and overwrite the original columns
for (col in col_names) {
  input_df_rescaled[[col]] <- rescale_column(input_df_rescaled[[col]], ranges[[col]])
}


### Invert certain parameters for readability
# Function to invert the values in a column
invert_values <- function(values) {
  return(1 - values)
}

input_df_rescaled$cr_solar <- invert_values(input_df_rescaled$cr_solar)
input_df_rescaled$cr_wind <- invert_values(input_df_rescaled$cr_wind)


# this check needs editing to consider scenario id
# check for values out of range
numeric_cols <- sapply(input_df_rescaled, is.numeric)
# Create a logical vector identifying rows with any numeric value outside 0-1
rows_outside <- apply(input_df_rescaled[, numeric_cols], 1, function(row) any(row < 0 | row > 1, na.rm = TRUE))
input_df_rescaled[rows_outside, ] ## should be 0
# Error message if ranges out of bounds
if(nrow(input_df_rescaled[rows_outside, ]) != 0) {
  stop("Error: Rows outside bounds detected!")
}

# save checked table
write.csv(input_df_rescaled, input_path_rescaled, row.names = FALSE)


