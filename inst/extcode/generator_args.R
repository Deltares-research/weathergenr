# =============================================================================
# generate_weather() arguments as global variables
# =============================================================================
#
# Assigns every generate_weather() argument in the global environment, so the
# function body can be run line by line when debugging.
#
# Values come from, in increasing priority:
#   1. the defaults in the generate_weather() signature
#   2. `config`, if one exists (for example from wegen_pipeline.R)
#   3. the data and output settings below
#
# Load the package first: library(weathergenr) or devtools::load_all().
#
# =============================================================================

# NetCDF file to read. Not used when `ncdata` already exists.
nc_path <- system.file("extdata", "climates", "seville.nc", package = "weathergenr")

# Output directory. Not used when `out_dir` already exists.
if (!exists("out_dir")) out_dir <- file.path(tempdir(), "weathergenr-debug")

if (!exists("ncdata")) ncdata <- read_netcdf(nc_path)
if (!exists("config")) config <- list()

# Reading the defaults from the signature keeps this file in step with it.
gen_args <- lapply(formals(generate_weather), eval, envir = environment(generate_weather))

# Config entries that are not generate_weather() arguments belong to the
# evaluation; NULL entries mean "use the default".
config_args <- config[intersect(names(config), names(gen_args))]
config_args <- config_args[!vapply(config_args, is.null, logical(1))]
gen_args[names(config_args)] <- config_args

gen_args$obs_data  <- ncdata$data
gen_args$obs_grid  <- ncdata$grid
gen_args$obs_dates <- ncdata$date
gen_args$out_dir   <- out_dir

# `vars` has no default; use every variable in the file.
if (is.null(gen_args$vars)) gen_args$vars <- names(ncdata$data[[1]])

list2env(gen_args, envir = globalenv())
