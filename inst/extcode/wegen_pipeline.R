# =============================================================================
# weathergenr: generate and evaluate synthetic weather, end to end
# =============================================================================
#
# For each chosen dataset this script
#   1. reads the daily observations from NetCDF,
#   2. generates synthetic weather realizations,
#   3. evaluates them against the observations.
#
# How to use: edit sections 1 and 2, then source the file.
#   results      one entry per dataset, as returned by run_weather_generator()
#   run_summary  status, run time and output folder of each dataset
#
# =============================================================================

library(weathergenr)

# =============================================================================
# 1. DATA AND OUTPUT
# =============================================================================

# Datasets to run: one name, several names, or "all" for every sample climate.
#
#   Sample climate   Description                        Precipitation (mm/yr)
#   "aswan"          Hyper-arid desert                                      2
#   "phoenix"        Hot desert, two rainy seasons                        322
#   "seville"        Mediterranean, dry summers                           472
#   "niamey"         Sahel, one short rainy season                        483
#   "winnipeg"       Cold continental                                     554
#   "nairobi"        Equatorial highland, two rainy seasons               747
#   "harare"         Subtropical savanna, dry winters                     812
#   "ruhr"           Temperate oceanic                                    925
#   "brisbane"       Humid subtropical                                   1102
#   "pune"           Strong summer monsoon                               1178
#   "bergen"         Wet maritime                                        2108
#   "manaus"         Tropical rainforest                                 2184
#
# Each sample climate holds 4 grid cells over 1981-2023. Two other choices:
#   "ntoum"          ERA5 example basin, 6 grid cells over 2000-2020
#   a file path      your own NetCDF file


datasets <- "ntoum"

# Extra read_netcdf() arguments for your own file, for example to select and
# rename variables:
#   list(var = c("precip", "temp", "tn", "tx"),
#        var_name = c(tn = "temp_min", tx = "temp_max"))
netcdf_args <- list()

# Results are written to <output_root>/<dataset>.
output_root <- "C:/TESTS/WEATHERGENR"

# =============================================================================
# 2. GENERATOR SETTINGS
# =============================================================================

# Entries are generate_weather() arguments; see ?generate_weather. Only `vars`
# and `n_realizations` are required: delete or set to NULL any other entry to
# use the package default.
config <- list(
  vars             = c("precip", "temp", "temp_min", "temp_max"),

  # --- Observed period ---
  obs_period       = NULL,       # Observed years to use, e.g. c(1991, 2020); NULL = all complete years

  # --- Simulation period ---
  year_start_month = 1,          # First month of the (water) year, 1 = January
  start_year       = 2020,       # First simulated year
  n_years          = 50,       # Simulated years; NULL = number of observed years used

  # --- Annual precipitation model (WARM) ---
  warm_var         = "precip",   # Variable that drives the annual model
  warm_signif      = 0.80,       # Significance level for low-frequency signals
  warm_pool_size   = 50000L,     # Candidate annual series drawn before filtering

  # --- Daily resampling ---
  n_realizations   = 11L,        # Synthetic realizations to generate
  wet_q            = 0.20,       # Quantile that separates dry from wet days
  extreme_q        = 0.80,       # Quantile that separates wet from extreme days
  dry_spell_factor = rep(1, 12), # Monthly multiplier on dry-spell length
  wet_spell_factor = rep(1, 12), # Monthly multiplier on wet-spell length

  # --- Run control ---
  seed             = 100L,       # Random seed, for reproducible runs
  parallel         = FALSE,      # Generate realizations in parallel
  n_cores          = NULL,       # Cores for a parallel run; NULL = automatic
  verbose          = TRUE,       # Print progress
  save_plots       = TRUE        # Write diagnostic plots to the output folder
)

# How closely the annual series must match the observations. Uncomment a line
# to change that bound; filter_warm_bounds_defaults() lists every bound and
# its default.
config$warm_filter_bounds <- list(
  # mean             = 0.03,       # Largest relative error in the mean
  # sd               = 0.03,       # Largest relative error in the standard deviation
  # tail_tol_log     = log(1.25),  # Largest log-ratio error in tail mass
  # spectral_cor_min = 0.60        # Smallest correlation between wavelet spectra
)

# Evaluation and logging
eval_max_grids <- 25L            # Largest number of grid cells to evaluate
save_log       <- TRUE           # Save the console output to a log file

# =============================================================================
# 3. RUN
# =============================================================================

sample_dir <- system.file("extdata", "climates", package = "weathergenr")
sample_climates <- tools::file_path_sans_ext(list.files(sample_dir, pattern = "\\.nc$"))

if (identical(datasets, "all")) datasets <- sample_climates

# Returns the NetCDF file behind a dataset name or path.
dataset_file <- function(dataset) {
  if (dataset %in% sample_climates) {
    return(file.path(sample_dir, paste0(dataset, ".nc")))
  }
  if (dataset == "ntoum") {
    return(system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr"))
  }
  if (file.exists(dataset)) {
    return(dataset)
  }
  stop(
    "Unknown dataset '", dataset, "'. Use a file path, \"ntoum\", or one of: ",
    paste(sample_climates, collapse = ", "), ".",
    call. = FALSE
  )
}

# Reads one dataset, then generates and evaluates synthetic weather for it.
run_dataset <- function(dataset) {

  nc_file <- dataset_file(dataset)
  dataset_name <- tools::file_path_sans_ext(basename(dataset))
  output_dir <- file.path(output_root, dataset_name)

  observed <- do.call(read_netcdf, c(list(nc_path = nc_file), netcdf_args))

  result <- run_weather_generator(
    obs_data       = observed$data,
    obs_grid       = observed$grid,
    obs_dates      = observed$date,
    out_dir        = output_dir,
    config         = config,
    eval_max_grids = eval_max_grids,
    log_messages   = save_log
  )
  result$output_dir <- output_dir
  result
}

# A dataset that fails is reported and the remaining ones still run.
results <- list()
run_summary <- NULL

for (dataset in datasets) {

  message("\n===== ", dataset, " =====")
  start_time <- Sys.time()

  result <- tryCatch(run_dataset(dataset), error = function(e) e)
  failed <- inherits(result, "error")
  if (failed) message("FAILED: ", conditionMessage(result))

  results[[dataset]] <- result
  run_summary <- rbind(
    run_summary,
    data.frame(
      dataset    = dataset,
      status     = if (failed) "failed" else "ok",
      minutes    = round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 1),
      output_dir = if (failed) NA_character_ else result$output_dir
    )
  )
}

print(run_summary, row.names = FALSE, right = FALSE)
