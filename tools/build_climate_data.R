# Builds the weathergenr-climates bundle: daily weather for eight contrasting
# climates at two extents.
#
#   Rscript tools/build_climate_data.R [large directory] [small directory]
#
# large (default: the package's R cache folder, where
#   inst/extcode/wegen_pipeline.R looks): 15 x 15 cells per climate, not shipped.
# small (default inst/extdata/climates): the central 2 x 2 cells, shipped.
#
# Source: NASA POWER daily API (MERRA-2; precipitation is the gauge-corrected
# PRECTOTCORR). Cells are native 0.5 x 0.625 degree cells, so every series is
# a distinct model cell, not an interpolation. Files match the layout
# read_netcdf() expects. No API key is needed.
#
# Each downloaded cell is kept in output/climates/cells, so an interrupted
# run continues where it stopped. Delete that folder to download again.

# lat and lon are the south-west cell centre of the 2 x 2 block.
sites <- read.csv(text = "
name,climate,lat,lon
phoenix,hot desert with two rainy seasons,33,-111.875
niamey,Sahel with one short rainy season,13.5,1.875
seville,Mediterranean with dry summers,37.5,-5.625
pune,strong summer monsoon,18.5,73.75
nairobi,equatorial highland with two rainy seasons,-1.5,36.875
winnipeg,cold continental,50,-97.5
bergen,wet maritime,60.5,6.25
manaus,tropical rainforest,-3,-60
", strip.white = TRUE)

n_large <- 15L
n_small <- 2L
n_downloads <- 4L # Cells downloaded at the same time

start <- as.Date("1981-01-01")
end <- as.Date("2025-12-31")
pars <- c(
  precip = "PRECTOTCORR", temp = "T2M", temp_min = "T2M_MIN", temp_max = "T2M_MAX"
)

# Downloads one cell, unless it is already in the cell folder.
fetch_cell <- function(cell, start, end, pars) {
  if (file.exists(cell$file)) return(invisible())
  url <- paste0(
    "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=",
    paste(pars, collapse = ","), "&community=AG&longitude=", cell$lon,
    "&latitude=", cell$lat, "&start=", format(start, "%Y%m%d"),
    "&end=", format(end, "%Y%m%d"), "&format=CSV&header=true"
  )
  for (attempt in 1:6) {
    lines <- tryCatch(readLines(url), error = function(e) e, warning = function(w) w)
    if (is.character(lines)) break
    if (attempt == 6) stop(cell$file, ": ", conditionMessage(lines))
    Sys.sleep(10 * attempt)
  }
  header_end <- grep("-END HEADER-", lines, fixed = TRUE)
  x <- utils::read.csv(text = lines[-seq_len(header_end)])
  date <- as.Date(paste(x$YEAR, x$DOY), "%Y %j")
  expected <- seq(start, end, by = "day")
  if (length(date) != length(expected) || any(date != expected)) {
    stop("Incomplete dates at ", cell$lat, ", ", cell$lon)
  }
  x <- as.matrix(x[pars])
  if (any(x <= -999) || anyNA(x)) stop("Missing values at ", cell$lat, ", ", cell$lon)
  elevation <- grep("^elevation", lines[seq_len(header_end)], value = TRUE)
  attr(x, "elevation") <- as.numeric(sub(".*= *(-?[0-9.]+) meters.*", "\\1", elevation))
  partial <- paste0(cell$file, ".part")
  saveRDS(x, partial)
  file.rename(partial, cell$file)
  invisible()
}

# Cell centres of a site's block, north to south and west to east.
site_cells <- function(site, cell_dir) {
  centre <- block_index(n_small)[1]
  cells <- expand.grid(i = seq_len(n_large), j = seq_len(n_large))
  cells$lon <- site$lon + 0.625 * (cells$i - centre)
  cells$lat <- site$lat + 0.5 * (centre + 1L - cells$j)
  cells$file <- file.path(cell_dir, sprintf("%s_%02d_%02d.rds", site$name, cells$i, cells$j))
  cells
}

# Rows and columns of the central n x n block.
block_index <- function(n) seq_len(n) + n_large %/% 2L - n %/% 2L

# Stored as scaled integers: 0.01 mm and 0.1 degrees C keep the files small.
var_def <- function(name, units, long_name, dims) {
  ncdf4::ncvar_def(
    name, units, dims,
    missval = -2147483647L, longname = long_name, prec = "integer",
    compression = 9, shuffle = TRUE
  )
}

write_site <- function(site, cells, n, out_file) {
  index <- block_index(n)
  cells <- cells[cells$i %in% index & cells$j %in% index, ]
  lon <- sort(unique(cells$lon))
  lat <- sort(unique(cells$lat), decreasing = TRUE)
  values <- array(NA_real_, c(n, n, as.integer(end - start) + 1L, length(pars)))
  for (k in seq_len(nrow(cells))) {
    values[cells$i[k] - index[1] + 1L, cells$j[k] - index[1] + 1L, , ] <- readRDS(cells$file[k])
  }

  dims <- list(
    ncdf4::ncdim_def("longitude", "degrees_east", lon),
    ncdf4::ncdim_def("latitude", "degrees_north", lat),
    ncdf4::ncdim_def(
      "time", paste("days since", start, "00:00:00"),
      seq_len(dim(values)[3]) - 1, calendar = "proleptic_gregorian"
    )
  )
  defs <- list(
    precip = var_def("precip", "mm d**-1", "Total precipitation", dims),
    temp = var_def("temp", "degC", "2 metre mean temperature", dims),
    temp_min = var_def("temp_min", "degC", "2 metre minimum temperature", dims),
    temp_max = var_def("temp_max", "degC", "2 metre maximum temperature", dims),
    spatial_ref = ncdf4::ncvar_def("spatial_ref", "", list(), prec = "integer")
  )
  scale <- c(precip = 0.01, temp = 0.1, temp_min = 0.1, temp_max = 0.1)

  nc <- ncdf4::nc_create(out_file, defs, force_v4 = TRUE)
  on.exit(ncdf4::nc_close(nc))
  for (k in seq_along(pars)) {
    v <- names(pars)[k]
    ncdf4::ncvar_put(nc, defs[[v]], round(values[, , , k] / scale[[v]]))
    ncdf4::ncatt_put(nc, v, "scale_factor", scale[[v]], prec = "double")
  }
  crs <- c(
    grid_mapping_name = "latitude_longitude", epsg_code = "EPSG:4326",
    x_dim = "longitude", y_dim = "latitude"
  )
  for (a in names(crs)) ncdf4::ncatt_put(nc, "spatial_ref", a, crs[[a]])
  attrs <- list(
    title = paste0(site$name, ": ", site$climate),
    source = "NASA POWER daily API; MERRA-2, precipitation is PRECTOTCORR",
    source_url = "https://power.larc.nasa.gov",
    source_license = "CC BY 4.0",
    history = paste("Retrieved", Sys.Date(), "by tools/build_climate_data.R")
  )
  for (a in names(attrs)) ncdf4::ncatt_put(nc, 0, a, attrs[[a]])
  invisible()
}

args <- commandArgs(trailingOnly = TRUE)
large_dir <- if (length(args) >= 1) args[1] else {
  file.path(tools::R_user_dir("weathergenr", "cache"), "climates")
}
small_dir <- if (length(args) >= 2) args[2] else file.path("inst", "extdata", "climates")
cell_dir <- file.path("output", "climates", "cells")
for (d in c(large_dir, cell_dir, small_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

cluster <- parallel::makeCluster(n_downloads)
for (s in seq_len(nrow(sites))) {
  site <- sites[s, ]
  cells <- site_cells(site, cell_dir)
  parallel::parLapplyLB(
    cluster, split(cells, seq_len(nrow(cells))), fetch_cell,
    start = start, end = end, pars = pars, chunk.size = 1
  )
  large_file <- sprintf("weathergenr-climates_%s_%dx%d.nc", site$name, n_large, n_large)
  write_site(site, cells, n_large, file.path(large_dir, large_file))
  write_site(site, cells, n_small, file.path(small_dir, paste0(site$name, ".nc")))
  message(format(Sys.time(), "%H:%M:%S"), "  ", site$name, " done (", s, " of ", nrow(sites), ")")
}
parallel::stopCluster(cluster)
