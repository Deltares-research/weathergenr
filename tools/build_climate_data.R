# Builds inst/extdata/climates/: daily weather for twelve contrasting climates.
#
#   Rscript tools/build_climate_data.R [output directory]
#
# Source: NASA POWER daily API (MERRA-2; precipitation is the gauge-corrected
# PRECTOTCORR). Each file holds a 2 x 2 block of native 0.5 x 0.625 degree
# cells, so every series is a distinct model cell, not an interpolation.
# Files match the layout read_netcdf() expects. No API key is needed.

sites <- read.csv(text = "
name,climate,lat,lon
aswan,hyper-arid desert,24,32.5
phoenix,hot desert with two rainy seasons,33,-111.875
niamey,Sahel with one short rainy season,13.5,1.875
seville,Mediterranean with dry summers,37.5,-5.625
harare,subtropical savanna with dry winters,-18,30.625
pune,strong summer monsoon,18.5,73.75
nairobi,equatorial highland with two rainy seasons,-1.5,36.875
brisbane,humid subtropical,-27.5,152.5
ruhr,temperate oceanic,51,7.5
winnipeg,cold continental,50,-97.5
bergen,wet maritime,60.5,6.25
manaus,tropical rainforest,-3,-60
", strip.white = TRUE)

start <- as.Date("1981-01-01")
end <- as.Date("2023-12-31")
pars <- c(
  precip = "PRECTOTCORR", temp = "T2M", temp_min = "T2M_MIN", temp_max = "T2M_MAX"
)

fetch_cell <- function(lat, lon) {
  url <- paste0(
    "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=",
    paste(pars, collapse = ","), "&community=AG&longitude=", lon, "&latitude=", lat,
    "&start=", format(start, "%Y%m%d"), "&end=", format(end, "%Y%m%d"),
    "&format=CSV&header=false"
  )
  x <- utils::read.csv(url)
  date <- as.Date(paste(x$YEAR, x$DOY), "%Y %j")
  expected <- seq(start, end, by = "day")
  if (length(date) != length(expected) || any(date != expected)) {
    stop("Incomplete dates at ", lat, ", ", lon)
  }
  x <- x[pars]
  if (any(x <= -999) || anyNA(x)) stop("Missing values at ", lat, ", ", lon)
  as.matrix(x)
}

# Stored as scaled integers: 0.01 mm and 0.1 degrees C keep the files small.
var_def <- function(name, units, long_name, dims) {
  ncdf4::ncvar_def(
    name, units, dims,
    missval = -2147483647L, longname = long_name, prec = "integer",
    compression = 9, shuffle = TRUE
  )
}

write_site <- function(site, out_dir) {
  lon <- site$lon + c(0, 0.625)
  lat <- site$lat + c(0.5, 0)
  values <- array(NA_real_, c(2, 2, as.integer(end - start) + 1L, length(pars)))
  for (i in 1:2) for (j in 1:2) values[i, j, , ] <- fetch_cell(lat[j], lon[i])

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

  nc <- ncdf4::nc_create(file.path(out_dir, paste0(site$name, ".nc")), defs, force_v4 = TRUE)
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
out_dir <- if (length(args)) args[1] else file.path("inst", "extdata", "climates")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(sites))) {
  write_site(sites[i, ], out_dir)
  message(sites$name[i])
}
