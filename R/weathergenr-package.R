#' weathergenr: stochastic weather for climate stress tests
#'
#' @description
#' Generates many daily weather sequences from gridded observations, compares them
#' with the observed record, and changes them to represent other climates. The
#' method follows Steinschneider and Brown (2013): a wavelet autoregressive model
#' (WARM) simulates annual precipitation, and observed days are resampled with a
#' Markov chain and nearest neighbours. Annual precipitation is described by its
#' leading principal components over the grid cells, so that different parts of
#' the area can be wet in different years.
#'
#' @section Workflow:
#' 1. [read_netcdf()] reads daily observations.
#' 2. [run_weather_generator()] generates realizations and evaluates them. It
#'    combines [generate_weather()], [prepare_evaluation_data()] and
#'    [evaluate_weather_generator()].
#' 3. [prepare_evaluation_data()] returns the daily values of each realization,
#'    and [write_netcdf()] saves them.
#' 4. [run_climate_perturbations()] applies climate change scenarios to the
#'    ensemble, and [apply_climate_perturbations()] to one realization.
#'
#' The article
#' [Getting Started](https://deltares-research.github.io/weathergenr/articles/getting_started.html)
#' works through steps 1 to 3 on an example basin.
#'
#' @section Example data:
#' `system.file("extdata", "haughton_era5_data.nc", package = "weathergenr")` is
#' the basin of the articles: twelve grid cells in Queensland, Australia, 1961 to
#' 2020. `ntoum_era5_data.nc`, in the same folder, is the smaller basin of the
#' function examples: six grid cells in Gabon, 2000 to 2020. The folder
#' `system.file("extdata", "climates", package = "weathergenr")` has eight
#' contrasting climates, from hot desert to tropical rainforest, of four grid
#' cells each, 1981 to 2025. Its `README.md` describes them and tells where to
#' download the same climates for 15 x 15 grid cells.
#'
#' @references
#' Steinschneider, S., & Brown, C. (2013). A semiparametric multivariate,
#' multisite weather generator with low-frequency variability for use in climate
#' risk assessments. *Water Resources Research*, 49(11), 7205-7220.
#' \doi{10.1002/wrcr.20528}
#'
#' @keywords internal
"_PACKAGE"
