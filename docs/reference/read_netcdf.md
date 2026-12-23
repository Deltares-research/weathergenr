# Read gridded daily weather from a NetCDF file

Reads one or more variables from a NetCDF file with two spatial
dimensions and time, and returns one data frame per grid cell. The
elements `data`, `grid` and `date` are the inputs of
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)
and
[`generate_weather()`](https://deltares-research.github.io/weathergenr/reference/generate_weather.md).

## Usage

``` r
read_netcdf(
  nc_path,
  var = NULL,
  var_name = NULL,
  keep_leap_day = TRUE,
  drop_all_na = TRUE,
  spatial_ref = "spatial_ref",
  signif_digits = NULL,
  verbose = FALSE
)
```

## Arguments

- nc_path:

  Character. Path to NetCDF file.

- var:

  Character vector or NULL. Variables to read. If NULL, reads all
  non-coordinate variables (and excludes `spatial_ref` if present).

- var_name:

  NULL, or named character vector.

  - If named: names are original variable names and values are new
    names. Renaming applies to the columns of the data frames. The
    generator needs the names `precip` and `temp`.

- keep_leap_day:

  Logical. If FALSE and time is convertible to Date, removes Feb 29
  rows.

- drop_all_na:

  Logical. If TRUE, drop variables whose values are all NA after
  applying \_FillValue/missing_value handling.

- spatial_ref:

  Character. Name of a spatial reference variable to ignore when
  auto-selecting variables (common in CF/CRS-encoded files).

- signif_digits:

  Integer or NULL. If provided, rounds numeric values via signif(x,
  signif_digits).

- verbose:

  Logical. If TRUE, prints basic progress messages.

## Value

A list with:

- data:

  List with one data frame per grid cell, in the order of the rows of
  `grid`. It has one row per date and one column per variable.

- grid:

  Data frame with one row per grid cell: `id`, the position `xind` and
  `yind` in the file, and the coordinates `x` and `y`.

- date:

  `Date` vector, one entry per row of the data frames.

- dimensions:

  List with the coordinate values of the file.

- attributes:

  List with the `global` and `variables` attributes.

## See also

[`write_netcdf()`](https://deltares-research.github.io/weathergenr/reference/write_netcdf.md),
[`run_weather_generator()`](https://deltares-research.github.io/weathergenr/reference/run_weather_generator.md)

## Examples

``` r
nc_file <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
obs <- read_netcdf(nc_file, var = c("precip", "temp"))
head(obs$data[[1]])
#>   precip     temp
#> 1   9.12 25.89001
#> 2  15.59 24.89001
#> 3   4.84 25.64001
#> 4   5.20 26.13000
#> 5   1.54 26.13000
#> 6   8.35 26.34000
obs$grid
#> # A tibble: 6 × 5
#>      id  xind  yind         x         y
#>   <int> <int> <int> <dbl[1d]> <dbl[1d]>
#> 1     1     1     1      9.5       0.5 
#> 2     2     2     1      9.75      0.5 
#> 3     3     3     1     10         0.5 
#> 4     4     1     2      9.5       0.25
#> 5     5     2     2      9.75      0.25
#> 6     6     3     2     10         0.25
range(obs$date)
#> [1] "2000-01-01" "2020-12-31"
```
