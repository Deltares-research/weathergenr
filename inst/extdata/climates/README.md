# Daily weather for twelve contrasting climates

Daily precipitation (mm/day) and 2 m mean, minimum and maximum temperature (°C), 1981–2023, for testing the generator beyond a single basin. Read a file with `read_netcdf()`:

```r
f <- system.file("extdata", "climates", "seville.nc", package = "weathergenr")
seville <- weathergenr::read_netcdf(f)
```

Each file holds a 2 x 2 block of 0.5° x 0.625° cells. Coordinates are the south-west cell centre. Annual precipitation is the four-cell mean.

| File | Climate | Latitude | Longitude | Annual precipitation (mm) |
|---|---|---|---|---|
| `aswan.nc` | Hyper-arid desert | 24 | 32.5 | 2 |
| `phoenix.nc` | Hot desert with two rainy seasons | 33 | -111.875 | 322 |
| `seville.nc` | Mediterranean with dry summers | 37.5 | -5.625 | 472 |
| `niamey.nc` | Sahel with one short rainy season | 13.5 | 1.875 | 483 |
| `winnipeg.nc` | Cold continental | 50 | -97.5 | 554 |
| `nairobi.nc` | Equatorial highland with two rainy seasons | -1.5 | 36.875 | 747 |
| `harare.nc` | Subtropical savanna with dry winters | -18 | 30.625 | 812 |
| `ruhr.nc` | Temperate oceanic | 51 | 7.5 | 925 |
| `brisbane.nc` | Humid subtropical | -27.5 | 152.5 | 1102 |
| `pune.nc` | Strong summer monsoon | 18.5 | 73.75 | 1178 |
| `bergen.nc` | Wet maritime | 60.5 | 6.25 | 2108 |
| `manaus.nc` | Tropical rainforest | -3 | -60 | 2184 |

The files are named after a nearby place but describe reanalysis grid cells, not stations. Reanalysis tends to have more light-rain days than gauges, so do not use these series as local climate records.

## Source and licence

The data was obtained from National Aeronautics and Space Administration (NASA) Langley Research Center's Prediction Of Worldwide Energy Resources (POWER) project funded through the NASA Earth Science Division. The data was obtained from the POWER Project's Daily API version 2.10.5 on 2026/12/17.

The values come from the MERRA-2 reanalysis; precipitation is the gauge-corrected field `PRECTOTCORR`. [NASA POWER](https://power.larc.nasa.gov) data are listed under the [CC BY 4.0 licence](https://creativecommons.org/licenses/by/4.0/). Changes made: cells were combined into one file per climate, and temperature was rounded to 0.1 °C.

The retrieval date is in each file's `history` attribute. `tools/build_climate_data.R` in the source repository rebuilds the files.
