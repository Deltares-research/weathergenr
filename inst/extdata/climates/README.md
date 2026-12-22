# weathergenr-climates: daily weather for eight contrasting climates

Daily precipitation (mm/day) and 2 m mean, minimum and maximum temperature (°C), 1981–2025, for testing the generator beyond a single basin. Read a file with `read_netcdf()`:

```r
f <- system.file("extdata", "climates", "seville.nc", package = "weathergenr")
seville <- weathergenr::read_netcdf(f)
```

Each file holds a 2 x 2 block of 0.5° x 0.625° cells. Coordinates are the south-west cell centre. Annual precipitation is the mean over the cells, for this block and for the larger area described below.

| File | Climate | Latitude | Longitude | Annual precipitation, 2 x 2 (mm) | Annual precipitation, 15 x 15 (mm) |
|---|---|---|---|---|---|
| `phoenix.nc` | Hot desert with two rainy seasons | 33 | -111.875 | 320 | 290 |
| `seville.nc` | Mediterranean with dry summers | 37.5 | -5.625 | 480 | 495 |
| `niamey.nc` | Sahel with one short rainy season | 13.5 | 1.875 | 490 | 647 |
| `winnipeg.nc` | Cold continental | 50 | -97.5 | 554 | 586 |
| `nairobi.nc` | Equatorial highland with two rainy seasons | -1.5 | 36.875 | 746 | 865 |
| `pune.nc` | Strong summer monsoon | 18.5 | 73.75 | 1213 | 980 |
| `bergen.nc` | Wet maritime | 60.5 | 6.25 | 2112 | 1361 |
| `manaus.nc` | Tropical rainforest | -3 | -60 | 2159 | 2172 |

The files are named after a nearby place but describe reanalysis grid cells, not stations. Reanalysis tends to have more light-rain days than gauges, so do not use these series as local climate records.

## Larger areas

The same climates are available for 15 x 15 cells, about 830 km north to south, as separate files of 12 to 15 MB, such as `weathergenr-climates_seville_15x15.nc`, in the [`weathergenr-climates-v1` release](https://github.com/Deltares-research/weathergenr/releases/tag/weathergenr-climates-v1). The files here are the centre of those areas. The script [`wegen_pipeline.R`](https://github.com/Deltares-research/weathergenr/blob/main/inst/extcode/wegen_pipeline.R) in the source repository downloads the file it needs and can run any area from 2 x 2 to 15 x 15 cells.

Some of the larger areas include sea, and those cells are kept. The number of cells with a mean elevation of 1 m or less, which are mostly sea, is 79 for Bergen, 57 for Pune, 38 for Seville, 19 for Nairobi, 1 for Phoenix, out of 225. The other areas have none.

## Source and licence

The data was obtained from National Aeronautics and Space Administration (NASA) Langley Research Center's Prediction Of Worldwide Energy Resources (POWER) project funded through the NASA Earth Science Division. The data was obtained from the POWER Project's Daily API version 2.10.6 on 2026/12/21.

The values come from the MERRA-2 reanalysis; precipitation is the gauge-corrected field `PRECTOTCORR`. [NASA POWER](https://power.larc.nasa.gov) data are listed under the [CC BY 4.0 licence](https://creativecommons.org/licenses/by/4.0/). Changes made: cells were combined into one file per climate, and temperature was rounded to 0.1 °C.

The retrieval date is in each file's `history` attribute. `tools/build_climate_data.R` in the source repository rebuilds the files.
