# weathergenr-climates v1

Daily precipitation (mm/day) and mean, minimum and maximum temperature (°C) for eight climates, 1981–2025, on 15 x 15 grid cells of 0.5° x 0.625°. One NetCDF file per climate, for running weathergenr over larger areas. This download is optional: the package does not need it and does not install it.

| File | Climate | Mean annual precipitation (mm) |
|---|---|---|
| `weathergenr-climates_phoenix_15x15.nc` | Hot desert with two rainy seasons | 290 |
| `weathergenr-climates_seville_15x15.nc` | Mediterranean with dry summers | 495 |
| `weathergenr-climates_niamey_15x15.nc` | Sahel with one short rainy season | 647 |
| `weathergenr-climates_winnipeg_15x15.nc` | Cold continental | 586 |
| `weathergenr-climates_nairobi_15x15.nc` | Equatorial highland with two rainy seasons | 865 |
| `weathergenr-climates_pune_15x15.nc` | Strong summer monsoon | 980 |
| `weathergenr-climates_bergen_15x15.nc` | Wet maritime | 1361 |
| `weathergenr-climates_manaus_15x15.nc` | Tropical rainforest | 2172 |

The centre 2 x 2 cells of each file ship with the package. The values describe reanalysis cells, not stations.

**Source and licence.** The data was obtained from National Aeronautics and Space Administration (NASA) Langley Research Center's Prediction Of Worldwide Energy Resources (POWER) project funded through the NASA Earth Science Division, Daily API version 2.10.6, on 2026/12/21. The values come from MERRA-2; precipitation is the gauge-corrected field `PRECTOTCORR`. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: cells were combined into one file per climate, and temperature was rounded to 0.1 °C.
