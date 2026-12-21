Daily precipitation (mm/day) and mean, minimum and maximum temperature (°C) for eight climates, 1981–2025, on 15 x 15 grid cells of 0.5° x 0.625°. One NetCDF file per climate, for running weathergenr over larger areas. This is a data release: it does not change the package.

| File | Climate | Mean annual precipitation (mm) |
|---|---|---|
| `phoenix.nc` | Hot desert with two rainy seasons | 290 |
| `seville.nc` | Mediterranean with dry summers | 495 |
| `niamey.nc` | Sahel with one short rainy season | 647 |
| `winnipeg.nc` | Cold continental | 586 |
| `nairobi.nc` | Equatorial highland with two rainy seasons | 865 |
| `pune.nc` | Strong summer monsoon | 980 |
| `bergen.nc` | Wet maritime | 1361 |
| `manaus.nc` | Tropical rainforest | 2172 |

The centre 2 x 2 cells of each file ship with the package. The values describe reanalysis cells, not stations.

**Source and licence.** The data was obtained from National Aeronautics and Space Administration (NASA) Langley Research Center's Prediction Of Worldwide Energy Resources (POWER) project funded through the NASA Earth Science Division, Daily API version 2.10.6, on 2026/12/21. The values come from MERRA-2; precipitation is the gauge-corrected field `PRECTOTCORR`. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: cells were combined into one file per climate, and temperature was rounded to 0.1 °C.
