# Example data

## Haughton River basin, Australia

`haughton_era5_data.nc` is the example of the articles. It holds daily precipitation (mm/day) and 2 m mean, minimum and maximum temperature (°C) for 1961 to 2020, for twelve ERA5 grid cells of 0.25° around the Haughton River basin near Townsville, Queensland.

The days are UTC days, and temperatures are those of the ERA5 grid cells, without elevation correction. Annual precipitation averages 742 mm, against 852 mm in the gauge-based GPCC data (version 2022, 0.5° cells overlapping the area). The two agree closely on wet and dry years (correlation 0.92) and on a peak in the wavelet spectrum at about 10 years. Do not use the series as a local climate record.

The hourly values come from the Open-Meteo archive of ERA5; `tools/build_haughton_data.py` in the source repository aggregates them and rebuilds the file. Contains modified Copernicus Climate Change Service information. Neither the European Commission nor ECMWF is responsible for any use of it. Weather data by [Open-Meteo.com](https://open-meteo.com), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: hourly values were aggregated to days and rounded to two decimals.

Sources: Hersbach, H., et al. (2020). The ERA5 global reanalysis. *Quarterly Journal of the Royal Meteorological Society*, 146, 1999–2049. <https://doi.org/10.1002/qj.3803>. Data set: <https://doi.org/10.24381/cds.adbb2d47>. Zippenfenig, P. (2023). Open-Meteo.com Weather API. <https://doi.org/10.5281/zenodo.7970649>.

## Ntoum basin, Gabon

`ntoum_era5_data.nc` holds daily precipitation and temperature for six grid cells in Gabon. It was extracted from the ERA5 reanalysis and resampled to daily values by Deltares. It contains modified Copernicus Climate Change Service information. Neither the European Commission nor ECMWF is responsible for any use of it.

Source: Hersbach, H., et al. (2020). The ERA5 global reanalysis. *Quarterly Journal of the Royal Meteorological Society*, 146, 1999–2049. <https://doi.org/10.1002/qj.3803>. Data set: <https://doi.org/10.24381/cds.bd0915c6>.

The folder `climates` has its own `README.md`.
