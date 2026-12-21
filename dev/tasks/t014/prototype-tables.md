# t014 prototype tables

Ntoum, ERA5, 45 observed years (1981 to 2025) against 11 realizations of 45 years. Written by `prototype.R`; do not edit.

Precipitation and temperature are averaged over the 6 grid cells before annual statistics are taken. Wet days, very wet days and spells are counted in each grid cell and then averaged. A day is wet above 1 mm; a very wet day exceeds the 95th percentile of the cell's observed wet days. Multi-year means are the lowest and highest means over consecutive years. The longest spell is the longest of the whole record in each cell, not the longest of each year as in the package's figure; as in the package, the spells cut off by the two ends of a record are left out.

With 11 realizations, an observed value falls outside their range about one time in six by chance, so 0 of 11 or 11 of 11 on a single row is weak evidence on its own.

## 1. Ensemble check

| Statistic | Observed | Median of realizations | Range of realizations | Realizations above observed | Selected on in the annual model |
|---|---|---|---|---|---|
| Annual precipitation, mean (mm) | 2,719 | 2,732 | 2,695 to 2,768 | 8 of 11 | yes |
| Annual precipitation, SD (mm) | 252 | 244 | 223 to 279 | 4 of 11 | yes |
| Annual precipitation, lag-1 correlation | 0.26 | 0.22 | 0.09 to 0.30 | 4 of 11 | indirect |
| Annual temperature, mean (°C) | 25.57 | 25.55 | 25.49 to 25.60 | 3 of 11 | no |
| Annual temperature, SD (°C) | 0.444 | 0.210 | 0.173 to 0.248 | 0 of 11 | no |
| Annual temperature, SD without the linear trend (°C) | 0.201 | 0.207 | 0.169 to 0.247 | 7 of 11 | no |
| Wet days per year | 298 | 299 | 297 to 301 | 9 of 11 | no |
| Very wet days per year | 14.9 | 14.9 | 14.0 to 15.9 | 5 of 11 | no |
| Mean dry spell (days) | 3.16 | 2.97 | 2.86 to 3.15 | 0 of 11 | no |
| Mean wet spell (days) | 14.07 | 13.54 | 12.86 to 14.06 | 0 of 11 | no |
| Driest year (mm) | 2,165 | 2,230 | 1,981 to 2,307 | 9 of 11 | indirect |
| Driest 3-year mean (mm) | 2,444 | 2,447 | 2,359 to 2,517 | 6 of 11 | no |
| Driest 5-year mean (mm) | 2,565 | 2,528 | 2,470 to 2,588 | 3 of 11 | no |
| Wettest year (mm) | 3,287 | 3,311 | 3,176 to 3,427 | 6 of 11 | indirect |
| Wettest 3-year mean (mm) | 3,068 | 3,051 | 2,941 to 3,250 | 5 of 11 | no |
| Wettest 5-year mean (mm) | 2,950 | 2,964 | 2,846 to 3,045 | 8 of 11 | no |
| Longest dry spell (days) | 46.8 | 38.7 | 33.2 to 48.0 | 2 of 11 | no |
| Longest wet spell (days) | 219 | 224 | 210 to 251 | 7 of 11 | no |

| Statistic | Months with observed inside range |
|---|---|
| Monthly mean precipitation | 11 of 12 |
| Monthly mean temperature | 11 of 12 |
| Wet days per month | 12 of 12 |

## 2. Realization profile

Differences from the observed record: annual precipitation statistics in percent, spells in days.

| Realization | Old rank | Mean (%) | SD (%) | Driest year (%) | Driest 3 yr (%) | Driest 5 yr (%) | Wettest year (%) | Wettest 3 yr (%) | Wettest 5 yr (%) | Longest dry spell (days) | Longest wet spell (days) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5 | -0.1 | -3.7 | +3.0 | +0.6 | -3.7 | -3.4 | -4.1 | -3.5 | -8 | -9 |
| 2 | 10 | -0.3 | -3.7 | +0.3 | +0.3 | -0.5 | -2.8 | -1.9 | -1.3 | -14 | +1 |
| 3 | 6 | +0.4 | -3.3 | +0.0 | +0.1 | +0.4 | +4.3 | +5.9 | +2.3 | -9 | +28 |
| 4 | 9 | +0.5 | -11.3 | +4.3 | +2.9 | +0.9 | -3.3 | -1.5 | +0.5 | -8 | -6 |
| 5 | 4 | +1.3 | -2.9 | -8.5 | -1.6 | -1.4 | -3.0 | -1.2 | +0.4 | -6 | +29 |
| 6 | 3 | +1.3 | +10.1 | -0.3 | -3.3 | -2.2 | +0.7 | +0.4 | +0.8 | -4 | +4 |
| 7 | 11 | +0.9 | -5.9 | +5.3 | -2.9 | -3.5 | +1.6 | -2.5 | -1.4 | -12 | -4 |
| 8 | 2 | +0.3 | +4.1 | +4.9 | -2.3 | -2.9 | +2.8 | +0.7 | +2.1 | +0 | +32 |
| 9 | 8 | +1.8 | +5.4 | +3.2 | +2.5 | +0.2 | +1.6 | +4.1 | +3.2 | -2 | +5 |
| 10 | 7 | +0.5 | -10.1 | +6.5 | +3.0 | -1.5 | +1.9 | -0.5 | +0.5 | +1 | +12 |
| 11 | 1 | -0.9 | +10.8 | +2.3 | -3.5 | -3.1 | -0.2 | +1.4 | +1.0 | -10 | +0 |

## 3. Spread of the realizations against the sampling range of the record

The sampling range comes from 2000 resamples of the 45 observed years with replacement. It ignores persistence between years.

| Statistic | Observed | Sampling range of the record (95 %) | Range of realizations | Realization range as share of sampling range |
|---|---|---|---|---|
| Annual precipitation, mean (mm) | 2,719 | 2,647 to 2,794 | 2,695 to 2,768 | 50 % |
| Annual precipitation, SD (mm) | 252 | 201 to 297 | 223 to 279 | 58 % |
| Annual temperature, mean (°C) | 25.57 | 25.45 to 25.70 | 25.49 to 25.60 | 42 % |
| Annual temperature, SD (°C) | 0.444 | 0.362 to 0.504 | 0.173 to 0.248 | no overlap |
| Wet days per year | 298 | 293 to 304 | 297 to 301 | 40 % |

Annual precipitation at the two stages of the generator:

- Selected annual traces: mean -0.7 to +0.5 %, SD -2.6 to +0.0 % of the record.
- Delivered daily series: mean -0.9 to +1.8 %, SD -11.3 to +10.8 % of the record.
- Correlation between a realization's annual precipitation and its annual trace: 0.70 to 0.86.

## 4. Candidate statistics from Najibi et al. (2024)

Daily statistics are taken in each grid cell and averaged. A hot day has a daily maximum above the 95th percentile of the cell's observed daily maxima; the paper's fixed limits of 32.2 and -7 °C do not suit this climate. The observed temperature keeps its trend here.

| Statistic | Observed | Median of realizations | Range of realizations | Realizations above observed |
|---|---|---|---|---|
| Daily precipitation, SD (mm) | 7.61 | 7.56 | 7.38 to 7.67 | 1 of 11 |
| Wettest day of the year, mean (mm) | 61.2 | 61.4 | 57.5 to 63.8 | 6 of 11 |
| Wettest day of the record (mm) | 174.0 | 136.1 | 120.3 to 169.0 | 0 of 11 |
| Wettest 5 days of the year, mean (mm) | 123.6 | 126.6 | 122.3 to 131.3 | 10 of 11 |
| Heavy days per year (above the 99th percentile of wet days) | 3.00 | 2.90 | 2.51 to 3.38 | 4 of 11 |
| Driest 2-year mean (mm) | 2,322 | 2,305 | 2,237 to 2,489 | 5 of 11 |
| Driest 10-year mean (mm) | 2,623 | 2,638 | 2,555 to 2,665 | 6 of 11 |
| Wettest 10-year mean (mm) | 2,833 | 2,849 | 2,788 to 2,941 | 7 of 11 |
| Heat waves per year (3 or more hot days in a row) | 1.08 | 0.88 | 0.69 to 1.23 | 2 of 11 |
| Heat wave length, mean (days) | 3.58 | 3.62 | 3.37 to 3.83 | 6 of 11 |
| Heat wave length, longest (days) | 6.8 | 7.7 | 5.8 to 9.7 | 8 of 11 |

| Statistic | Months with observed inside range | Months where most realizations are above observed |
|---|---|---|
| Monthly precipitation, 10th percentile across years | 11 of 12 | 7 of 12 |
| Monthly precipitation, 90th percentile across years | 11 of 12 | 5 of 12 |
