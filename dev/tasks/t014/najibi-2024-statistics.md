# Statistics in Najibi et al. (2024) against weathergenr

The owner adopted the additions in rows 5, 7 and 9 of the precipitation table and rows 4 and 6 of the temperature table on 2026-12-21; they are for the general generator, with Ntoum as a test case only.

Assessment for step S2 of t014: which evaluation statistics of Najibi et al. (2024), Part I, Tables 1 and 2, the package already has, and which are worth adding to the ensemble check. Read from the paper's full text on 2026-12-21. Ntoum values are in section 4 of the [prototype tables](prototype-tables.md).

Source: Najibi, Perez, Arnold, Schwarz, Maendly and Steinschneider (2024), A statewide, weather-regime based stochastic weather generator for process-based bottom-up climate risk assessments in California – Part I: Model evaluation, Climate Services 34, 100489, [doi:10.1016/j.cliser.2024.100489](https://doi.org/10.1016/j.cliser.2024.100489).

## How the paper compares

- It calibrates the generator by percent bias between simulated and observed statistics, and validates one 1,000-year baseline simulation at grid cells and for basin averages. It ranks no realizations.
- The uncertainty of an observed statistic is a 95 % interval from bootstrapping the historical record (its Figs. 5 and 9).
- The simulated worst droughts are more severe than the record's "as should be expected given the longer period of record"; the observed worst droughts are confirmed to "fall well within the simulated distribution" when traces are as long as the historical record.
- Observed temperature is detrended before the generator is fitted.

## Precipitation (the paper's Table 1)

| No | Statistic in the paper | In weathergenr today | Ntoum result | Proposal |
|---|---|---|---|---|
| 1 | Daily mean | Figure `daily_mean`, by cell and month | — | Have |
| 2 | Daily standard deviation | Figure `daily_sd`, by cell and month | 7.61 mm observed, 7.38 to 7.67 simulated | Have |
| 3 | Standard deviation of annual totals | t014 prototype | 252 mm observed, 223 to 279 simulated | Have, in the ensemble check |
| 4 | Monthly totals and their mean, median, 10th and 90th percentiles | Figures `monthly_cycle` and `annual_pattern_precip` | Observed inside the range in 11 of 12 months for both percentiles | Leave to the figures |
| 5 | Wettest day of each year | Missing | Mean 61.2 mm observed, 57.5 to 63.8 simulated; wettest day of the record 174 mm observed, 120 to 169 simulated | Add both. The record value shows the resampling ceiling of board task t006 |
| 6 | Daily values above the 99th percentile of wet days | Very wet days, above the 95th percentile | 3.0 days a year observed, 2.5 to 3.4 simulated | Skip; very wet days cover it |
| 7 | Wettest 5 days of each year | Missing | 124 mm observed, 122 to 131 simulated; 10 of 11 realizations above | Add |
| 8 | Mean and longest wet spell | Figure `spell_length` and t014 prototype, with a 1 mm limit in place of zero | See prototype table 1 | Have |
| 9 | Rolling 1-, 2-, 3-, 5-, 10- and 30-year means | Prototype: lowest and highest 1-, 3- and 5-year means | 10-year: 2,623 mm driest observed, 2,555 to 2,665 simulated | Add the 10-year means when the record has at least 30 years; no 30-year mean |
| 10 | Worst 1- to 10-year droughts | Prototype: 1, 3 and 5 years | 2-year: 2,322 mm observed, 2,237 to 2,489 simulated | Covered by row 9; 2-year adds little |
| 11 | Mean and longest dry spell | Figure `spell_length` and t014 prototype | See prototype table 1 | Have |

## Temperature (the paper's Table 2)

| No | Statistic in the paper | In weathergenr today | Ntoum result | Proposal |
|---|---|---|---|---|
| 1, 2 | Daily mean and standard deviation | Figures `daily_mean` and `daily_sd` | — | Have |
| 3 | Standard deviation of annual means | t014 prototype | 0.44 °C observed with its trend, 0.20 without; 0.17 to 0.25 simulated | Have; compare after removing the trend |
| 4 | Heat waves: 3 or more days in a row above 32.2 °C | Missing | 1.08 a year observed, 0.69 to 1.23 simulated, with the 95th percentile of the daily maximum as the limit | Add, with a percentile limit the user can set |
| 5 | Heat stress: 3-day mean above 30 °C | Missing | Not computed | Skip; nearly the same as row 4 |
| 6 | Mean and longest heat wave | Missing | Mean 3.6 days observed, 3.4 to 3.8 simulated; longest 6.8 observed, 5.8 to 9.7 simulated | Add |
| 7 | Mean and highest heat-wave intensity | Missing | Not computed | Skip; resampled days keep their observed values |
| 8 to 11 | Cold waves and cold stress: frequency, duration and intensity | Missing | Cannot be tested at Ntoum | Open: the first proposal skipped them on Ntoum's climate, which is not a reason for a general package. The general form mirrors rows 4 and 6 with a low percentile of the daily minimum |

## Differences in method to keep in mind

- The paper counts a spell on days with non-zero precipitation; the package uses 1 mm.
- The paper's fixed temperature limits suit California. A percentile of the observed record is the portable form.
- The paper's generator adds noise to heavy precipitation so that simulated days can exceed the record. weathergenr resamples observed days, so no realization can exceed the wettest observed day.
