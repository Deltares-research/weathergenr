# Tail test for t006

Can a tail fitted on 20 or 30 years predict the heavy rain of the other years? Results are in the t006 note.

Run in a scratch folder with these files copied into it, in Bash, base R plus `ncdf4`. The data are about 300 MB and are not kept.

1. `bash download.sh` gets the station list, 414 GHCN-Daily gauges and 8 regions of the CPC US analysis (about 10 minutes).
2. `Rscript gauge.R` and `Rscript grid.R` fit and score; `Rscript sum.R` prints the tables.
3. `Rscript sim.R` gives the ratios a correct method would show; `Rscript explore.R` is the follow-up on fixed shapes and tail uncertainty, and `Rscript grid-pull.R` the one on how strongly a grid should count.

Gauges: the longest record in each 4-degree cell among those spanning 100 years or more, kept if at least 70 years have 345 valid days and there are 15 or more wet days per year. This leaves 311.
