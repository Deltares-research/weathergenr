#!/usr/bin/env bash
# Data for the tail test: GHCN-Daily gauges (NOAA NCEI) and the CPC US gauge analysis (NOAA PSL).
set -u
mkdir -p ghcn/st cpc
curl -sfL -o ghcn/inventory.txt https://www.ncei.noaa.gov/pub/data/ghcn/daily/ghcnd-inventory.txt
python - <<'PY'
import collections, csv
cell = collections.defaultdict(list)
for l in open("ghcn/inventory.txt"):
    if l[31:35] == "PRCP" and int(l[41:45]) - int(l[36:40]) >= 100:
        x = (l[:11], float(l[12:20]), float(l[21:30]), int(l[36:40]), int(l[41:45]))
        cell[(int(x[1] // 4), int(x[2] // 4))].append(x)
with open("ghcn/cand.csv", "w", newline="") as f:
    w = csv.writer(f)
    for k, v in cell.items():
        v.sort(key=lambda x: -(x[4] - x[3]))
        w.writerow([*v[0], f"{k[0]}_{k[1]}", 0])
PY
cut -d, -f1 ghcn/cand.csv | xargs -P 6 -I{} curl -sf -m 60 -o ghcn/st/{}.csv.gz \
  https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/{}.csv.gz
while read -r r s n w e; do for y in $(seq 1948 2006); do echo "$r $s $n $w $e $y"; done; done < regions.txt |
  xargs -P 4 -L1 sh -c 'curl -sf -m 60 -o cpc/$0_$5.nc "https://psl.noaa.gov/thredds/ncss/grid/Datasets/cpc_us_precip/precip.V1.0.$5.nc?var=precip&north=$2&south=$1&west=$3&east=$4&horizStride=1&time_start=$5-01-01T00:00:00Z&time_end=$5-12-31T23:00:00Z&accept=netcdf3"'
