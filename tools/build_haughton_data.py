"""Builds inst/extdata/haughton_era5_data.nc, the example data of the articles.

    python tools/build_haughton_data.py [output file]

Daily ERA5 precipitation and temperature, 1961-2020, for the twelve 0.25-degree
cells around the Haughton River basin in Queensland, Australia. Hourly values
come from the public Open-Meteo archive on AWS, which needs no account, and are
aggregated to UTC days. No elevation correction is applied.

Needs: pip install omfiles s3fs netCDF4 numpy. Takes a few minutes.
"""
import datetime as dt
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import fsspec
import netCDF4
import numpy as np
from omfiles import OmFileReader

OUT = sys.argv[1] if len(sys.argv) > 1 else "inst/extdata/haughton_era5_data.nc"
YEARS = range(1961, 2021)
LAT = np.array([-19.5, -19.75, -20.0])  # north to south, as in ntoum_era5_data.nc
LON = np.array([146.5, 146.75, 147.0, 147.25])
TEMPLATE = "inst/extdata/ntoum_era5_data.nc"  # spatial reference
VARIABLES = {
    "precip": ("mm d**-1", "Total precipitation"),
    "temp": ("degree_Celsius", "2 metre mean temperature"),
    "temp_min": ("degree_Celsius", "2 metre minimum temperature"),
    "temp_max": ("degree_Celsius", "2 metre maximum temperature"),
}

fs = fsspec.filesystem("s3", anon=True)


def hourly(variable, year):
    """Hourly values as days x hours x lat x lon."""
    path = f"openmeteo/data/copernicus_era5/{variable}/year_{year}.om"
    i, j = round((LAT[-1] + 90) * 4), round((LON[0] + 180) * 4)  # the archive starts at 90S, 180W
    for attempt in range(5):
        try:
            x = np.asarray(OmFileReader.from_fsspec(fs, path)[i : i + len(LAT), j : j + len(LON), :], dtype="float64")
            break
        except Exception:
            if attempt == 4:
                raise
            time.sleep(5)
    if np.isnan(x).any():
        raise ValueError(f"missing values in {path}")
    return np.moveaxis(x[::-1].reshape(len(LAT), len(LON), -1, 24), (2, 3), (0, 1))


def daily(year):
    rain, temp = hourly("precipitation", year), hourly("temperature_2m", year)
    return np.stack([rain.sum(1), temp.mean(1), temp.min(1), temp.max(1)])


with ThreadPoolExecutor(20) as pool:
    data = np.concatenate(list(pool.map(daily, YEARS)), axis=1).round(2)
n_days = (dt.date(YEARS[-1] + 1, 1, 1) - dt.date(YEARS[0], 1, 1)).days
assert data.shape == (4, n_days, len(LAT), len(LON)), data.shape
assert (data[0] >= 0).all() and (data[2] <= data[1]).all() and (data[1] <= data[3]).all()

with netCDF4.Dataset(OUT, "w") as nc, netCDF4.Dataset(TEMPLATE) as template:
    for name, size in (("time", n_days), ("latitude", len(LAT)), ("longitude", len(LON))):
        nc.createDimension(name, size)
    v = nc.createVariable("time", "i4", ("time",))
    v.setncatts({"units": f"days since {YEARS[0]}-01-01 00:00:00", "calendar": "proleptic_gregorian"})
    v[:] = np.arange(n_days)
    for name, values, units in (("latitude", LAT, "degrees_north"), ("longitude", LON, "degrees_east")):
        v = nc.createVariable(name, "f8", (name,))
        v.setncatts({"units": units, "standard_name": name})
        v[:] = values
    for k, (name, (units, long_name)) in enumerate(VARIABLES.items()):
        v = nc.createVariable(name, "f4", ("time", "latitude", "longitude"), zlib=True, complevel=9,
                              shuffle=True, chunksizes=data.shape[1:], fill_value=np.nan)
        v.setncatts({"units": units, "long_name": long_name, "coordinates": "spatial_ref"})
        v[:] = data[k]
    v = nc.createVariable("spatial_ref", "i4")
    v.setncatts({a: template["spatial_ref"].getncattr(a) for a in ("crs_wkt", "x_dim", "y_dim")})
    v[...] = 0
    nc.setncatts({
        "title": "Daily ERA5 precipitation and temperature for the Haughton River basin, Queensland",
        "history": "Hourly ERA5 values from the Open-Meteo archive, aggregated to UTC days by tools/build_haughton_data.py",
        "source_doi": "10.24381/cds.adbb2d47",
        "paper_doi": "10.1002/qj.3803",
        "license": "CC BY 4.0. Contains modified Copernicus Climate Change Service information. Weather data by Open-Meteo.com",
    })
print(OUT, data.shape)
