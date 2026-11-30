#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Precipitation of PARDIG-LR at the sites, an estimate independent of the towers and of
ERA5 precipitation, fetched once by prefetch.py into one NetCDF file per site.

PARDIG, the Precipitation AI Reanalysis Densely Inferred from GPM of Google DeepMind,
arXiv 2611.13941, is a precipitation rate on a global 0.1 degree grid every 15
minutes, learned from the GPM radar estimates. Its long record LR covers 1999 to 2023
and is built from ERA5, GridSat-B1 and passive microwave mosaics. Its authors note a
change in its distribution before 2008. The data are CC BY 4.0 on Google Cloud
Storage, and store of the json is the copy chunked as time series, 5 by 5 grid cells
with the whole record in a chunk. The store is Zarr version 3, which the zarr of the
cluster environment cannot open, so a chunk is read over HTTPS and decoded with
numcodecs. The cluster reaches the store through its proxy.

The site takes the grid cell nearest to it. Its file in cache_path is <site>.nc with
the rate of that cell in its original unit, m h-1, at the UTC times of the store, and
the global attributes site, latitude, longitude, grid_latitude, grid_longitude,
store, fetched_utc and citation. A site counts as cached when its file holds
coordinates within footprint_utils.COORD_TOL_DEG of the registry. The sites of a
chunk are written from one read of it, and prefetch.py --part i/n splits the chunks
over the tasks of a cluster array.

For the CLIFF gap filling, forcing() gives the dataset cliff_forcing_pardig the
pixel files of PyCLIFF: the 3 grid cells nearest to the site, chosen by the
closest_n_fixed of PyCLIFF as for ERA5, with the amount of each UTC hour in m, the
mean rate over the hour by the trapezoidal rule, labelled by the start of the hour.
The chunks it reads are kept for the next sites, which often share them.

The rates are instantaneous values at their times. The cubes take local standard
time, from the UTC offset of the registry, which the 15 minute step of the store
meets for every offset in use. An hour of the cube holds the precipitation of that
hour in mm, the mean rate over the hour by the trapezoidal rule over its five
samples, and a day holds the sum of its hours. An hour that lacks a sample, as
before 1999 and after 2023, is NaN, and so is a day with such an hour.
"""
import json
import os
import sys
import threading
from functools import lru_cache
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

import extractors.footprint_utils as fu

import logging
logger = logging.getLogger(__name__)

VAR = "precipitation"
CITATION = ("PARDIG, Google DeepMind, arXiv:2611.13941; data CC BY 4.0 at "
            "gs://pardig_1/LR/")
STEP_MIN = 15
_grid = {}
# netCDF4 and HDF5 are not thread safe, so the threads take turns to write
_write = threading.Lock()


def get(url, tries=4):
    """Bytes at url, retried after a pause, as the cluster proxy drops some."""
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(10 * (k + 1))


def decode(raw, dtype):
    import numcodecs
    return np.frombuffer(numcodecs.Zstd().decode(raw), dtype)


def grid(info):
    """Latitudes, longitudes, UTC times and chunk shape of the store, read once."""
    store = info["store"]
    if store not in _grid:
        meta = json.loads(get(f"{store}/zarr.json"))
        meta = meta["consolidated_metadata"]["metadata"]
        var, tm = meta[VAR], meta["time"]
        units = tm["attributes"]["units"]
        if not units.startswith("minutes since "):
            raise ValueError(f"time of {store} is in {units}, not minutes")
        n_time = tm["shape"][0]
        per = tm["chunk_grid"]["configuration"]["chunk_shape"][0]
        minutes = np.concatenate([decode(get(f"{store}/time/c/{k}"), "<i8")
                                  for k in range(-(-n_time // per))])[:n_time]
        if not (np.diff(minutes) == STEP_MIN).all():
            raise ValueError(f"time of {store} is not a regular "
                             f"{STEP_MIN} minute step")
        origin = units.removeprefix("minutes since ").replace(" ", "T")
        t0 = np.datetime64(origin, "m")
        _grid[store] = {
            "lat": decode(get(f"{store}/latitude/c/0"), "<f8"),
            "lon": decode(get(f"{store}/longitude/c/0"), "<f8"),
            "time": t0 + minutes.astype("timedelta64[m]"),
            "chunk": var["chunk_grid"]["configuration"]["chunk_shape"],
            "units": var["attributes"]["units"]}
    return _grid[store]


def cell(g, lat, lon):
    """Latitude and longitude index of the grid cell nearest to the site."""
    i = int(np.argmin(np.abs(g["lat"] - lat)))
    j = int(np.argmin(np.abs((g["lon"] - lon + 180.0) % 360.0 - 180.0)))
    return i, j


def site_path(info, site):
    return os.path.join(info["cache_path"], f"{site}.nc")


def source_files(info, site, freq):
    """The file of the site, so that a new fetch extracts the site again."""
    path = site_path(info, site)
    return [path] if os.path.exists(path) else []


def is_done(info, site, lat, lon):
    """The site has a file fetched at these coordinates."""
    path = site_path(info, site)
    if not os.path.exists(path):
        return False
    try:
        with xr.open_dataset(path) as ds:
            return fu.is_near(ds.attrs["latitude"], ds.attrs["longitude"], lat, lon)
    except (OSError, KeyError, ValueError):
        return False


def write_site(info, g, site, lat, lon, i, j, values):
    import netCDF4
    path = site_path(info, site)
    tmp = f"{path}.tmp{os.getpid()}"
    with netCDF4.Dataset(tmp, "w", format="NETCDF4") as ds:
        ds.createDimension("time", len(values))
        t = ds.createVariable("time", "i8", ("time",), zlib=True, complevel=4)
        t.units = "minutes since 1970-01-01 00:00:00"
        t.calendar = "proleptic_gregorian"
        t[:] = g["time"].astype("datetime64[m]").astype(np.int64)
        v = ds.createVariable(VAR, "f4", ("time",), zlib=True, complevel=4,
                              fill_value=np.float32(np.nan))
        v.units = g["units"]
        v.long_name = "precipitation rate at the valid time, UTC"
        v[:] = values
        ds.setncatts({"site": site, "latitude": float(lat), "longitude": float(lon),
                      "grid_latitude": float(g["lat"][i]),
                      "grid_longitude": float(g["lon"][j]), "store": info["store"],
                      "fetched_utc": fu.now_utc(), "citation": CITATION})
    os.replace(tmp, path)


def prefetch(sites, lats, lons, info, workers=None, part="", **kwargs):
    """Fetch the sites without a file, the sites of a chunk from one read of it."""
    from extractors.clms_dekad import select_part
    os.makedirs(info["cache_path"], exist_ok=True)
    g = grid(info)
    _, cy, cx = g["chunk"]
    chunks = {}
    for s in zip(sites, lats, lons):
        if not is_done(info, *s):
            i, j = cell(g, s[1], s[2])
            chunks.setdefault((i // cy, j // cx), []).append((*s, i, j))
    todo = select_part(sorted(chunks), part)
    n_workers = workers or info.get("n_workers", 8)
    n_sites = sum(len(chunks[c]) for c in todo)
    print(f"{n_sites} sites in {len(todo)} chunks to fetch "
          f"into {info['cache_path']} with {n_workers} threads", flush=True)

    def one(key):
        t = time.time()
        a = decode(get(f"{info['store']}/{VAR}/c/0/{key[0]}/{key[1]}"), "<f4")
        a = a.reshape(-1, cy, cx)[:len(g["time"])]
        with _write:
            for site, lat, lon, i, j in chunks[key]:
                write_site(info, g, site, lat, lon, i, j, a[:, i % cy, j % cx])
        return [s[0] for s in chunks[key]], time.time() - t

    with ThreadPoolExecutor(n_workers) as ex:
        futures = {ex.submit(one, key): key for key in todo}
        for f, key in futures.items():
            try:
                done, dt = f.result()
                print(f"done {' '.join(done)}: {dt:.0f} s", flush=True)
            except Exception as e:
                names = " ".join(s[0] for s in chunks[key])
                print(f"failed {names}: {type(e).__name__}: {e}", flush=True)


@lru_cache(maxsize=8)
def _chunk(store, ci, cj):
    """Rates of one chunk of the store, time by its cells."""
    g = _grid[store]
    _, cy, cx = g["chunk"]
    a = decode(get(f"{store}/{VAR}/c/0/{ci}/{cj}"), "<f4")
    return a.reshape(-1, cy, cx)[:len(g["time"])]


def hourly_utc(rate, t):
    """
    Amount of each whole UTC hour of the rates at the 15 minute times t, in the unit
    of the rate times hours, with the start of each hour, NaN for an hour that lacks
    a sample.
    """
    t = t.astype("datetime64[m]")
    first = t[0].astype("datetime64[h]")
    if first < t[0]:
        first += np.timedelta64(1, "h")
    k0 = int((first - t[0]) // np.timedelta64(STEP_MIN, "m"))
    per = 60 // STEP_MIN
    n = (len(rate) - 1 - k0) // per
    k = k0 + per * np.arange(n)
    amount = (rate[k] / 2 + rate[k + 1] + rate[k + 2] + rate[k + 3]
              + rate[k + 4] / 2) / per
    return first + np.arange(n).astype("timedelta64[h]"), amount


def forcing(var, site, lat, lon, info):
    """
    Pixel files of PyCLIFF for cliff_forcing: UTC hour starts, the hourly amounts in m
    of the n_pixels nearest cells, cells by hours, and their latitudes and longitudes.
    """
    if var != "tp":
        raise ValueError(f"PARDIG has precipitation only, not {var}")
    if info.get("pycliff_dir") and info["pycliff_dir"] not in sys.path:
        sys.path.insert(0, info["pycliff_dir"])
    from pycliff.extract.nearest import closest_n_fixed
    g = grid(info)
    _, cy, cx = g["chunk"]
    cells, idx = closest_n_fixed(g["lon"], g["lat"], lon, lat, int(info.get("n_pixels", 3)))
    values, lats, lons, times = [], [], [], None
    for (x, y), (j, i) in zip(cells, idx):
        rate = _chunk(info["store"], i // cy, j // cx)[:, i % cy, j % cx].astype(float)
        times, amount = hourly_utc(rate, g["time"])
        values.append(amount)
        lats.append(y)
        lons.append(x)
    if not np.isfinite(np.asarray(values)).any():
        return None
    return times, np.asarray(values), np.asarray(lats), np.asarray(lons)


def report(sites, lats, lons, info):
    done = [s for s in zip(sites, lats, lons) if is_done(info, *s)]
    print(f"{len(done)} of {len(sites)} sites done in {info['cache_path']}")
    fu.print_sites("pardig", "missing", sorted(set(sites) - {s[0] for s in done}),
                   sites)


def hourly_mm(path, utc, hours):
    """
    Precipitation in mm of each local hour of hours, from the rates of the file of a
    site, NaN for an hour that lacks one of its five samples.
    """
    with xr.open_dataset(path) as ds:
        rate = ds[VAR].values.astype(float)
        t = ds["time"].values.astype("datetime64[m]")
    shift = np.timedelta64(int(round(float(utc) * 60)), "m")
    k = (hours.values.astype("datetime64[m]") - shift - t[0]) \
        // np.timedelta64(STEP_MIN, "m")
    ok = (k >= 0) & (k + 4 < len(rate))
    out = np.full(len(hours), np.nan)
    kk = k[ok].astype(np.int64)
    out[ok] = (rate[kk] / 2 + rate[kk + 1] + rate[kk + 2] + rate[kk + 3]
               + rate[kk + 4] / 2) / 4 * 1000.0
    return out


def extract(dataset, site_info, config):
    from extractors.BasexTractor import BasexTractor
    bxtr = BasexTractor(dataset=dataset, site_info=site_info, config=config)
    if not bxtr.is_resolution_supported(provided_reso='hourly'):
        return None
    info = config["dataset"][dataset]
    date_ = bxtr.get_date_vec()
    hours = pd.DatetimeIndex(np.arange(
        np.datetime64(bxtr.start_date, "h"),
        np.datetime64(bxtr.end_date, "D") + np.timedelta64(1, "D"),
        np.timedelta64(1, "h")))
    utc = site_info.get("UTC")
    path = site_path(info, bxtr.site)
    p = np.full(len(hours), np.nan)
    attrs = {}
    if utc is None or not np.isfinite(utc):
        logger.warning(f"::MISSING:: {bxtr.site} has no UTC offset in the registry, "
                       "so its PARDIG time cannot be set. NaN values will be set.")
    elif not is_done(info, bxtr.site, bxtr.lat, bxtr.lon):
        logger.warning(f"::MISSING:: {dataset} has no PARDIG file for "
                       f"{bxtr.site} at its coordinates in {info['cache_path']}. "
                       "NaN values will be set.")
    else:
        p = hourly_mm(path, utc, hours)
        with xr.open_dataset(path) as ds:
            attrs = {k: ds.attrs[k] for k in ("grid_latitude", "grid_longitude",
                                              "fetched_utc", "store", "citation")}
        attrs["cache_path"] = path
    if bxtr.temporal_resolution == "daily":
        p = p.reshape(-1, 24).sum(axis=1)

    src_data = []
    for tar_name in bxtr.vars_list:
        bxtr.log_var_start(tar_name)
        data = xr.Dataset({tar_name: xr.DataArray(data=p, dims=['time'],
                                                  coords={'time': date_})})
        data = bxtr.convert_units(data, tar_name)
        bxtr.log_var_end(data, tar_name, None)
        src_data.append(data)
    src_dataset = bxtr.merge_and_format(src_data)
    for v in src_dataset.data_vars:
        src_dataset[v].attrs.update(attrs)
    return src_dataset


if __name__ == '__main__':
    import inspect
    print('---------------------------------------------------')
    print('Provider at: ', os.path.dirname(os.path.abspath(inspect.getfile(inspect.currentframe()))))
    print('Provider: ', inspect.getfile(inspect.currentframe()))
    print('---------------------------------------------------')
    print(__doc__)
