#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compare the ERA5 forcing of the CLIFF gap filling in the prefetch cache with the
ERA5 pixel files of the Julia extractor that the MATLAB CLIFF runs of 2021 read.

The new side is the cache of the cliff_forcing dataset of --forcing-json, by default
configuration/datasets/cliff_forcing_era5.yaml, written by prefetch.py through
extractors/cliff_forcing.py:
    <cache_path>/<var>/<site>/<var>_Z_BIG_1950_2025_pix_ALL_of_3.nc
On the cluster cache_path is
    /Net/Groups/BGI/work_3/sindbad/site_cubes/ancillary_data/prefetch/cliff_forcing/ERA5.e1
The newest file of a site and variable is used.

The old side is the output of extractera5_yax.jl, March 2025, one folder per
product of --collections:
    <julia-root>/<collection>/ERA5_e1_ncPix/<var>/<site>/
        <var>_Z_BIG_1950_2020_pix_ALL_of_3.nc
with julia-root /Net/Groups/BGI/work_3/cliff/data and the collections
fluxnetBGI2021.BRK15.HR, 205 sites, and fluxnetBGI2021.LTL07.HR, 211 sites. The
folders rH_backup and rH_cf of those products are not compared. The older
fluxnetBGI2020 extract is not compared either: it was cut with NCO, not with the
Julia extractor, and its files store no cell coordinates.

Both sides read the hourly ERA5 e1 files of /Net/Groups/data_BGC/era5/e1/0d25_hourly.
They are compared on the hours both hold, 1950 to 2020, after both time axes are put
on whole hours since 1900-01-01 UTC. Per collection, site and variable the csv holds:
    cells        same: the same cells in the same order; reordered: the same cells
                 in another order, whose values are compared after reordering;
                 other: other cells, whose values are not compared
    offset_old_deg, offset_new_deg
                 degrees by which the registry coordinates lie from the first cell
                 of each side, which tells a moved site from a wrong pick
    n_hours_old, n_hours_new, n_hours_common
    nan_mismatch values that are NaN on one side only
    max_abs_diff, max_rel_diff, mean_diff, rmse
                 over the common hours and all cells, new minus old, the relative
                 difference divided by the largest absolute old value
    status       identical, equal_f32 for a largest relative difference of at most
                 1e-6, differs, other_cells, missing_new or missing_old

Both sides are only read. Run it with the python of the site_cubes env, as
run.sbatch does.
"""

import argparse
import glob
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SDX_ROOT = "/Net/Groups/BGI/work_3/sindbad/site_cubes"
DEFAULTS = {
    "forcing_json": os.path.join(REPO, "configuration", "datasets",
                                 "cliff_forcing_era5.yaml"),
    "julia_root": "/Net/Groups/BGI/work_3/cliff/data",
    "collections": "fluxnetBGI2021.BRK15.HR,fluxnetBGI2021.LTL07.HR",
    "registry": os.path.join(SDX_ROOT, "ancillary_data", "insitu",
                             "sites_consolidated.csv"),
}
FACTOR_H = {"seconds": 1 / 3600.0, "minutes": 1 / 60.0, "hours": 1.0, "days": 24.0}
F32_REL = 1e-6


def newest(pattern):
    """The last file of a glob pattern in sorted order, the one of the latest end year."""
    files = sorted(glob.glob(pattern))
    return files[-1] if files else None


def hours_since_1900(values, units):
    """Times of a netCDF time axis as whole hours since 1900-01-01 UTC."""
    unit, _, origin = units.partition(" since ")
    origin = np.datetime64(origin.strip().replace(" ", "T"), "s")
    shift = (origin - np.datetime64("1900-01-01T00:00:00", "s")) / np.timedelta64(1, "h")
    h = np.asarray(values, dtype=float) * FACTOR_H[unit.strip().lower()] + shift
    hr = np.round(h)
    if np.nanmax(np.abs(h - hr), initial=0.0) > 1e-3:
        raise ValueError(f"time is not on whole hours, units {units}")
    return hr.astype(np.int64)


def read(path, var):
    """Values as time by cells, the cell coordinates and the hours since 1900."""
    import netCDF4
    with netCDF4.Dataset(path) as ds:
        name = var if var in ds.variables else next(
            k for k, v in ds.variables.items() if v.ndim == 2)
        v = ds.variables[name]
        a = np.ma.filled(np.ma.asarray(v[:], dtype=float), np.nan)
        if v.dimensions[0] != "time":
            a = a.T
        lat = np.asarray(ds.variables["lat"][:], dtype=float)
        lon = np.asarray(ds.variables["lon"][:], dtype=float) % 360.0
        t = hours_since_1900(ds.variables["time"][:], ds.variables["time"].units)
    return a, lat, lon, t


def offset_deg(lat, lon, cell_lat, cell_lon):
    """Largest of the latitude and longitude distance in degrees, lon wrapped."""
    if not np.isfinite(lat):
        return np.nan
    dlon = abs((lon % 360.0 - cell_lon + 180.0) % 360.0 - 180.0)
    return max(abs(lat - cell_lat), dlon)


def compare(job):
    coll, var, site, old, new, lat, lon = job
    row = {"collection": coll, "var": var, "site": site, "old": old, "new": new}
    if new is None:
        return {**row, "status": "missing_new"}
    if old is None:
        return {**row, "status": "missing_old"}
    try:
        a, la_a, lo_a, t_a = read(old, var)
        b, la_b, lo_b, t_b = read(new, var)
    except Exception as e:
        return {**row, "status": "unreadable", "message": f"{type(e).__name__}: {e}"}
    row.update(n_hours_old=len(t_a), n_hours_new=len(t_b),
               offset_old_deg=offset_deg(lat, lon, la_a[0], lo_a[0]),
               offset_new_deg=offset_deg(lat, lon, la_b[0], lo_b[0]),
               cells_old=";".join(f"{x:g},{y:g}" for x, y in zip(la_a, lo_a)),
               cells_new=";".join(f"{x:g},{y:g}" for x, y in zip(la_b, lo_b)))
    key_a = [(round(x, 4), round(y, 4)) for x, y in zip(la_a, lo_a)]
    key_b = [(round(x, 4), round(y, 4)) for x, y in zip(la_b, lo_b)]
    if key_a == key_b:
        row["cells"] = "same"
    elif sorted(key_a) == sorted(key_b):
        row["cells"] = "reordered"
        b = b[:, [key_b.index(k) for k in key_a]]
    else:
        return {**row, "cells": "other", "status": "other_cells"}
    common, ia, ib = np.intersect1d(t_a, t_b, assume_unique=True, return_indices=True)
    a, b = a[ia], b[ib]
    na, nb = np.isnan(a), np.isnan(b)
    both = ~(na | nb)
    d = b[both] - a[both]
    scale = np.nanmax(np.abs(a), initial=0.0) or 1.0
    row.update(n_hours_common=len(common), first_hour=int(common[0]) if len(common)
               else None, last_hour=int(common[-1]) if len(common) else None,
               nan_mismatch=int((na != nb).sum()))
    if d.size:
        row.update(max_abs_diff=float(np.abs(d).max()), mean_diff=float(d.mean()),
                   rmse=float(np.sqrt(np.mean(d ** 2))))
        row["max_rel_diff"] = row["max_abs_diff"] / scale
    if not len(common) or not d.size:
        row["status"] = "differs"
    elif row["nan_mismatch"] == 0 and row["max_abs_diff"] == 0.0:
        row["status"] = "identical"
    elif row["nan_mismatch"] == 0 and row["max_rel_diff"] <= F32_REL:
        row["status"] = "equal_f32"
    else:
        row["status"] = "differs"
    return row


def jobs(args, info):
    reg = pd.read_csv(args.registry, usecols=["site", "latitude", "longitude"])
    coords = {r.site: (r.latitude, r.longitude) for r in reg.itertuples()}
    variables = args.vars.split(",") if args.vars else info["variables"]
    wanted = set(args.sites.split(",")) if args.sites else None
    out = []
    for coll in args.collections.split(","):
        root = os.path.join(args.julia_root, coll, "ERA5_e1_ncPix")
        for var in variables:
            sites = sorted(os.path.basename(p) for p in glob.glob(os.path.join(root, var, "*"))
                           if os.path.isdir(p))
            for site in sites:
                if wanted and site not in wanted:
                    continue
                old = newest(os.path.join(root, var, site, f"{var}_Z_BIG_*_pix_ALL_of_*.nc"))
                new = newest(os.path.join(info["cache_path"], var, site,
                                          f"{var}_Z_BIG_*_pix_ALL_of_*.nc"))
                lat, lon = coords.get(site, (np.nan, np.nan))
                out.append((coll, var, site, old, new, float(lat), float(lon)))
    return out


def summary(df):
    print("\nfiles per status")
    print(df.pivot_table(index=["collection", "var"], columns="status", values="site",
                         aggfunc="count", fill_value=0).to_string())
    cmp = df[df["status"].isin(["identical", "equal_f32", "differs"])]
    if len(cmp):
        print("\nlargest differences of the compared files")
        print(cmp.groupby("var")[["max_abs_diff", "max_rel_diff", "nan_mismatch"]]
              .max().to_string())
    other = df[df["status"] == "other_cells"]
    if len(other):
        polar = other["cells_new"].str.split(",").str[0].astype(float).abs() >= 89
        print(f"\n{len(other)} files at other cells, {int(polar.sum())} of them with "
              f"the new first cell next to a pole, which is the cache before the "
              f"fix_bugs pick")
        moved = other[~polar & (other["offset_old_deg"] > 0.125)]
        if len(moved):
            print("sites whose registry coordinates lie outside the old first cell, "
                  "which the registry moved since 2021:")
            print(moved.drop_duplicates("site")[["site", "offset_old_deg",
                                                 "offset_new_deg"]].to_string(index=False))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--forcing-json", default=DEFAULTS["forcing_json"])
    p.add_argument("--julia-root", default=DEFAULTS["julia_root"])
    p.add_argument("--collections", default=DEFAULTS["collections"])
    p.add_argument("--registry", default=DEFAULTS["registry"])
    p.add_argument("--vars", default=None, help="comma separated, default the json list")
    p.add_argument("--sites", default=None, help="comma separated, default all")
    p.add_argument("--workers", type=int,
                   default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    p.add_argument("--out", required=True, help="csv to write")
    args = p.parse_args(argv)
    import yaml
    with open(args.forcing_json) as f:
        info = yaml.safe_load(f)
    todo = jobs(args, info)
    print(f"{len(todo)} files of {args.collections} against {info['cache_path']}",
          flush=True)
    with ProcessPoolExecutor(max_workers=max(1, args.workers)) as ex:
        rows = list(ex.map(compare, todo, chunksize=4))
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    df.to_csv(args.out, index=False)
    summary(df)
    print(f"\nwritten {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
