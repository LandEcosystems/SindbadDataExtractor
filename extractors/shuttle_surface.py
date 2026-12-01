#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Soil water and temperature of the FLUXNET Shuttle at every layer of a site on the
depth_FLUXNET axis, with the depth of each layer, and the other surface columns
of the half-hourly FLUXMET file, as surface_FLUXCOM.py gives the soil of the v0.07
releases.

A site has the columns SWC_F_MDS_n and TS_F_MDS_n, with n from 1 to as many as 17,
and their QC. {layer} in the sourceVariableName of a variable, and of its QC, is
each n that the site has for SWC or TS, which is also its index on depth_FLUXNET, so
both variables share the axis and a layer one of them lacks is NaN. Every layer is
read by fluxnet_shuttle.extract as a variable of its own, so time steps, QC and
daily aggregation are those of shuttle_clim, from one read of the file.

A variable whose sourceVariableName is VAR_INFO_HEIGHT is the depth of the layers of
the variable named before _depth, in m below the surface, without time. It comes
from the BIFVARINFO file of the zip: VAR_INFO_HEIGHT, negative below the surface,
of the column at its latest VAR_INFO_DATE. A sensor that moved keeps its earlier
heights in the depth_history attribute. Variables without {layer}, such as G_F_MDS,
are read as in fluxnet_shuttle.
"""
import os
import re
import zipfile

import numpy as np
import pandas as pd
import xarray as xr

import extractors.fluxnet_shuttle as fs

import logging
logger = logging.getLogger(__name__)

LAYER_SEP = "@"
DEPTH = "VAR_INFO_HEIGHT"
LAYERED = re.compile(r"^(SWC|TS)_F_MDS_(\d+)$")
# the zip of the site, as for the other Shuttle products, part of the hash
source_files = fs.source_files
CACHE_BY_SITE_ID = True


def zip_of(info, site):
    rec = fs.site_record(info, site)
    if rec is None:
        return None
    path = os.path.join(fs.cache_folder(info), str(rec["file"]))
    return path if os.path.exists(path) else None


def layer_numbers(zip_path):
    """Layer numbers n of the SWC_F_MDS_n and TS_F_MDS_n columns of the site."""
    with zipfile.ZipFile(zip_path) as zf:
        for kind in ("FLUXMET_HH", "FLUXMET_HR"):
            try:
                name = fs.zip_member(zf, kind)
            except (KeyError, ValueError, IndexError):
                continue
            with zf.open(name) as f:
                cols = f.readline().decode().strip().split(",")
            return sorted({int(m.group(2)) for c in cols for m in [LAYERED.match(c)] if m})
    return []


def layer_depths(zip_path):
    """
    Column to its depth in m below the surface at its latest date, and the dated
    heights of a column whose sensor moved.
    """
    depth, history = {}, {}
    with zipfile.ZipFile(zip_path) as zf:
        names = [n for n in zf.namelist() if re.search(r"BIFVARINFO_(HH|HR)_", n)]
        if not names:
            return depth, history
        with zf.open(names[0]) as f:
            b = pd.read_csv(f, dtype=str)
    g = b.pivot_table(index="GROUP_ID", columns="VARIABLE", values="DATAVALUE",
                      aggfunc="first")
    if "VAR_INFO_VARNAME" not in g or DEPTH not in g:
        return depth, history
    g = g[g["VAR_INFO_VARNAME"].astype(str).str.match(LAYERED.pattern)]
    g = g.assign(height=pd.to_numeric(g[DEPTH], errors="coerce"),
                 date=g.get("VAR_INFO_DATE", pd.Series("", index=g.index)).fillna(""))
    for col, rows in g.groupby("VAR_INFO_VARNAME"):
        rows = rows.dropna(subset=["height"]).sort_values("date")
        if not len(rows):
            continue
        depth[col] = -float(rows["height"].iloc[-1])
        if rows["height"].nunique() > 1:
            history[col] = "; ".join(f"{d or '?'}: {-h:g} m"
                                     for d, h in zip(rows["date"], rows["height"]))
    return depth, history


def extract(dataset, site_info, config):
    info = config["dataset"][dataset]
    site = site_info["site_ID"]
    zip_path = zip_of(info, site)
    if zip_path is None:
        logger.warning(f"::MISSING:: {dataset} has no shuttle product for {site} in "
                       f"{info['cache_path']}.")
        return None
    layers = layer_numbers(zip_path)
    variables, columns, depth_of = {}, {}, {}
    for name, var in info["variables"].items():
        src = var["sourceVariableName"]
        if src == DEPTH:
            depth_of[name] = name.replace("_depth", "", 1)
            continue
        if "{layer}" in src:
            for n in layers:
                v = dict(var)
                for key in ("sourceVariableName", "QC", "RANDUNC"):
                    if isinstance(v.get(key), str):
                        v[key] = v[key].format(layer=n)
                variables[f"{name}{LAYER_SEP}{n}"] = v
        else:
            variables[name] = var
    # every column is read by its own name
    for v in variables.values():
        columns[v["sourceVariableName"]] = v["sourceVariableName"]
    layered = dict(config, dataset={**config["dataset"], dataset: dict(
        info, variables=variables, sel_variables=list(variables),
        columns={**info.get("columns", {}), **columns})})
    data = fs.extract(dataset, site_info, layered)
    if data is None:
        return None

    out = {}
    index = np.array(layers, dtype=int)
    for name, var in info["variables"].items():
        if name in depth_of:
            continue
        if "{layer}" not in var["sourceVariableName"]:
            out[name] = data[name]
            continue
        if not len(layers):
            continue
        parts = [data[f"{name}{LAYER_SEP}{n}"] for n in layers]
        da = xr.concat(parts, dim="depth_FLUXNET").assign_coords(
            depth_FLUXNET=index).transpose("depth_FLUXNET", ...)
        da.attrs = {k: v for k, v in parts[0].attrs.items() if k != "source_column"}
        da.attrs["source_columns"] = ", ".join(p.attrs.get("source_column", "")
                                               for p in parts)
        out[name] = da

    depths, history = layer_depths(zip_path)
    for name, of in depth_of.items():
        if of not in out:
            continue
        pattern = info["variables"][of]["sourceVariableName"]
        cols = [pattern.format(layer=n) for n in layers]
        da = xr.DataArray(
            np.array([depths.get(c, np.nan) for c in cols]).reshape(-1, 1, 1),
            dims=("depth_FLUXNET", "latitude", "longitude"),
            coords={"depth_FLUXNET": index, "latitude": data["latitude"].values,
                    "longitude": data["longitude"].values},
            attrs={"units": info["variables"][name]["variableUnit"],
                   "source_variable": DEPTH})
        moved = {c: history[c] for c in cols if c in history}
        if moved:
            da.attrs["depth_history"] = " | ".join(f"{c}: {h}" for c, h in moved.items())
        out[name] = da
    result = xr.Dataset(out)
    result.attrs = dict(data.attrs)
    return result


if __name__ == '__main__':
    print(__doc__)
