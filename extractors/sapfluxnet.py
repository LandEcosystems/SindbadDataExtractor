#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Sap flow and site meteorology of SAPFLUXNET, read from the zip of release 0.1.5,
Zenodo record 3971689, at cache_path of the json. sapfluxnet_sites.py makes the
site list of the registry from the same zip.

A site has data at up to three levels, each in csv/<level>/ of the zip:
    plant     sap flow per tree, cm3 h-1, 194 sites
    sapwood   sap flux density per tree, cm3 cm-2 h-1, 165 sites
    leaf      sap flow per leaf area, cm3 cm-2 h-1, 39 sites
<site>_sapf_data.csv has one column per tree and <site>_sapf_flags.csv its flags.
<site>_env_data.csv holds the meteorology of the site, the same at every level, and
<site>_env_md.csv tells for each variable whether it was measured on or off site.

The sourceVariableName of a variable of the json picks what extract gives:
    <level>_mean, <level>_median   mean and median over the trees with data
    <level>_n                      number of trees with data
    <level>_qc                     fraction of good tree time steps
    stand_T, stand_T_qc            stand transpiration and its QC, see below
    env_<name>, env_<name>_qc      a column of env_data, such as env_ta, and its QC
    unavailable                    NaN, for a variable a reader needs in the file

TIMESTAMP is in UTC and marks the end of a time step: the hourly incoming shortwave
radiation of the sites peaks about one step after solar noon when it is read as the
start. It is rounded to the step of the table, as some sites store it a few seconds
off, moved back by one step to the start, and moved to local standard time with the
UTC offset of the site registry, the time of the cubes. The
5 to 60 minute steps of a tree become hourly means of its rate, for hours with all
their steps. A step is good when it has a value and its flag holds no warning,
such as OUT_WARN or RANGE_WARN, and the QC of an hour is the fraction of good steps
of the trees that have data in the record. The trees of a site are then combined
per hour. Precipitation is summed to hours, and every other variable of env_data is
averaged. Daily values follow the rules of fluxnet_shuttle.to_daily, sums for the
variables with isWater, so that sap flow is a volume per day.

Stand transpiration in mm per time step is the mean sap flux density of the trees
times the sapwood area of the stand per ground area,
    T = Js * BA * k * 1e-3
with Js in cm3 cm-2 h-1, BA the stand basal area st_basal_area in m2 ha-1, which
equals cm2 m-2, and k the ratio of sapwood area pl_sapw_area to the basal area from
pl_dbh, summed over the measured trees. Js comes from the sapwood level, or from
the plant level divided by pl_sapw_area of each tree when the site has no sapwood
level. A site without BA, or without trees with both pl_sapw_area and pl_dbh, gets
no stand_T. This is a simple upscaling for a first look, with one k for all species.
"""
import io
import os
import re
import zipfile

import numpy as np
import pandas as pd
import xarray as xr

from extractors.fluxnet_shuttle import daytime_weight, hourly_scale, to_daily

import logging
logger = logging.getLogger(__name__)

LEVELS = ("plant", "sapwood", "leaf")
# Flags of SAPFLUXNET that mark a step as not good.
BAD_FLAG = re.compile(r"WARN")
# env_data columns summed to hours, all others are averaged.
SUMMED = {"precip"}
# Source name of the variables that SAPFLUXNET never measures but a reader needs in
# the file, such as PA, LW_IN, H and LE of the CLIFF input. They are NaN.
UNAVAILABLE = "unavailable"


def zip_path(info):
    return info["cache_path"]


def source_files(info, site, freq):
    """The release zip, so that a new copy of it extracts the sites again."""
    path = zip_path(info)
    return [path] if os.path.exists(path) else []


def report(sites, lats, lons, info):
    """State of the zip for prefetch.py --check, which is not a table of sites."""
    path = zip_path(info)
    if not os.path.exists(path):
        print(f"sapfluxnet: no release zip at {path}, see sapfluxnet_sites.py")
        return
    pat = re.compile(rf"/csv/(?:{'|'.join(LEVELS)})/(.+)_site_md\.csv$")
    with zipfile.ZipFile(path) as zf:
        codes = {m.group(1) for n in zf.namelist() for m in [pat.search(n)] if m}
    found = codes & set(sites)
    print(f"sapfluxnet: {len(codes)} sites in {path}, {len(found)} of them in the "
          f"site list, which has {len(sites)} sites")
    extra = sorted(codes - set(sites))
    if extra:
        print("    in the zip, not in the site list: " + " ".join(extra))


def members(zf, site):
    """{(level, kind): member name} of a site, such as (plant, sapf_data)."""
    pat = re.compile(rf"/csv/({'|'.join(LEVELS)})/{re.escape(site)}_(\w+)\.csv$")
    out = {}
    for n in zf.namelist():
        m = pat.search(n)
        if m:
            out[(m.group(1), m.group(2))] = n
    return out


def read_csv(zf, name, **kw):
    with zf.open(name) as f:
        return pd.read_csv(io.TextIOWrapper(f, encoding="utf-8"), low_memory=False,
                           **kw)


def step_of(index):
    """The most common time step of an index in whole minutes, an hour for one row."""
    if len(index) < 2:
        return pd.Timedelta("60min")
    steps = pd.Series(index[1:] - index[:-1]).dt.round("min")
    return steps.mode().iloc[0]


def read_series(zf, name, utc):
    """
    A data or flags table indexed by the start of its steps in local standard time,
    without solar time. TIMESTAMP marks the end of a step and some sites store it a
    few seconds off, so it is rounded to the step of the table first. The solar time
    column is solar_TIMESTAMP at most sites and TIMESTAMP_solar at 19 sites of 0.1.5.
    """
    df = read_csv(zf, name, keep_default_na=False, na_values=["NA", ""])
    t = pd.DatetimeIndex(pd.to_datetime(df.pop("TIMESTAMP"), utc=True)
                         .dt.tz_convert(None))
    df = df.drop(columns=["solar_TIMESTAMP", "TIMESTAMP_solar"], errors="ignore")
    step = step_of(t)
    t = t.round(step) - step + pd.Timedelta(hours=float(utc))
    df.index = t
    return df[~df.index.duplicated()]


def good_steps(values, flags):
    """True where a step has a value and its flag no warning."""
    f = flags.reindex(index=values.index, columns=values.columns)
    warned = f.apply(lambda c: c.astype(str).str.contains(BAD_FLAG, na=False))
    return values.notna() & ~warned


def to_hours(values, good, how="mean"):
    """
    Hourly values and good fractions of each column, for hours with all their steps.
    Steps of an hour or longer are kept as they are.
    """
    step = step_of(values.index)
    if step >= pd.Timedelta("60min"):
        return values, good.astype(float).where(values.notna())
    n = int(round(pd.Timedelta("60min") / step))
    hours = values.index.floor("h")
    g = values.groupby(hours)
    full = g.count() == n
    agg = g.sum(min_count=n) if how == "sum" else g.mean()
    return agg.where(full), good.astype(float).groupby(hours).mean()


def sap_hourly(zf, mem, level, utc):
    """Hourly per tree values and good fractions of a level, or None."""
    if (level, "sapf_data") not in mem:
        return None, None
    data = read_series(zf, mem[(level, "sapf_data")], utc).astype(float)
    flags = read_series(zf, mem[(level, "sapf_flags")], utc) \
        if (level, "sapf_flags") in mem else pd.DataFrame(index=data.index)
    return to_hours(data, good_steps(data, flags))


def tree_stats(values, good):
    """Site series of the trees: mean, median, n and qc."""
    has_data = values.notna().any(axis=0)
    return {"mean": values.mean(axis=1), "median": values.median(axis=1),
            "n": values.notna().sum(axis=1).astype(float),
            "qc": good.loc[:, has_data].mean(axis=1)}


def stand_factor(zf, mem):
    """
    BA * k, the sapwood area of the stand in cm2 per m2 of ground, with its parts,
    or None when the metadata do not give it.
    """
    level = next((lv for lv in LEVELS if (lv, "stand_md") in mem), None)
    if level is None:
        return None, {}
    stand = read_csv(zf, mem[(level, "stand_md")]).iloc[0]
    ba = pd.to_numeric(stand.get("st_basal_area"), errors="coerce")
    plants = pd.concat([read_csv(zf, mem[(lv, "plant_md")]) for lv in LEVELS
                        if (lv, "plant_md") in mem]).drop_duplicates("pl_code")
    sapw = pd.to_numeric(plants["pl_sapw_area"], errors="coerce")
    dbh = pd.to_numeric(plants["pl_dbh"], errors="coerce")
    ok = sapw.notna() & dbh.notna() & (dbh > 0)
    if not np.isfinite(ba) or not ok.any():
        return None, {}
    k = sapw[ok].sum() / (np.pi * (dbh[ok] / 2) ** 2).sum()
    return float(ba * k), {"basal_area": float(ba), "sapwood_to_basal_area": float(k),
                           "trees_for_k": int(ok.sum())}


def flux_density(zf, mem, utc):
    """Hourly sap flux density per tree in cm3 cm-2 h-1, with its good fractions."""
    v, g = sap_hourly(zf, mem, "sapwood", utc)
    if v is not None:
        return v, g, "sapwood"
    v, g = sap_hourly(zf, mem, "plant", utc)
    if v is None:
        return None, None, ""
    plants = read_csv(zf, mem[("plant", "plant_md")]).set_index("pl_code")
    area = pd.to_numeric(plants["pl_sapw_area"], errors="coerce").reindex(v.columns)
    keep = area.notna().values
    return v.loc[:, keep] / area[keep], g.loc[:, keep], "plant / pl_sapw_area"


def env_hourly(zf, mem, utc):
    """Hourly env_data and good fractions, with the env_md of the site."""
    level = next((lv for lv in LEVELS if (lv, "env_data") in mem), None)
    if level is None:
        return None, None, {}
    data = read_series(zf, mem[(level, "env_data")], utc).astype(float)
    flags = read_series(zf, mem[(level, "env_flags")], utc) \
        if (level, "env_flags") in mem else pd.DataFrame(index=data.index)
    good = good_steps(data, flags)
    cols = {}
    for c in data.columns:
        how = "sum" if c in SUMMED else "mean"
        cols[c] = to_hours(data[[c]], good[[c]], how)
    values = pd.concat([v for v, _ in cols.values()], axis=1)
    goods = pd.concat([g for _, g in cols.values()], axis=1)
    md = read_csv(zf, mem[(level, "env_md")]).iloc[0].to_dict() \
        if (level, "env_md") in mem else {}
    return values, goods, md


def site_series(zip_file, site, utc, wanted):
    """{source variable name: hourly series} for the names in wanted, and attributes."""
    out, attrs = {}, {}
    with zipfile.ZipFile(zip_file) as zf:
        mem = members(zf, site)
        if not mem:
            return out, attrs
        for level in LEVELS:
            if not any(w.startswith(level + "_") for w in wanted):
                continue
            v, g = sap_hourly(zf, mem, level, utc)
            if v is None:
                continue
            for stat, s in tree_stats(v, g).items():
                out[f"{level}_{stat}"] = s
            attrs[f"{level}_trees"] = int(v.shape[1])
        if any(w.startswith("stand_") for w in wanted):
            factor, parts = stand_factor(zf, mem)
            if factor is not None:
                js, g, src = flux_density(zf, mem, utc)
                if js is not None:
                    out["stand_T"] = js.mean(axis=1) * factor * 1e-3
                    out["stand_T_qc"] = g.loc[:, js.notna().any(axis=0)].mean(axis=1)
                    attrs.update({f"stand_{k}": v for k, v in parts.items()})
                    attrs["stand_flux_density_from"] = src
        if any(w.startswith("env_") for w in wanted):
            v, g, md = env_hourly(zf, mem, utc)
            if v is not None:
                for c in v.columns:
                    out[f"env_{c}"] = v[c]
                    out[f"env_{c}_qc"] = g[c]
                attrs.update({f"env_md_{k}": str(val) for k, val in md.items()
                              if k != "si_code"})
        attrs["levels"] = "+".join(lv for lv in LEVELS if (lv, "sapf_data") in mem)
    return out, attrs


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
    daily = bxtr.temporal_resolution == "daily"
    utc = site_info.get("UTC")
    wanted = {bxtr.vars[v]["sourceVariableName"] for v in bxtr.vars_list}
    series, attrs = {}, {}
    if utc is None or not np.isfinite(utc):
        logger.warning(f"::MISSING:: {bxtr.site} has no UTC offset in the registry, "
                       "so its SAPFLUXNET time cannot be set. NaN values will be set.")
    elif not os.path.exists(zip_path(info)):
        logger.warning(f"::MISSING:: no SAPFLUXNET zip at {zip_path(info)}. "
                       "NaN values will be set.")
    else:
        series, attrs = site_series(zip_path(info), bxtr.site, utc, wanted)
        if not series:
            logger.warning(f"::MISSING:: {bxtr.site} has no SAPFLUXNET data. "
                           "NaN values will be set.")

    def hourly(src):
        s = series.get(src)
        return None if s is None else s.reindex(hours).values.astype(float)

    # The extraterrestrial radiation of env_data is the potential radiation that
    # weighs the hours of the daytime means, as SW_IN_POT does for the Shuttle.
    weights = {}
    if daily and hourly("env_ext_rad") is not None:
        weights["SW_IN_POT"] = daytime_weight(hourly("env_ext_rad").reshape(-1, 24))
    src_data = []
    for tar_name in bxtr.vars_list:
        var = bxtr.vars[tar_name]
        bxtr.log_var_start(tar_name)
        src = var["sourceVariableName"]
        h = hourly(src)
        if h is None:
            if series and src != UNAVAILABLE:
                logger.warning(f"::MISSING:: {bxtr.site} has no {src} for {tar_name}. "
                               "NaN values will be set.")
            h = np.full(len(hours), np.nan)
        if not daily:
            values = h * hourly_scale(tar_name, var)
        elif "DayTime" in tar_name and "SW_IN_POT" not in weights:
            values = np.full(len(date_), np.nan)
        else:
            values = to_daily(h.reshape(-1, 24), tar_name, var, weights)
        data = xr.Dataset({tar_name: xr.DataArray(
            data=values, dims=['time'], coords={'time': date_},
            attrs={"units": var["sourceVariableUnit"], "source_variable": src})})
        data = bxtr.convert_units(data, tar_name)
        bxtr.log_var_end(data, tar_name, None)
        src_data.append(data)
    src_dataset = bxtr.merge_and_format(src_data)
    for v in src_dataset.data_vars:
        src_dataset[v].attrs.update({k: (str(x) if not isinstance(x, (int, float))
                                         else x) for k, x in attrs.items()})
        src_dataset[v].attrs["product"] = os.path.basename(zip_path(info))
    return src_dataset


if __name__ == '__main__':
    print(__doc__)
