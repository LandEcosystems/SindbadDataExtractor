#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Site metadata of the FLUXNET Shuttle, from the BIF file in the zip of the site: the
BADM that AmeriFlux, ICOS and TERN keep for it, such as elevation, the climate the
site team reports, canopy height, leaf area index and soil texture.

The BIF file holds rows of GROUP_ID, VARIABLE and DATAVALUE, a group being one
record, such as a canopy height with its date, species and statistic. The
sourceVariableName of a variable of the json is a BIF variable, and its
bif_aggregate says how the records are combined: latest, the mean of the records of
the latest <variable>_DATE; max; or mean. A record whose <variable>_STATISTIC is a
spread or an extreme, such as Standard Deviation or Maximum, does not count. Each
value is repeated over the time axis, as in the in situ products, and NaN where the
site has no record. The text variables of bif_attributes of the json, such as IGBP
and CLIMATE_KOEPPEN, become attributes of every variable, several values joined by
"; ".
"""
import re
import zipfile

import numpy as np
import pandas as pd
import xarray as xr

import extractors.fluxnet_shuttle as fs
from extractors.shuttle_surface import zip_of

import logging
logger = logging.getLogger(__name__)

# the zip of the site, as for the other Shuttle products, part of the hash
source_files = fs.source_files
CACHE_BY_SITE_ID = True
# statistics of a record that are no central value
NOT_CENTRAL = re.compile(r"deviation|error|minimum|maximum|variance|range|percentile"
                         r"|quantile|quartile", re.I)


def read_bif(zip_path):
    with zipfile.ZipFile(zip_path) as zf:
        with zf.open(fs.zip_member(zf, "BIF")) as f:
            return pd.read_csv(f, dtype=str)


def records(bif, variable):
    """Numeric values of a BIF variable with their dates, central records only."""
    groups = bif[bif["VARIABLE"].str.startswith(variable)]
    g = groups.pivot_table(index="GROUP_ID", columns="VARIABLE", values="DATAVALUE",
                           aggfunc="first")
    if variable not in g:
        return pd.DataFrame(columns=["value", "date"])
    g = g[g[variable].notna()]
    stat = g.get(f"{variable}_STATISTIC", pd.Series("", index=g.index)).fillna("")
    g = g[~stat.str.contains(NOT_CENTRAL)]
    date = g.get(f"{variable}_DATE", pd.Series("", index=g.index)).fillna("")
    # YYYY, YYYYMMDD and YYYYMMDDHHMM compare as the first 8 digits
    date = date.astype(str).str.replace(r"\D", "", regex=True).str[:8].str.ljust(8, "0")
    return pd.DataFrame({"value": pd.to_numeric(g[variable], errors="coerce"),
                         "date": date}).dropna(subset=["value"])


def aggregate(rec, how):
    if not len(rec):
        return np.nan
    if how == "max":
        return float(rec["value"].max())
    if how == "mean":
        return float(rec["value"].mean())
    return float(rec.loc[rec["date"] == rec["date"].max(), "value"].mean())


def text_attrs(bif, names):
    out = {}
    for name in names:
        vals = bif.loc[bif["VARIABLE"] == name, "DATAVALUE"].dropna().unique()
        if len(vals):
            out[f"BIF_{name}"] = "; ".join(str(v) for v in vals)
    return out


def extract(dataset, site_info, config):
    from extractors.BasexTractor import BasexTractor
    bxtr = BasexTractor(dataset=dataset, site_info=site_info, config=config)
    info = config["dataset"][dataset]
    zip_path = zip_of(info, bxtr.site)
    if zip_path is None:
        logger.warning(f"::MISSING:: {dataset} has no shuttle product for {bxtr.site} "
                       f"in {info['cache_path']}.")
        return None
    try:
        bif = read_bif(zip_path)
    except KeyError:
        logger.warning(f"::MISSING:: {bxtr.site} has no BIF file in {zip_path}.")
        return None
    date_ = bxtr.get_date_vec()
    attrs = text_attrs(bif, info.get("bif_attributes", []))
    src_data = []
    for tar_name in bxtr.vars_list:
        var = bxtr.vars[tar_name]
        bxtr.log_var_start(tar_name)
        src = var["sourceVariableName"]
        value = aggregate(records(bif, src), var.get("bif_aggregate", "latest"))
        data = xr.Dataset({tar_name: xr.DataArray(
            data=np.full(len(date_), value), dims=["time"], coords={"time": date_},
            attrs={"units": var["sourceVariableUnit"], "source_variable": src})})
        data = bxtr.convert_units(data, tar_name)
        bxtr.log_var_end(data, tar_name, None)
        src_data.append(data)
    out = bxtr.merge_and_format(src_data)
    for v in out.data_vars:
        out[v].attrs.update({**attrs, "product": zip_path.split("/")[-1]})
    return out


if __name__ == '__main__':
    print(__doc__)
