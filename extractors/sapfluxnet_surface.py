#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Soil water of SAPFLUXNET on the depth_FLUXNET axis, as surface_FLUXCOM.py gives the
soil water and temperature of the eddy covariance sites.

The dataset lists its layers in depths, the suffix of the env_data columns with the
index of the layer on the axis, such as {shallow: 1, deep: 2}. {depth} in the
sourceVariableName of a variable, and of its QC, is each of those suffixes. Every
layer is read by sapfluxnet.extract as a variable of its own, with the same time
steps, QC and daily aggregation as the meteorology of sapfluxnet_clim, and the
layers are then stacked on depth_FLUXNET. A layer that a site does not measure is
NaN. The attributes of the site, such as swc_shallow_depth, are kept.
"""
import copy

import numpy as np
import xarray as xr

import extractors.sapfluxnet as sapfluxnet

LAYER_SEP = "@"
# the zip of the release, as for the other SAPFLUXNET products, part of the hash
source_files = sapfluxnet.source_files
# the state of that zip for prefetch.py --check, which cannot read it as a table
report = sapfluxnet.report


def extract(dataset, site_info, config):
    info = config["dataset"][dataset]
    depths = info["depths"]
    variables = {}
    for name, var in info["variables"].items():
        for depth in depths:
            v = dict(var)
            for key in ("sourceVariableName", "QC", "RANDUNC"):
                if isinstance(v.get(key), str):
                    v[key] = v[key].format(depth=depth)
            variables[f"{name}{LAYER_SEP}{depth}"] = v
    layered = copy.deepcopy(config)
    layered["dataset"][dataset] = dict(info, variables=variables,
                                       sel_variables=list(variables))
    data = sapfluxnet.extract(dataset, site_info, layered)
    if data is None:
        return None
    out = {}
    index = np.array(list(depths.values()))
    for name in info["variables"]:
        layers = [data[f"{name}{LAYER_SEP}{depth}"] for depth in depths]
        da = xr.concat(layers, dim="depth_FLUXNET").assign_coords(
            depth_FLUXNET=index).transpose("depth_FLUXNET", ...)
        da.attrs = dict(layers[0].attrs)
        da.attrs["source_variable"] = info["variables"][name]["sourceVariableName"]
        da.attrs["depth_FLUXNET"] = ", ".join(f"{i}: {d}" for d, i in depths.items())
        out[name] = da
    return xr.Dataset(out)


if __name__ == '__main__':
    print(__doc__)
