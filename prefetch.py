#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fill the site caches of the footprint extractors once, before run_extraction.py.

Remote products are fetched for all sites missing from the cache_path of each
selected dataset, in batches that suit each source. Sites already in the cache are
skipped, so an interrupted run resumes where it stopped and later runs only fetch new
sites. A site is its id with its coordinates, so a site whose coordinates moved by
more than footprint_utils.COORD_TOL_DEG is fetched again at the new ones, next to
its rows at the old ones. Providers that set CACHE_BY_SITE_ID, such as the FLUXNET
Shuttle, whose tower data do not depend on the coordinates, look up the id alone.

usage:
    python prefetch.py [dataset ...] [--sites-csv csv] [--catalog file] [--workers n]
                       [--step submit|status|process] [--part i/n]

The datasets are files of configuration/datasets, read at daily resolution, by
default all those that set cache_path but those of the cliffin cubes, which read
the caches of other datasets. Sites and coordinates come
from --sites-csv with site, latitude and longitude columns when given, otherwise
from the site registry of the catalog. --step is only used by vf_modis, whose
AppEEARS request is asynchronous.

--part i/n, with i from 1 to n, fetches only part i of n of the work of the datasets
whose prefetch takes a part, such as the years of clms_dekad or the sites of
ndvi_landsat, so that the jobs of a cluster array share one cache without
overlapping. prefetch_array.sh submits such an array.

--check fetches nothing. It lists for each dataset the sites missing from its cache
and, among the sites with rows under their id, those whose rows all lie farther
than footprint_utils.COORD_TOL_DEG from the coordinates of the site list. Such a
site counts as missing. Rows cached before the coordinates were stored with them
match any location and are counted as without stored coordinates. For a provider
with CACHE_BY_SITE_ID, whose data do not depend on the coordinates, only the
missing ids are listed.

Providers whose cache needs several sources per site, such as era5_API, define
complete_sites(cache, info), which --check calls with the rows at the coordinates
of each site to count the cached sites.

--cache-dir moves the folder that holds the caches of the datasets to another folder,
for example to prefetch on a local computer and copy the caches to the cluster
afterwards. The folder replaced is the common folder of the cache_path of all
datasets with a cache, and the paths in PATH_KEYS below it keep their place relative
to it, so a local copy needs the same layout.
"""
import argparse
import importlib
import inspect
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import utils.pipeline as pl  # noqa: E402
from utils.setup_config import dataset_keys, load_dataset  # noqa: E402
import extractors.footprint_utils as fu  # noqa: E402

# Paths of a dataset that point into the cache folder.
PATH_KEYS = ["cache_path", "peak_dir", "work_dir", "tiles_path", "code_dir",
             "shuttle_cache_path"]


def site_table(args, cat):
    df = pd.read_csv(args.sites_csv or cat["registry"])
    return (df["site"].astype(str).tolist(), df["latitude"].astype(float).tolist(),
            df["longitude"].astype(float).tolist())


def move_cache_dir(infos, cache_dir):
    """Replace the common folder of the cache paths by cache_dir in all PATH_KEYS."""
    caches = [v["cache_path"] for v in infos.values() if v.get("cache_path")]
    if not caches:
        return
    root = os.path.commonpath([os.path.dirname(c) for c in caches])
    print(f"cache folder {root} -> {cache_dir}")
    for info in infos.values():
        for key in PATH_KEYS:
            path = info.get(key, "")
            if path and os.path.commonpath([root, path]) == root:
                info[key] = os.path.join(cache_dir, os.path.relpath(path, root))


def check(name, info, sites, lats, lons, provider=None):
    """
    Print the sites of the list that the cache of a dataset lacks, and those whose
    rows lie only at other coordinates. A provider with complete_sites(cache, info)
    decides which sites count as cached, and one with report(sites, lats, lons, info)
    prints the state of its own cache.
    """
    path = info["cache_path"]
    if hasattr(provider, "report"):
        provider.report(sites, lats, lons, info)
        return
    if not os.path.exists(path):
        print(f"{name}: no cache at {path}, all {len(sites)} sites missing")
        return
    lookup = fu.site_lookup(fu.read_cache(path))
    by_id = getattr(provider, "CACHE_BY_SITE_ID", False)
    found = [lookup(s) if by_id else lookup(s, la, lo)
             for s, la, lo in zip(sites, lats, lons)]
    if hasattr(provider, "complete_sites"):
        have = provider.complete_sites(pd.concat(found), info)
    else:
        have = {s.lower() for s, rows in zip(sites, found) if len(rows)}
    missing = [s for s in sites if s.lower() not in have]
    if by_id:
        # the data of such a cache do not depend on the coordinates, so the ones
        # stored with its rows are not compared with those of the site list
        print(f"{name}: {len(sites) - len(missing)} of {len(sites)} sites cached, "
              f"{len(missing)} missing, looked up by site id, in {path}")
        fu.print_sites(name, "missing", missing, sites)
        return
    moved, unknown = [], 0
    for site, lat, lon in zip(sites, lats, lons):
        rows = lookup(site)
        if len(rows) == 0:
            continue
        if not {"latitude", "longitude"} <= set(rows.columns) or \
                rows[["latitude", "longitude"]].isna().all().any():
            unknown += 1
            continue
        d = np.nanmin(np.maximum(np.abs(rows["latitude"].astype(float) - lat),
                                 np.abs(rows["longitude"].astype(float) - lon)))
        if d > fu.COORD_TOL_DEG:
            moved.append((d, site))
    print(f"{name}: {len(sites) - len(missing)} of {len(sites)} sites cached, "
          f"{len(missing)} missing, {len(moved)} only at other coordinates, {unknown} "
          f"without stored coordinates, in {path}")
    fu.print_sites(name, "missing", missing, sites)
    fu.print_sites(name, "only at other coordinates, farthest first",
                   [f"{s} ({d:.4f} deg)" for d, s in sorted(moved, reverse=True)])


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("datasets", nargs="*")
    p.add_argument("--sites-csv", default="",
                   help="sites, by default those of the registry of the catalog")
    p.add_argument("--catalog", default=pl.CATALOG)
    p.add_argument("--workers", type=int, default=None)
    p.add_argument("--step", default="process", choices=["submit", "status", "process"])
    p.add_argument("--check", action="store_true",
                   help="only report the sites missing from each cache")
    p.add_argument("--cache-dir", default="",
                   help="folder that replaces the cache folder of the jsons")
    p.add_argument("--part", default="",
                   help="i/n: fetch only part i of n, for a cluster array")
    args = p.parse_args()

    cat = pl.load_catalog(args.catalog)
    infos = {k: pl.map_paths(load_dataset(k, "daily"), cat["path_map"])
             for k in dataset_keys()}
    if args.cache_dir:
        move_cache_dir(infos, os.path.abspath(os.path.expanduser(args.cache_dir)))
    unknown = [k for k in args.datasets if k not in infos]
    if unknown:
        sys.exit(f"{unknown} are not datasets of configuration/datasets")
    # the datasets of the cliffin cubes read the caches of other datasets
    cliff = {e.get("dataset", n) for n, e in cat["products"].items()
             if e.get("base") == "cliff"}
    datasets = args.datasets or [k for k, v in infos.items()
                                 if v.get("cache_path") and k not in cliff]
    sites, lats, lons = site_table(args, cat)
    print(f"{len(sites)} sites, datasets: {datasets}")

    for name in datasets:
        info = infos[name]
        if not info.get("cache_path"):
            print(f"{name} reads a local source and has nothing to prefetch")
            continue
        try:
            provider = importlib.import_module("extractors." + info["extractor"])
        except ImportError as e:
            if not args.check:
                raise
            print(f"{name}: extractor {info['extractor']} cannot be imported here, {e}")
            provider = None
        if args.check:
            check(name, info, sites, lats, lons, provider)
            continue
        if not hasattr(provider, "prefetch"):
            print(f"{name}: extractor {info['extractor']} has no prefetch")
            continue
        kwargs = {"workers": args.workers, "step": args.step}
        if args.part:
            if "part" not in inspect.signature(provider.prefetch).parameters:
                print(f"{name}: extractor {info['extractor']} cannot split its work "
                      "into parts, skipped")
                continue
            kwargs["part"] = args.part
        print(f"--- {name} ({info['extractor']}) -> {info['cache_path']}", flush=True)
        provider.prefetch(sites, lats, lons, info, **kwargs)


if __name__ == '__main__':
    main()
