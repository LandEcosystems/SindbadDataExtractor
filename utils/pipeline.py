#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The pipeline catalog, configuration/pipeline.yaml. It says where the registry, the
store and the cubes live, which python runs each environment, which products the
store holds, which cubes are assembled from them, and in its stores section what a
run does with the sites each product already holds. extract_product.py and the
Snakefile read it through load_catalog. A copy of the catalog may also be json.

A product is one dataset of configuration/datasets extracted per site, with its
mode, the registry flag of its sites, its temporal resolutions and its environment.
The products of the FLUXCOM v0.07 releases are made from releases and
release_datasets as <prefix>.<release>, for example bgi_FLUXCOM_obs.FLUXNET2015.

A product of an eddy covariance source has the source, and the code of the source
in the sources map of the catalog fills {source} in the var_suffix of its dataset,
so that every variable name says where it comes from. check_names makes sure that
no two products give the same variable name.

path_map replaces the start of every path of the catalog and of the datasets,
for example to run on a local copy of the cluster folders:
    path_map: {/Net/Groups/BGI/work_3/sindbad/site_cubes/ancillary_data:
               ~/research/RnD/data/sindbad_ancillary_data}
"""
import contextlib
import copy
import fnmatch
import io
import json
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CATALOG = os.path.join(REPO, "configuration", "pipeline.yaml")
# The settings of the stores section of the catalog, see the comments of the file.
SETTINGS = ("skip", "update", "overwrite", "off")
# Modules that every extractor uses, part of the stage hash of the products that are
# not legacy.
SHARED_SOURCES = ["extractors/BasexTractor.py", "extractors/footprint_utils.py",
                  "utils/shared_utils.py"]


def map_paths(obj, path_map):
    """
    Copy of obj with every string that starts with a key of path_map moved, by the
    longest key that matches.
    """
    if isinstance(obj, dict):
        return {k: map_paths(v, path_map) for k, v in obj.items()}
    if isinstance(obj, list):
        return [map_paths(v, path_map) for v in obj]
    if isinstance(obj, str):
        for old in sorted(path_map, key=len, reverse=True):
            if obj.startswith(old):
                return os.path.expanduser(path_map[old]) + obj[len(old):]
    return obj


def release_products(cat):
    """
    Products of the FLUXCOM v0.07 releases, frozen once from the site cube. The
    release is the source of each, but for the CLIFF input, whose names PyCLIFF
    reads.
    """
    out = {}
    for release in cat.get("releases", []):
        for prefix, spec in cat.get("release_datasets", {}).items():
            out[f"{prefix}.{release}"] = {
                "dataset": spec.get("dataset", prefix), "mode": "legacy",
                "fluxcom": True, "FLUXNET_version": release,
                "cube": cat["fluxcom_cube"], "sites": f"in_{release}",
                "freqs": spec["freqs"], "base": spec.get("base", ""), "env": "main"}
            if spec.get("base") != "cliff":
                out[f"{prefix}.{release}"]["source"] = release
    return out


def pycliff_sources(cat):
    """
    Eddy covariance sources that CLIFF gap fills, with their registry flag and the
    pattern of their hourly CLIFF input files. A FLUXCOM v0.07 release reads its
    cliffin cube; other sources are given in the pycliff block of the catalog.
    """
    sources = {r: {"flag": f"in_{r}", "site_input": os.path.join(
        cat["cubes_dir"], f"cliffin.{r}.HR", "data", "hourly", "{site}.*.hourly.nc")}
        for r in cat.get("releases", [])}
    sources.update(cat.get("pycliff", {}).get("sources", {}))
    return sources


def pycliff_products(cat):
    """
    Products <dataset>.<source> that run CLIFF per site for every dataset of the
    pycliff block, one per forcing, and every source. freqs of the block limits a
    dataset to some frequencies, as a forcing on 6 hour steps to daily.
    """
    pc = cat.get("pycliff")
    if not pc:
        return {}
    freqs = pc.get("freqs", {})
    return {f"{d}.{s}": {
        "dataset": d, "mode": "pycliff", "sites": src["flag"], "source": s,
        "freqs": freqs.get(d, ["daily", "hourly"]), "env": "main",
        "dataset_overrides": {"fn": s, "site_input": src["site_input"],
                              "sites_csv": cat["registry"]}}
        for d in pc.get("datasets", []) for s, src in pycliff_sources(cat).items()}


def load_catalog(path=CATALOG, path_map=None):
    """
    The catalog with the products of the releases and of PyCLIFF added and its paths
    moved by path_map.
    """
    import yaml
    with open(path) as f:
        cat = yaml.safe_load(f)
    cat["path_map"] = {**cat.get("path_map", {}), **(path_map or {})}
    cat["products"] = {**release_products(cat), **pycliff_products(cat),
                       **cat.get("products", {})}
    return map_paths(cat, cat["path_map"])


def product(cat, name):
    """
    Catalog entry of a product, with its dataset and the code of its source filled
    in. The code is part of the entry, and so of the stage hash, so that a new code
    extracts the product again.
    """
    if name not in cat["products"]:
        raise KeyError(f"{name} is not a product of the catalog")
    entry = copy.deepcopy(cat["products"][name])
    entry.setdefault("dataset", name)
    if "source" in entry:
        codes = cat.get("sources") or {}
        if entry["source"] not in codes:
            raise KeyError(f"source {entry['source']} of {name} has no code in sources "
                           f"of the catalog")
        entry["source_code"] = codes[entry["source"]]
    return entry


def source_codes(cat, names):
    """Dataset to the code of its source, for the products names that have one."""
    out = {}
    for name in names:
        entry = product(cat, name)
        if "source_code" in entry:
            out[entry["dataset"]] = entry["source_code"]
    return out


def variable_names(cat, name, freq):
    """The names of the variables that product name writes at freq."""
    from utils.setup_config import get_variable_info, fill_source
    entry = product(cat, name)
    dataset = entry["dataset"]
    config = {"sel_datasets": [dataset], "temporal_resolution": freq,
              "dataset": {dataset: dataset_info(cat, entry, freq)}}
    fill_source(config, source_codes(cat, [name]))
    with contextlib.redirect_stdout(io.StringIO()):
        variables, _ = get_variable_info(config)
    return list(variables)


def check_names(cat):
    """
    Every variable name given by one product only, at each frequency. The CLIFF
    inputs are left out, since PyCLIFF reads them by their names and they are in no
    cube of SINDBAD. Raises ValueError with the names that two products share.
    """
    problems = []
    for freq in ("daily", "hourly"):
        owner = {}
        for name, spec in cat["products"].items():
            if freq not in spec["freqs"] or spec.get("base") == "cliff":
                continue
            for var in variable_names(cat, name, freq):
                if var in owner:
                    problems.append(f"{freq} {var}: {owner[var]} and {name}")
                else:
                    owner[var] = name
    if problems:
        raise ValueError("variable names given by two products:\n  " +
                         "\n  ".join(problems))


def run_settings(cat, base):
    """
    The settings of a run whose base is base, the block of that name of settings in
    the catalog over its default block. The base of a product or cube is its
    frequency unless it sets base.
    """
    from utils.setup_config import deep_update
    settings = cat.get("settings", {})
    return deep_update(settings.get("default") or {}, settings.get(base) or {})


def product_dir(cat, name, freq):
    return os.path.join(cat["store"], name, freq)


def dataset_files(entry):
    """
    The files that make the dataset of a product: its file in configuration/datasets,
    the files it extends and the defaults.
    """
    from utils.setup_config import DATASETS, dataset_files as files
    return files(entry["dataset"]) + [os.path.join(DATASETS, "_defaults.yaml")]


def dataset_info(cat, entry, freq):
    """The dataset of a product at freq, as it is read, with the path_map applied."""
    from utils.setup_config import load_dataset
    return map_paths(load_dataset(entry["dataset"], freq), cat["path_map"])


def extractor_files(extractor):
    """Repository paths of an extractor and of the modules every extractor uses."""
    return [f"extractors/{extractor}.py"] + SHARED_SOURCES


def code_files(cat, entry, freq):
    """Extractor modules a product runs, the code part of its stage hash."""
    extractor = dataset_info(cat, entry, freq)["extractor"]
    return [os.path.join(REPO, p) for p in extractor_files(extractor)]


def load_stores(cat):
    """
    The stores section of the catalog, checked against its products: every key of
    products must name a product or be a pattern that matches one, and every
    setting must be one of SETTINGS.
    """
    stores = dict(cat.get("stores") or {})
    stores.setdefault("default", "update")
    stores.setdefault("retry_status", ["error", "stale", "none"])
    stores["products"] = stores.get("products") or {}
    stores = _off(stores)
    problems = []
    if stores["default"] not in SETTINGS:
        problems.append(f"default: {stores['default']}")
    names = list(cat["products"])
    for key, val in stores["products"].items():
        if key not in names and not fnmatch.filter(names, key):
            problems.append(f"{key}: no product of the catalog")
        problems += [f"{key}: {p}" for p in _check_setting(val)]
    if problems:
        raise ValueError("stores of the catalog:\n  " + "\n  ".join(problems))
    return stores


def _off(val):
    """YAML reads an unquoted off as false, which here means the setting off."""
    if val is False:
        return "off"
    if isinstance(val, dict):
        return {k: _off(v) for k, v in val.items()}
    return val


def _check_setting(val, top=True):
    if isinstance(val, str):
        return [] if val in SETTINGS else [f"setting {val} is not one of {SETTINGS}"]
    if not isinstance(val, dict):
        return [f"{val} is neither a setting nor a mapping"]
    keys = {"setting", "sites", "retry_status"} | ({"daily", "hourly"} if top else set())
    out = [f"unknown key {k}" for k in val if k not in keys]
    if "setting" in val:
        out += _check_setting(val["setting"], False)
    for freq in ("daily", "hourly"):
        if top and freq in val:
            out += _check_setting(val[freq], False)
    for site, v in (val.get("sites") or {}).items():
        out += [f"site {site}: {p}" for p in _check_setting(v, False)]
    return out


def store_setting(stores, name, freq):
    """
    The setting of product name at freq, its settings per site and its retry
    statuses: the default, then every entry whose key is name or a pattern that
    matches it, in file order, so that a later entry applies over an earlier one.
    """
    out = {"setting": stores["default"], "sites": {},
           "retry_status": list(stores["retry_status"])}

    def apply(val):
        if isinstance(val, str):
            out["setting"] = val
            return
        if "setting" in val:
            out["setting"] = val["setting"]
        if "retry_status" in val:
            out["retry_status"] = list(val["retry_status"])
        out["sites"].update(val.get("sites") or {})

    products = stores["products"]
    for key in [k for k in products if fnmatch.fnmatchcase(name, k)]:
        val = products[key]
        apply(val)
        if isinstance(val, dict) and freq in val:
            apply(val[freq])
    return out


TAG = {"daily": "DD", "hourly": "HR"}


def cube_products(cat, cube, collection, freq):
    """
    Store products that a cube reads for one collection at freq, in its order: its
    products with each group replaced by its products and {collection} by the
    collection, without those that are not extracted at freq.
    """
    out = []
    for item in cube["products"]:
        for name in cat.get("groups", {}).get(item, [item]):
            name = name.format(collection=collection)
            if name not in cat["products"]:
                raise KeyError(f"{name} of a {cube['run']} cube is not a product")
            if freq in cat["products"][name]["freqs"]:
                out.append(name)
    return out


def cube_config(cat, cube, collection, freq):
    """
    Settings of the cube of a collection at freq, as run_extraction.py takes them:
    the settings of its base with its own over them, its datasets in sel_datasets,
    the store products they are read from and the registry flag of its sites.
    """
    from utils.setup_config import deep_update
    config = deep_update(run_settings(cat, cube.get("base") or freq),
                         cube.get("settings") or {})
    products, datasets = {}, []
    for name in cube_products(cat, cube, collection, freq):
        dataset = product(cat, name)["dataset"]
        if dataset in datasets:
            raise ValueError(f"the {cube['run']} cube of {collection} reads dataset "
                             f"{dataset} from two products")
        datasets.append(dataset)
        if name != dataset:
            products[dataset] = name
    config.update({
        "FLUXNET_version": collection, "temporal_resolution": freq,
        "sel_datasets": datasets,
        "source_codes": source_codes(cat, cube_products(cat, cube, collection, freq)),
        "registry": {"path": cat["registry"],
                     "flag": cube["flag"].format(collection=collection)},
        "store": {"path": cat["store"], "products": products}})
    return config


def cube_job(cat, job):
    """Run, collection, freq and cube spec of the cube <run>.<collection>.<DD|HR>."""
    for run, coll, freq, cube in cube_jobs(cat):
        if f"{run}.{coll}.{TAG[freq]}" == job:
            return run, coll, freq, cube
    raise KeyError(f"{job} is not a cube of the catalog")


def cube_jobs(cat):
    """
    Run, collection, freq and cube spec of every cube to assemble, whose folder is
    <run>.<collection>.<DD|HR>. collections "releases" stands for all FLUXCOM v0.07
    releases.
    """
    jobs = []
    for cube in cat.get("cubes", []):
        collections = cube["collections"]
        if collections == "releases":
            collections = cat["releases"]
        for collection in collections:
            for freq in cube["freqs"]:
                jobs.append((cube["run"], collection, freq, cube))
    return jobs
