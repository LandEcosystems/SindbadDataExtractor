# Snakefile of SindbadDataExtractor: the site registry, the product store and the
# cubes, as described in configuration/pipeline.yaml and utils/pipeline.py.
#
#   snakemake -n                          list what is missing or stale
#   snakemake --cores 20                  run on this node
#   snakemake --profile profiles/slurm    run through SLURM
#   snakemake store                       extract every product, no cubes
#   snakemake --config catalog=<file>     use another catalog, such as a copy with a
#                                         path_map for a local run
#   ./run_workflow.sh 50                  through SLURM with half of the cpus
#
# Extract and assemble jobs ask for their threads as the resource cpus, so
# --resources cpus=N keeps the running jobs within N cpus together. cpus of the
# config, or SINDBAD_MAX_CPUS, also caps the threads of a single job at N.
#
# Done once by hand, outside the workflow, and only read here:
#   prefetch.py, which fills the caches of the prefetch products, the ERA5 forcing
#     of CLIFF among them. Adding registry sites needs prefetch.py again for the new
#     sites.
#   the read-only copy of the LaThuile2007 files, with its SOURCE.md.
#
# CLIFF runs inside the workflow: the product <dataset>.<source> of the pycliff block
# of the catalog runs PyCLIFF per site on the hourly CLIFF input of the source, so
# its extract job waits for the cliffin cube of the source and for the forcing.
#
# The datasets are the files of configuration/datasets, and the cubes are the
# entries of cubes in the catalog. The entry of a cube is a parameter of its job, so
# editing it reruns that job.
#
# What an extract job does with the sites it already holds is set per product,
# frequency and site in the stores section of the catalog. The setting of a product
# is a parameter of its job, so editing it reruns only that job. A product set to
# off is not extracted, and its cubes are assembled without it.
#
# Each extract job writes EXTRACTED and each assemble job assembled.txt when it ends.
# These markers, not MANIFEST.csv or the site files, are the outputs of the rules,
# since Snakemake removes the outputs of a job before running it again and the
# manifest holds the stage hashes that let a job skip unchanged sites.

import glob
import json
import os
import sys

sys.path.insert(0, workflow.basedir)
import utils.pipeline as pl

CATALOG = config.get("catalog", pl.CATALOG)
MAX_CPUS = int(config.get("cpus", os.environ.get("SINDBAD_MAX_CPUS", 0)))
CAT = pl.load_catalog(CATALOG)
STORES = pl.load_stores(CAT)
# No two products may give the same variable name, see sources in the catalog.
pl.check_names(CAT)
PY = CAT["envs"]
STORE, CUBES = CAT["store"], CAT["cubes_dir"]
LISTS = CAT["site_lists"]
TAG = {"daily": "DD", "hourly": "HR"}
REGISTRY_DONE = os.path.join(STORE, "_markers", "registry.done")
LTL07_SOURCE = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    CAT["ltl07"]["daily"]))), "SOURCE.md")
# Site lists of the registry: those the rules below write, and any other csv put in
# the folder by hand, which adds the eddy covariance source in_<name of the csv>.
MADE_LISTS = CAT["releases"] + ["LaThuile2007", "SAPFLUXNET"]
SITE_LISTS = MADE_LISTS + sorted(
    os.path.basename(p)[:-4] for p in glob.glob(os.path.join(LISTS, "*.csv"))
    if os.path.basename(p)[:-4] not in MADE_LISTS)
# Files edited by hand that change the registry. The PFT csv is written by it.
REGISTRY_EDITS = [CAT["consolidate"][k] for k in
                  ("fallback_pft", "pft_overrides", "coord_overrides")
                  if os.path.exists(CAT["consolidate"].get(k, ""))]
# Cube jobs by name, which is also the folder run_extraction.py writes.
JOBS = {f"{run}.{coll}.{TAG[freq]}": (run, coll, freq, cube)
        for run, coll, freq, cube in pl.cube_jobs(CAT)}
ZARRS = {f"{coll}_{freq}": job for job, (run, coll, freq, cube) in JOBS.items()
         if cube.get("zarr")}


def cap(n):
    """Threads of a job, at most MAX_CPUS when it is set."""
    return max(1, min(n, MAX_CPUS)) if MAX_CPUS else n


def extracted(product, freq):
    return os.path.join(STORE, product, freq, "EXTRACTED")


def setting(product, freq):
    """The store setting of a product at freq, a parameter of its extract job."""
    return pl.store_setting(STORES, product, freq)


def is_on(product, freq):
    return setting(product, freq)["setting"] != "off"


def caches(entry, freq):
    """
    Prefetch caches of a product from its dataset after the path_map: its own, and
    for CLIFF the forcing in pix_dir. A cache that is not there yet is left out, so
    the rest of the workflow runs; the sites of the product then fail and are tried
    again, and the job runs again once the cache is there, as its inputs change.
    """
    info = pl.dataset_info(CAT, entry, freq)
    return [info[k] for k in ("cache_path", "pix_dir")
            if info.get(k) and os.path.exists(info[k])]


def cliff_input(entry):
    """
    What the CLIFF input of a source needs: the assembled cliffin cube when the
    input is one, else the folder of the input files.
    """
    folder = os.path.dirname(entry["dataset_overrides"]["site_input"])
    job = os.path.dirname(os.path.dirname(folder))
    if os.path.dirname(job) == CUBES.rstrip("/"):
        return os.path.join(job, "assembled.txt")
    return ancient(folder)


def extract_inputs(wc):
    entry = pl.product(CAT, wc.product)
    ins = [REGISTRY_DONE]
    if entry.get("mode") != "legacy":
        ins += pl.dataset_files(entry)
        ins += pl.code_files(CAT, entry, wc.freq)
    ins += [ancient(c) for c in caches(entry, wc.freq)]
    if entry.get("mode") == "pycliff":
        ins.append(cliff_input(entry))
    if entry["dataset"].startswith("ltl07"):
        ins.append(ancient(LTL07_SOURCE))
    return ins


def cube_config(job):
    run, coll, freq, cube = JOBS[job]
    return pl.cube_config(CAT, cube, coll, freq)


def assemble_inputs(wc):
    run, coll, freq, cube = JOBS[wc.job]
    return [REGISTRY_DONE] + \
        [extracted(p, freq) for p in pl.cube_products(CAT, cube, coll, freq)
         if is_on(p, freq)]


def assemble_threads(wc):
    return cap(int(cube_config(wc.job).get("njobs_parallel", 1)))


wildcard_constraints:
    product="[^/]+",
    freq="daily|hourly",
    job="[^/]+",
    name="[^/]+",


rule all:
    input:
        [os.path.join(CUBES, f"{name}.zarr") for name in ZARRS],
        [os.path.join(CUBES, job, "assembled.txt") for job in JOBS],


rule store:
    input:
        [extracted(p, f) for p, e in CAT["products"].items() for f in e["freqs"]
         if is_on(p, f)],


rule fluxcom_inventory:
    output:
        [os.path.join(LISTS, f"{r}.csv") for r in CAT["releases"]],
        os.path.join(STORE, "_inventory", "v0.07_releases.csv"),
    log:
        os.path.join(STORE, "_logs", "fluxcom_inventory.log"),
    params:
        py=PY["main"],
    shell:
        "{params.py} {workflow.basedir}/fluxcom_inventory.py --catalog {CATALOG} "
        "> {log} 2>&1"


rule ltl07_sites:
    input:
        ancient(LTL07_SOURCE),
    output:
        os.path.join(LISTS, "LaThuile2007.csv"),
    params:
        py=PY["main"],
        src=CAT["ltl07"]["daily"],
    shell:
        "{params.py} {workflow.basedir}/extractors/sitefile_nc.py "
        "--site-list {params.src} {output}"


rule sapfluxnet_sites:
    input:
        ancient(CAT["sapfluxnet"]["zip"]),
    output:
        os.path.join(LISTS, "SAPFLUXNET.csv"),
    params:
        py=PY["main"],
    shell:
        "{params.py} {workflow.basedir}/sapfluxnet_sites.py --catalog {CATALOG} "
        "--zip {input} --out {output}"


rule registry:
    input:
        site_input=CAT["site_input"],
        lists=[os.path.join(LISTS, f"{n}.csv") for n in SITE_LISTS],
        edits=REGISTRY_EDITS,
    output:
        REGISTRY_DONE,
    log:
        os.path.join(STORE, "_logs", "registry.log"),
    params:
        py=PY["prefetch"],
        out=CAT["registry"],
        lists=lambda wc, input: " ".join(
            f"--site-list {os.path.basename(p)[:-4]}={p}" for p in input.lists),
        options=" ".join(
            [f"--shuttle --shuttle-dir {CAT['consolidate']['shuttle_dir']}"]
            + [f"--{k.replace('_', '-')} {v}" for k, v in CAT["consolidate"].items()
               if k in ("pft_csv", "fallback_pft", "pft_overrides", "countries")]
            + [f"--coord-overrides {CAT['consolidate']['coord_overrides']}"
               if os.path.exists(CAT["consolidate"].get("coord_overrides", ""))
               else ""]),
    shell:
        # The registry is kept outside the outputs, so that a failed run leaves the
        # earlier one, which the moved-sites report of the log compares with.
        "{params.py} {workflow.basedir}/consolidate_sites.py {input.site_input} "
        "{params.out} {params.options} {params.lists} > {log} 2>&1 && date > {output}"


rule extract:
    input:
        extract_inputs,
    output:
        os.path.join(STORE, "{product}", "{freq}", "EXTRACTED"),
    log:
        os.path.join(STORE, "_logs", "extract_{product}_{freq}.log"),
    threads: cap(20)
    resources:
        cpus=lambda wc, threads: threads,
    params:
        py=lambda wc: PY[pl.product(CAT, wc.product).get("env", "main")],
        # not used by the command: a changed setting reruns the job
        setting=lambda wc: json.dumps(setting(wc.product, wc.freq), sort_keys=True),
    shell:
        "{params.py} {workflow.basedir}/extract_product.py {wildcards.product} "
        "{wildcards.freq} --catalog {CATALOG} --workers {threads} > {log} 2>&1 "
        "&& date > {output}"


rule assemble:
    input:
        assemble_inputs,
    output:
        os.path.join(CUBES, "{job}", "assembled.txt"),
    log:
        os.path.join(CUBES, "_logs", "assemble_{job}.log"),
    threads: assemble_threads
    resources:
        cpus=lambda wc, threads: threads,
    params:
        py=PY["main"],
        # not used by the command: a changed entry of the cube reruns the job
        cube=lambda wc: json.dumps(cube_config(wc.job), sort_keys=True),
    shell:
        "{params.py} {workflow.basedir}/run_extraction.py {wildcards.job} "
        "--catalog {CATALOG} > {log} 2>&1 && date > {output}"


rule zarr:
    input:
        lambda wc: os.path.join(CUBES, ZARRS[wc.name], "assembled.txt"),
    output:
        directory(os.path.join(CUBES, "{name}.zarr")),
    log:
        os.path.join(CUBES, "_logs", "zarr_{name}.log"),
    params:
        py=PY["main"],
        nc_dir=lambda wc: os.path.join(CUBES, ZARRS[wc.name], "data",
                                       JOBS[ZARRS[wc.name]][2]),
        registry=CAT["registry"],
    shell:
        "{params.py} {workflow.basedir}/combine_sites_zarr.py {output} "
        "{params.nc_dir} --registry {params.registry} --overwrite > {log} 2>&1"
