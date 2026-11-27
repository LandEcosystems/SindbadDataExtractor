# CLIFF forcing against the Julia extract

Checks that the ERA5 forcing which the CLIFF gap filling of the site cubes reads is
the same as the ERA5 forcing which the MATLAB CLIFF runs of 2021 read, file by file.
This closes the extraction gap of the PyCLIFF parity check, which compared the
downscaling only, on the Julia pixel files
([PyCLIFF docs/parity_check.md](../../../PyCLIFF/docs/parity_check.md)).

## What is compared

| Side | Written by | Files |
|---|---|---|
| new | `prefetch.py` with `extractors/cliff_forcing.py`, dataset `cliff_forcing_era5`, cells picked by `closest_n_fixed` since commit `0743de0` | `/Net/Groups/BGI/work_3/sindbad/site_cubes/ancillary_data/prefetch/cliff_forcing/ERA5.e1/<var>/<site>/<var>_Z_BIG_1950_2025_pix_ALL_of_3.nc` |
| old | `extractera5_yax.jl` of March 2025, in `/Net/Groups/BGI/work_3/cliff/code/restore/code/extractera5coord/` | `/Net/Groups/BGI/work_3/cliff/data/fluxnetBGI2021.BRK15.HR/ERA5_e1_ncPix/<var>/<site>/<var>_Z_BIG_1950_2020_pix_ALL_of_3.nc`, 205 sites, and the same below `fluxnetBGI2021.LTL07.HR`, 211 sites |

- Variables: `t2m`, `q`, `tp`, `ssrd`, `ssr`, `strd`, `ws10`, `rH`, `sp`, the list
  of `cliff_forcing_era5.json`. The folders `rH_backup` and `rH_cf` of the old
  products are left out.
- Hours: those both sides hold, 1950-01-01 00:00 to 2020-12-31 23:00 UTC. The
  years 2021 to 2025 exist on the new side only.
- Source: both read `/Net/Groups/data_BGC/era5/e1/0d25_hourly`, so the values
  should be identical where the cells are.
- Not compared: `fluxnetBGI2020/ERA5_e1_ncPix`, which NCO cut and whose files hold
  no cell coordinates, and `fluxnetBGI2020/ERA5_ncPix`, which has one site.

## What it reports

One row per collection, site and variable in the csv, described in the docstring
of [compare.py](compare.py). The status is one of

| status | meaning |
|---|---|
| `identical` | same cells, same NaN, every value equal |
| `equal_f32` | same cells and NaN, largest relative difference at most 1e-6 |
| `differs` | same cells, larger differences or NaN on one side only |
| `other_cells` | the sides hold other cells, values not compared |
| `missing_new`, `missing_old`, `unreadable` | a file is missing or cannot be read |

`offset_old_deg` and `offset_new_deg` give the distance of the registry
coordinates from the first cell of each side. An `other_cells` row whose old
offset is larger than half a cell, 0.125 deg, is a site that the registry moved
since 2021, not a wrong pick. The summary at the end counts the `other_cells` rows
whose new first cell lies next to a pole: those are files of the cache from before
the fix and mean the forcing has not been rebuilt yet.

Expected after the rebuild: `identical` for every file of a site that did not move.

## Running

On the cluster, after the `cliff_forcing_era5` prefetch has been rerun with
`0743de0` or later:

```bash
cd /Net/Groups/BGI/work_3/sindbad/site_cubes/tools/SindbadDataExtractor
source slurm_scripts/env.sh
sbatch -p "$SDX_PARTITION" -o "$SDX_ROOT/output/slurm_logs/forcing_vs_julia_%j.log" \
    validation/cliff_forcing_vs_julia/run.sbatch
```

The csv goes to
`$SDX_ROOT/output/validation/cliff_forcing_vs_julia/compare_<date>.csv`, the
summary to the log. About 3,700 file pairs of 15 MB each side are read, about
0.6 s per pair on the login node, so the job takes some minutes with 8 cpus. A
quick look at a few sites runs on the login node:

```bash
$SDX_PYTHON validation/cliff_forcing_vs_julia/compare.py --sites DE-Hai,FR-Pue \
    --workers 2 --out /tmp/$USER/forcing_vs_julia.csv
```
