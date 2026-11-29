#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Site list of SAPFLUXNET, read from the zip of its release, for
consolidate_sites.py --site-list SAPFLUXNET=csv.

usage:
    python sapfluxnet_sites.py [--catalog json] [--zip zip] [--out csv]

The release is the zip of Zenodo record 3971689, version 0.1.5, the latest. The
cluster cannot download from Zenodo, which refuses its network, so the zip is
fetched elsewhere and copied to sapfluxnet.zip of the catalog, for example with

    curl -L https://zenodo.org/api/records/3971689/files/0.1.5.zip/content \
        | ssh login "cat > <sapfluxnet.zip>"

and checked against the md5 of the record, 9ad64ee8a8c0d361d6be8218656b1624.

Every dataset of the release, plant, sapwood or leaf, has a site file
<code>_site_md.csv and an environment file <code>_env_md.csv in csv/<level>/. A
site is one si_code, with the columns of the list:
    Site_ID   si_code, such as ARG_MAZ
    Lat, Lon  si_lat and si_long
    UTC       the offset of env_time_zone, such as 13UTC-03:00, P. It is left empty
              for UTC±00:00, Z, which some datasets give for their timestamps in
              UTC, such as ESP_CAN and FRA_HES_HE1_NON, so that the registry takes
              the offset of the coordinates.
    PFT       si_igbp
    levels    the levels with a dataset of the site, such as plant+sapwood
The datasets of one site agree on these in release 0.1.5. When they do not, the
first of plant, sapwood and leaf is kept and the site is reported.
"""
import argparse
import io
import os
import re
import sys
import zipfile

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import utils.pipeline as pl  # noqa: E402

LEVELS = ["plant", "sapwood", "leaf"]
MEMBER = re.compile(r"(?:^|/)csv/(plant|sapwood|leaf)/(.+)_site_md\.csv$")
OFFSET = re.compile(r"UTC([+-])(\d\d):(\d\d)")


def utc_offset(text):
    """Hours of an env_time_zone such as 13UTC-03:00, P, or None, also for UTC±00:00."""
    m = OFFSET.search(str(text))
    if not m:
        return None
    hours = int(m.group(2)) + int(m.group(3)) / 60
    return hours if m.group(1) == "+" else -hours


def read_csv(zf, name):
    with zf.open(name) as f:
        return pd.read_csv(io.TextIOWrapper(f, encoding="utf-8"),
                           keep_default_na=False).iloc[0]


def site_rows(zip_path):
    """One row per dataset of the release, with its level."""
    rows = []
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
        for name in sorted(names):
            m = MEMBER.search(name)
            if not m:
                continue
            site = read_csv(zf, name)
            env = name.replace("_site_md.csv", "_env_md.csv")
            tz = read_csv(zf, env)["env_time_zone"] if env in names else ""
            rows.append({"Site_ID": str(site["si_code"]).strip(),
                         "Lat": float(site["si_lat"]), "Lon": float(site["si_long"]),
                         "UTC": utc_offset(tz), "PFT": site["si_igbp"],
                         "level": m.group(1)})
    return pd.DataFrame(rows)


def site_list(rows):
    """One row per site, the levels joined, the first level kept."""
    rows = rows.assign(order=rows["level"].map(LEVELS.index)).sort_values(
        ["Site_ID", "order"])
    for site, g in rows.groupby("Site_ID"):
        if len(g[["Lat", "Lon", "UTC", "PFT"]].astype(str).drop_duplicates()) > 1:
            print(f"{site}: its datasets disagree, the {g['level'].iloc[0]} one is "
                  f"kept\n{g.to_string(index=False)}")
    levels = rows.groupby("Site_ID")["level"].apply(
        lambda x: "+".join(sorted(set(x), key=LEVELS.index)))
    out = rows.drop_duplicates("Site_ID")[["Site_ID", "Lat", "Lon", "UTC", "PFT"]]
    return out.assign(levels=out["Site_ID"].map(levels)).reset_index(drop=True)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--catalog", default=pl.CATALOG)
    p.add_argument("--zip", default="")
    p.add_argument("--out", default="")
    args = p.parse_args()
    cat = pl.load_catalog(args.catalog)
    zip_path = args.zip or cat["sapfluxnet"]["zip"]
    out = args.out or os.path.join(cat["site_lists"], "SAPFLUXNET.csv")
    rows = site_rows(zip_path)
    sites = site_list(rows)
    print(f"{len(rows)} datasets and {len(sites)} sites in {zip_path}: "
          + ", ".join(f"{n} {k}" for k, n in sites["levels"].value_counts().items()))
    missing = sites.loc[sites["UTC"].isna(), "Site_ID"].tolist()
    if missing:
        print(f"{len(missing)} sites without a UTC offset: " + " ".join(missing))
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    sites.to_csv(out, index=False)
    print(f"written {out}")


if __name__ == "__main__":
    main()
