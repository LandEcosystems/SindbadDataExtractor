#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 16 18:57:14 2021

@author: sujan

Assemble one cube of the catalog configuration/pipeline.yaml from the store: for
each site of the cube, read its products from the store and write the site file of
the cube to <cubes_dir>/<run>.<collection>.<DD|HR>/data.

usage:
    python run_extraction.py <run>.<collection>.<DD|HR> [site,...] [--catalog file]

The cube is an entry of cubes of the catalog, for one of its collections and
frequencies, as ./pipeline_check.sh cubes lists them. The sites are those of its
registry flag, or the given ones.
"""
from multiprocessing import set_start_method, Pool
# set_start_method("spawn")
from multiprocessing import get_context


import sys
import os
import utils.shared_utils as shut
import utils.setup_config as set_conf
# At module level, so that pool workers started by spawn also have it.
from utils.workflow_extraction import compile_site_data
sys.path.append(os.getcwd())

def get_site_list(cubepath, version, use_site_list_from_file=False):
    import numpy as np
    site_list_path = os.path.join(exp_config['output_dir_path']['info_config'], f"site_list_{version}.csv")
    print(site_list_path)
    if os.path.exists(site_list_path) and use_site_list_from_file:
        site_list = [site.strip() for site in open(site_list_path).readlines()]
    elif exp_config.get("registry"):
        import utils.sites as sites
        reg = sites.load_registry(exp_config["registry"]["path"])
        site_list = sites.sites_with(exp_config["registry"].get("flag", "all"), reg)
        np.savetxt(site_list_path, site_list, delimiter=",", fmt="%s")
    else:
        import fluxcom.providers as prov
        ep = prov.EddyProvider(version=version, cubepath=cubepath)
        site_list = sorted(ep.sites)
        np.savetxt(site_list_path, site_list, delimiter=",", fmt="%s")
    return site_list

class DataCompiler:    
    def __init__(self, exp_settings=None):
        self.exp_settings = exp_settings
    def process(self, site):
        site_info = compile_site_data(site, self.exp_settings)
        settings = self.exp_settings
        if isinstance(site_info, dict):
            shut.save_json(os.path.join(settings['output_dir_path']['site_info'], f'{site}_info_{settings["FLUXNET_version"]}.json'), site_info)
        return 'done'


if __name__ == '__main__':
    import argparse
    import utils.pipeline as pl
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("job", help="the cube <run>.<collection>.<DD|HR>, such as "
                               "sindbad.Shuttle.DD")
    p.add_argument("sites", nargs="?", default="",
                   help="comma separated sites, instead of all of the cube")
    p.add_argument("--catalog", default=pl.CATALOG)
    args = p.parse_args()
    cat = pl.load_catalog(args.catalog)
    run_name, fn_version, tm_scale, cube = pl.cube_job(cat, args.job)

    exp_config = set_conf.get_exp_configuration(
        pl.cube_config(cat, cube, fn_version, tm_scale), fn_version=fn_version,
        temporal_resolution=tm_scale, output_dir_path=cat["cubes_dir"],
        run_name=run_name)
    exp_config["fluxcom_cube_path"] = cat["fluxcom_cube"]
    sites_override = [s.strip() for s in args.sites.split(",") if s.strip()]
    if sites_override:
        exp_config["sites_toRun"] = sites_override

    # the sites of the registry flag of the cube, or those of sites_toRun among them
    sites_in_version = get_site_list(exp_config["fluxcom_cube_path"],
                                     exp_config["FLUXNET_version"])
    if exp_config["sites_toRun"] != ['all']:
        list_sites = exp_config["sites_toRun"]
        sites = [site for site in sites_in_version if site in list_sites]
    else:
        sites = sites_in_version
        list_sites = sites_in_version
    if len(sites) == 0:
        print(f'No sites out of {list_sites} to process for {args.job}, which has '
              f'{sites_in_version}.')
        sys.exit(0)
    if len(sites) < len(list_sites):
        print(f'Only {len(sites)} out of {len(list_sites)} sites to process for '
              f'{args.job}. Skipping the sites not in the list: '
              f'{[site for site in list_sites if site not in sites]}.')
    print(f'{exp_config["FLUXNET_version"]}: {sites}')

    exp_settings = {'exp_settings': exp_config}
    data_process_run = DataCompiler(**exp_settings)
    if exp_config["njobs_parallel"] > 1:
        p = Pool(exp_config['njobs_parallel'], maxtasksperchild=1)
        site_info_dict = p.map(data_process_run.process, sites)
        p.close()
        p.join()
    else:
        site_info_dict = {}
        for site in sites:
            print(f'Processing site: {site} of {args.job}')
            site_info_dict[site] = compile_site_data(site, **exp_settings)
    print('The extraction is complete. Back to run_extract.py.')
    print('----------------------------\n'
          'End of model data processing\n'
          '----------------------------')
