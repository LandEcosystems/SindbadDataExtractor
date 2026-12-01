#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 16 18:57:14 2021

@author: @dr-ko
"""
import json
import sys
import os
import copy
import utils.shared_utils as shut

sys.path.append(os.getcwd())


def add_unc_qc_vars(var, unc_qc_var_dic_in, _unc_qc, _unc_qc_var):
    """
    Generate the variable and information for QC and RANDUNC
     - assumes FLUXNET is following $VAR_QC or $VAR_RANDUNC as associated variables
     - assumes bounds of QC to be [0,1]
     - assumes bounds and units of RANDUNC to be the same as the parent $VAR
    """
    unc_qc_var_dic = unc_qc_var_dic_in.copy()

    if _unc_qc == _unc_qc_var:
        unc_qc_var_dic["sourceVariableName"] = f'{var}_{_unc_qc}'
    else:
        unc_qc_var_dic["sourceVariableName"] = _unc_qc_var

    unc_qc_var_dic["nameShort"] = f'{var}_{_unc_qc}'
    if len(unc_qc_var_dic_in["weightVar"]) > 0:
        unc_qc_var_dic["weightVar"] = unc_qc_var_dic_in["weightVar"]

    # unc_qc_var_dic["sourceVariableName"] = f'{var}_{_unc_qc}'

    if _unc_qc == 'QC':
        unc_qc_var_dic["bounds"] = [0, 1]
        unc_qc_var_dic["source2sindbadUnit"] = 1
        unc_qc_var_dic["variableUnit"] = "adimensional"
        unc_qc_var_dic["sourceVariableUnit"] = "adimensional"
        unc_qc_var_dic["isEnergy"] = False
        unc_qc_var_dic["isCarbon"] = False
        unc_qc_var_dic["isWater"] = False
        unc_qc_var_dic[
            "nameLong"] = "quality flag for " + unc_qc_var_dic_in["nameLong"]
    else:
        unc_qc_var_dic[
            "nameLong"] = "random uncertainty for " + unc_qc_var_dic_in[
                "nameLong"]

    # remove the unnecessary fields in the variable info for QC and RANDUNC
    # for unwant in ['QC', 'RANDUNC']:
    #     unc_qc_var_dic.pop(unwant)
    return unc_qc_var_dic


def get_cliff_dirname(fnversion, temp_reso):
    """
    Get the folder structure of cliff input and output based on a simple convention
    """
    if fnversion == 'FLUXNET2015':
        opath = 'FLUXNET2015'
    elif fnversion == 'LaThuile':
        opath = 'LaThuile'
    else:
        opath = fnversion
    opath = fnversion

    if temp_reso == 'daily':
        otime = 'DD'
    else:
        otime = 'HR'
    return f'{opath}.{otime}'


def setup_out_dir(exp_config):
    """
    setup and create the output fields and directories
    """
    out_main_dir = exp_config['output_dir_path']
    run_name = exp_config['run_name']
    out_sub_path = f"{run_name}.{get_cliff_dirname(exp_config['FLUXNET_version'], exp_config['temporal_resolution'])}"

    exp_config['output_dir_path'] = {}
    exp_config['output_dir_path']['main'] = os.path.join(out_main_dir, out_sub_path)
    opath = out_sub_path.split('.')[-2]
    otime = out_sub_path.split('.')[-1]
    exp_config['output_dir_path']['nc_file'] = os.path.join(
        exp_config['output_dir_path']['main'], 'data')
    os.makedirs(exp_config['output_dir_path']['nc_file'], exist_ok=True)
    # figures
    if exp_config['diagnostic_plots']:
        exp_config['output_dir_path']['figs'] = os.path.join(
            exp_config['output_dir_path']['main'], 'figs_diagno')
        os.makedirs(exp_config['output_dir_path']['figs'], exist_ok=True)
    # configuration output
    exp_config['output_dir_path']['expName'] = f'{run_name}.{opath}.{otime}'
    exp_config['output_dir_path']['info_config'] = os.path.join(
        exp_config['output_dir_path']['main'], 'config_info')
    exp_config['output_dir_path']['site_info'] = os.path.join(
        exp_config['output_dir_path']['main'], 'config_info','site_info')
    exp_config['output_dir_path']['log'] = os.path.join(exp_config['output_dir_path']['main'],
                                                'logs')
    os.makedirs(exp_config['output_dir_path']['log'], exist_ok=True)
    os.makedirs(exp_config['output_dir_path']['info_config'], exist_ok=True)
    os.makedirs(exp_config['output_dir_path']['site_info'], exist_ok=True)
    return exp_config


def merge_var_info(base_info, sel_var_info):
    """
    merge the base_info in each extractor with the corresponding changes from each variable within the extractor's json. 
    - The values in the base_info are default, and these are changed if they exist for each variable. 
    - This avoids repeating the blocks of same information for each variable in the json
    """
    out_info = {}
    for b_field in list(base_info.keys()):
        out_info[b_field] = base_info[b_field]
        if b_field in sel_var_info:
            out_info[b_field] = sel_var_info[b_field]
    return out_info


def get_selected_list(sel, full):
    """
    Get the list of selected variables or datasets
    - assumes fieldnames of the dictionary as the potential
    - returns a subset if the sel_datasets, or sel_variables in exp[json] provides a list
    - if a string is provided:
        - returns full list if it finds all
        - remove the variables if except is provided eg. 
        - e.g., 'all except var1 var2' returns the full list minus var1, var2
    """
    olist = full
    if isinstance(sel, list):
        for _sel in sel:
            if _sel.strip() == '':
                sel.remove(_sel)
        if "all" in sel:
            return olist
        else:
            return sel
    else:
        if sel == "all":
            return olist
        else:
            sel_list = [x.strip() for x in sel.strip().split(" ")]
            if "except" in sel_list:
                remove_list = [
                    x.strip()
                    for x in sel.split("except")[-1].strip().split(" ")
                ]
                unknown = [x for x in remove_list if x and x not in olist]
                if unknown:
                    print(f"Warning: {unknown} after except in '{sel}' are not in "
                          f"{olist} and are ignored.")
                # Keep the order of the full list, so that runs are reproducible.
                return [x for x in olist if x not in remove_list]
            elif "all" in sel_list:
                return olist
            else:
                return sel_list


def add_suffix(var_base, suffix):
    """
    Variable name with the suffix of its extractor. The suffix goes before _merged
    in the names of merged variables, so treeFrac_merged of the cgls extractor is
    treeFrac_cgls_merged, and at the end of every other name.
    """
    if len(suffix) > 0 and "_merged" in var_base:
        head, tail = var_base.split("_merged", 1)
        return head + suffix + "_merged" + tail
    return var_base + suffix


def add_suffix_to_sel_variables(var_list, suffix):
    "adds the suffix to the variables that is provided as var_suffix in the json for each extractor"
    return [add_suffix(_l, suffix) for _l in var_list]


def fill_source(config, codes):
    """
    var_suffix of each dataset of codes with {source} replaced by its code, the code
    of the eddy covariance source of its product. A selected dataset that still has
    {source} has no source and is an error.
    """
    for dataset, code in (codes or {}).items():
        info = config["dataset"][dataset]
        info["var_suffix"] = info["var_suffix"].format(source=code)
    missing = [d for d in config["sel_datasets"]
               if "{source}" in config["dataset"][d]["var_suffix"]]
    if missing:
        raise ValueError(f"datasets {missing} have {{source}} in var_suffix, but their "
                         f"product has no source in the catalog")
    return config


def get_variable_info(_config):
    _config_out = _config.copy()
    variables_all = {}
    for data_key in _config["sel_datasets"]:
        data_info = _config['dataset'][data_key]
        variables = {}
        var_sfx = data_info["var_suffix"].strip()
        if len(var_sfx) > 0:
            var_sfx = "_" + var_sfx
        var_info = data_info["variables"]
        sel_vars = get_selected_list(data_info["sel_variables"],
                                     list(data_info["variables"].keys()))
        data_info['sel_variables'] = sel_vars
        for var_base in data_info["sel_variables"]:
            var = add_suffix(var_base, var_sfx)
            merged_var_info = merge_var_info(data_info["base_info"],
                                             var_info[var_base])
            variables[var] = merged_var_info.copy()

            variables[var]["nameLong"] = var_info[var_base]["nameLong"]
            # if _config["temporal_resolution"] == "daily":
            #     variables[var]["nameLong"] = var_info[var_base]["nameLong"]
            # else:
            #     variables[var]["nameLong"] = var_info[var_base]["nameLong"]

            unc_qc = ['RANDUNC', 'QC']
            for _unc_qc in unc_qc:
                if len(variables[var][_unc_qc].strip()) > 0:
                    unc_qc_var = variables[var][_unc_qc]
                    var_field_name = var_base + "_" + _unc_qc + var_sfx  #TA_QC
                    variables[var_field_name] = add_unc_qc_vars(
                        var_base, merged_var_info.copy(), _unc_qc, unc_qc_var)
                    variables[var][_unc_qc] = variables[var_field_name][
                        "sourceVariableName"]
            if _config["temporal_resolution"] == "daily":
                field_daystats = {
                    "DayMin": "daily minimum",
                    "DayMax": "daily maximum",
                    "DayTime": "daytime mean",
                    "DaySum": "daily sum",
                    "wDayMean": "weighted daily mean"
                }
                for fi_da, fi_prx in field_daystats.items():
                    if fi_da in var_info[var_base] and var_info[var_base][
                            fi_da]:
                        var_field_name = var_base + "_" + fi_da + var_sfx
                        variables[var_field_name] = merged_var_info.copy()
                        if fi_da == "wDayMean":
                            if len(variables[var_field_name]
                                   ["weightVar"]) == 0:
                                variables[var_field_name][
                                    "weightVar"] = var_base + "_QC"
                            variables[var_field_name][
                                "nameLong"] = f'{fi_prx} {var_info[var_base]["nameLong"]} [using {variables[var_field_name]["weightVar"]}]'
                        else:
                            variables[var_field_name][
                                "nameLong"] = f'{fi_prx} {var_info[var_base]["nameLong"]}'

                        for _unc_qc in unc_qc:
                            if len(variables[var][_unc_qc].strip()) > 0:
                                unc_qc_var = variables[var][_unc_qc]
                                var_field_name_qc = var_base + "_" + _unc_qc + "_" + fi_da + var_sfx
                                variables[var_field_name_qc] = add_unc_qc_vars(
                                    var_base, variables[var_field_name],
                                    _unc_qc, unc_qc_var)
                                variables[var_field_name][_unc_qc] = variables[
                                    var_field_name_qc]["sourceVariableName"]

            variables_all.update(variables)
        data_info["sel_variables"] = add_suffix_to_sel_variables(
            sel_vars, var_sfx)

        for var, var_det in variables.items():
            for unwant in "wDayMean DayMin DayMax DaySum DayTime".split():
                if unwant in var_det:
                    variables[var].pop(unwant)
        _config_out['dataset'][data_key].pop('base_info')
        _config_out["dataset"][data_key]['variables'] = variables
    return variables_all, _config_out


def check_units_consistency(full_info):
    with open(
            os.path.join(full_info['output_dir_path']['info_config'],
                         'units_check.log'), 'w') as unf:
        for name in full_info['sel_datasets']:
            dataset = full_info['dataset'][name]

            unf.write(
                f'dataset: {name} | variables: {dataset["sel_variables"]}\n')

            print(f'dataset: {name} | variables: {dataset["sel_variables"]}')
            for var in list(dataset['variables'].keys()):
                # for var in dataset['sel_variables']:
                # print(var, dataset['variables'])
                info = dataset['variables'][var]
                src_unit = info["sourceVariableUnit"]
                tar_unit = info["variableUnit"]
                unit_scalar = info["source2sindbadUnit"]
                skip_check_unit = info["skipUnitcheck"]
                if skip_check_unit == False:
                    unf.write(
                        f"[UNIT-CHECK]{name}::{var}::src_unit: {src_unit}, tar_unit: {tar_unit}, unit_scalar: {unit_scalar}\n"
                    )
                    print(
                        f"[UNIT-CHECK]{name}::{var}::src_unit: {src_unit}, tar_unit: {tar_unit}, unit_scalar: {unit_scalar}"
                    )
                    if src_unit != tar_unit:
                        if float(unit_scalar) == 1:
                            sys.exit(
                                f'dataset: {name}: {var} unit is {src_unit} in source [sourceVariableUnit] and {tar_unit} in target [variableUnit], but the unit scalar [source2sindbadUnit] is {unit_scalar}. Fix inconsistency by setting the units and coversion correctly or using skipUnitcheck: true'
                            )
                else:
                    unf.write(
                        f"[UNIT-SKIP]:{name}::{var}::src_unit: {src_unit}, tar_unit: {tar_unit}, unit_scalar: {unit_scalar}\n"
                    )
                    print(
                        f"[UNIT-SKIP]:{name}::{var}::src_unit: {src_unit}, tar_unit: {tar_unit}, unit_scalar: {unit_scalar}"
                    )
            print('-' * 150)
            unf.write('-' * 150 + '\n')
    return


def check_duplicates_in_list(listOfElems):
    ''' Check if given list contains any duplicates '''
    if len(listOfElems) == len(set(listOfElems)):
        return False
    else:
        return True


def check_duplicate_variables(full_info):
    for name in full_info['sel_datasets']:
        dataset = full_info['dataset'][name]
        if check_duplicates_in_list(list(dataset['variables'].keys())):
            sys.exit(
                f"dataset: {name}: {dataset} has duplicates in the list of target variables (keys). Cannot continue: \n {sorted(list(dataset['variables'].keys()))}"
            )
    return


def check_duplicate_datasets(sel_dataset, check_info="datasets"):
    if check_duplicates_in_list(sel_dataset):
        sys.exit(
            f"Selected {check_info} in exp_config are duplicates. '{check_info}' list and keys of {check_info} need to be unique. Cannot continue: \n {sorted(sel_dataset)}"
        )
    else:
        print(f"No duplicates found in selected {check_info}: \n {sel_dataset}")
    return

def get_gapfill_settings(_config):
    '''
    check the gap filling settings
    '''
    _config['sel_gapfills'] = get_selected_list(
        _config['sel_gapfills'], list(_config['gap_fill'].keys()))
    if check_duplicates_in_list(_config['sel_gapfills']):
        sys.exit(
            f"Selected gap_fills in exp_config are duplicates. 'sel_gapfills' list and keys of gap_fill need to be unique. Cannot continue: \n {sorted(_config['sel_gapfills'])}"
        )

    sgf=_config['sel_gapfills']

    if len(sgf) == 0:
        _config['do_gap_fill'] = False
    if len(sgf) == 1 and (sgf[0].lower().strip() in ['none', 'no', 'nothing', '']):
        _config['do_gap_fill'] = False
    else:
        _config['do_gap_fill'] = True
    
    if _config['do_gap_fill']:
        for gfik in sgf:
            gfiv = _config['gap_fill'][gfik]
            check_fields = ['source', 'target']
            for _cf in check_fields:
                if gfiv[_cf] not in _config['sel_datasets']:
                    sys.exit(
                    f"Cannot do gap filling for {gfik}: {_cf} is set as {gfiv[_cf]}. But, {gfiv[_cf]} is not in selected datasets. \n {_config['sel_datasets']} \n Change sel_datasets or gap filling {_cf} or set sel_gapfills to any of [{' | '.join(['none', 'no', 'nothing'])}].")

    return _config

def deep_update(base, over):
    """
    Copy of the dict base with the values of over, merging nested dicts and replacing
    every other value.
    """
    out = copy.deepcopy(base)
    for k, v in over.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_update(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def fill_version(block, version):
    """Copy of a config block with {FLUXNET_version} in its strings replaced."""
    if isinstance(block, dict):
        return {k: fill_version(v, version) for k, v in block.items()}
    if isinstance(block, list):
        return [fill_version(v, version) for v in block]
    if isinstance(block, str):
        return block.replace("{FLUXNET_version}", version)
    return block


REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# one file per dataset key, see the comments of _defaults.yaml there
DATASETS = os.path.join(REPO, "configuration", "datasets")
FREQS = ("daily", "hourly")


def dataset_keys(datasets_dir=DATASETS):
    """The dataset keys, the names of the files of datasets_dir."""
    return sorted(f[:-5] for f in os.listdir(datasets_dir)
                  if f.endswith(".yaml") and not f.startswith("_"))


def _read_yaml(path):
    import yaml
    with open(path) as f:
        return yaml.safe_load(f) or {}


def dataset_files(key, datasets_dir=DATASETS):
    """The file of the dataset key and the files it extends, in that order."""
    path = os.path.join(datasets_dir, f"{key}.yaml")
    if not os.path.exists(path):
        raise KeyError(f"no dataset {key}: {path} does not exist")
    parent = _read_yaml(path).get("extends")
    return [path] + (dataset_files(parent, datasets_dir) if parent else [])


def _at_freq(info, freq):
    """info with its daily: or hourly: blocks resolved for freq."""
    info = copy.deepcopy(info)
    blocks = {f: info.pop(f) for f in FREQS if f in info}
    info = deep_update(info, blocks.get(freq) or {})
    if not isinstance(info.get("variables"), dict):
        return info
    variables = {}
    for name, var in info["variables"].items():
        var = dict(var)
        freqs = var.pop("freqs", None)
        own = {f: var.pop(f) for f in FREQS if f in var}
        if freqs is not None and freq not in freqs:
            continue
        variables[name] = deep_update(var, own.get(freq) or {})
    info["variables"] = variables
    return info


def _resolve(key, freq, datasets_dir):
    info = _read_yaml(os.path.join(datasets_dir, f"{key}.yaml"))
    parent = info.pop("extends", None)
    info = _at_freq(info, freq)
    if parent:
        info = deep_update(_resolve(parent, freq, datasets_dir), info)
    return info


def load_dataset(key, freq, datasets_dir=DATASETS):
    """
    The dataset key at freq, daily or hourly, as its json was before the datasets
    were combined: the file of key over the file it extends, with the blocks of
    freq applied and the defaults of _defaults.yaml filled into base_info.
    """
    if not os.path.exists(os.path.join(datasets_dir, f"{key}.yaml")):
        raise KeyError(f"no dataset {key} in {datasets_dir}")
    info = _resolve(key, freq, datasets_dir)
    if "base_info" in info:
        defaults = _read_yaml(os.path.join(datasets_dir, "_defaults.yaml"))
        info["base_info"] = {**defaults.get("base_info", {}), **info["base_info"]}
    return info


def get_inp_config(exp_config_path):
    """
    The settings of a run in the yaml or json file exp_config_path. A file with an
    extends key holds only the changes to the file it names, relative to its own
    folder.
    """
    exp_config = _read_yaml(exp_config_path)
    if "extends" in exp_config:
        base_path = exp_config.pop("extends")
        if not os.path.isabs(base_path):
            here = os.path.dirname(os.path.abspath(exp_config_path))
            base_path = os.path.join(here, base_path)
        exp_config = deep_update(get_inp_config(base_path), exp_config)
    return exp_config


def get_exp_configuration(exp_config,
                          fn_version=None,
                          temporal_resolution=None,
                          output_dir_path=None,
                          run_name="fluxnetBGI",
                          overrides=None,
                          datasets_dir=DATASETS):
    """
    The full configuration of a run from the settings exp_config, a dict such as
    utils/pipeline.py run_settings gives or the path of a json or yaml file of them.
    overrides replaces keys of the settings, such as sel_datasets for extracting one
    dataset. {FLUXNET_version} in the registry and store blocks is set to the version
    of the run. Every dataset of datasets_dir is read at the resolution of the run,
    and the selected ones are expanded into their variables.
    """
    # get input configuration
    print(fn_version, temporal_resolution, output_dir_path)
    if isinstance(exp_config, dict):
        exp_config_r = copy.deepcopy(exp_config)
    else:
        exp_config_r = get_inp_config(exp_config)
    if overrides:
        exp_config_r = deep_update(exp_config_r, overrides)

    # replace version and time scale configs if passed
    if fn_version is not None:
        exp_config_r["FLUXNET_version"] = fn_version
    if temporal_resolution is not None:
        exp_config_r["temporal_resolution"] = temporal_resolution
    if output_dir_path is not None:
        exp_config_r["output_dir_path"] = output_dir_path
    exp_config_r["run_name"] = run_name
    for key in ("registry", "store"):
        if key in exp_config_r:
            exp_config_r[key] = fill_version(exp_config_r[key],
                                             exp_config_r["FLUXNET_version"])
    print(exp_config_r["FLUXNET_version"], exp_config_r["temporal_resolution"], exp_config_r["output_dir_path"])
    exp_config = copy.deepcopy(exp_config_r)

    # setup directory
    exp_config = setup_out_dir(exp_config)
    keys = dataset_keys(datasets_dir)
    exp_config['dataset'] = {k: load_dataset(k, exp_config['temporal_resolution'],
                                             datasets_dir) for k in keys}
    exp_config['sel_datasets'] = get_selected_list(
        exp_config['sel_datasets'], list(exp_config['dataset'].keys()))

    ## check if the selected datasets have duplicates
    check_duplicate_datasets(exp_config['sel_datasets'])

    exp_config['resample_output'] = get_selected_list(
        exp_config['resample_output'], ['daily', 'monthly', 'annual'])

    ## check if the selected datasets have duplicates
    check_duplicate_datasets(exp_config['resample_output'], check_info="resample_output")

    # the code of the source of each product in its var_suffix, then the variables
    fill_source(exp_config, exp_config.get("source_codes"))
    variables, exp_config = get_variable_info(exp_config)

    ## check if the selected and generated variables are duplicates
    check_duplicate_variables(exp_config)

    # check if the units are consistent with scalars
    check_units_consistency(exp_config)

    # get gap fill settings
    exp_config = get_gapfill_settings(exp_config)
    # save configuration
    shut.save_json(
        os.path.join(exp_config['output_dir_path']['info_config'],
                     "variable_info.json"), variables)
    shut.save_json(
        os.path.join(exp_config['output_dir_path']['info_config'], "exp_info.json"),
        exp_config)
    return exp_config


if __name__ == '__main__':
    import inspect, os
    print('---------------------------------------------------')
    print(
        'Utilities: ',
        os.path.dirname(
            os.path.abspath(inspect.getfile(inspect.currentframe()))))
    print('Config generator: ', inspect.getfile(inspect.currentframe()))
    print('---------------------------------------------------')
    print(__doc__)
