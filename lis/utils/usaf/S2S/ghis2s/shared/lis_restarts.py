''' This module contains functions to transform and scale LIS restart files '''
import os
import argparse
import numpy as np
import xarray as xr
import yaml
# pylint: disable=no-member
import netCDF4 as nc
from ghis2s.main.hymap_basins import HyMAPDomains

# pylint: disable=too-many-locals, too-many-branches
def scale_lis_restart(in_file, out_file, input_ens, target_ens):
    """Scales a LIS/HYMAP restart file's ntiles dimension safely for 1D and 2D arrays."""
    with nc.Dataset(in_file, 'r') as src, nc.Dataset(out_file, 'w') as dst:
        total_tiles = src.dimensions['ntiles'].size
        actual_tiles = total_tiles // input_ens
        target_tiles = actual_tiles * target_ens

        for dimname, dim in src.dimensions.items():
            if dimname == 'ntiles':
                dst.createDimension(dimname, target_tiles)
            elif dim.isunlimited():
                dst.createDimension(dimname, None)
            else:
                dst.createDimension(dimname, len(dim))

        dst.setncatts(src.__dict__)

        for name, variable in src.variables.items():
            fill_val = variable.__dict__.get('_FillValue', None)
            dst.createVariable(name, variable.datatype, variable.dimensions, fill_value=fill_val)

            attrs = {k: variable.getncattr(k) for k in variable.ncattrs() if k != '_FillValue'}
            if attrs:
                dst[name].setncatts(attrs)

            if 'ntiles' in variable.dimensions:
                axis = variable.dimensions.index('ntiles')
                shp = list(variable.shape)
                data = src[name][:]

                new_shape = list(shp)
                new_shape[axis:axis+1] = [actual_tiles, input_ens]
                data = data.reshape(new_shape)

                ens_axis = axis + 1

                if target_ens < input_ens:
                    slices = [slice(None)] * len(new_shape)
                    slices[ens_axis] = slice(0, target_ens)
                    data = data[tuple(slices)]
                else:
                    wrap_indices = np.arange(target_ens) % input_ens
                    data = np.take(data, wrap_indices, axis=ens_axis)

                final_shape = list(shp)
                final_shape[axis] = target_tiles
                dst[name][:] = data.reshape(final_shape)
            else:
                dst[name][:] = src[name][:]


def get_global_tiles_2d(ldt_file_path, model_type='SURFACEMODEL'):
    ''' returns 2D mask '''
    with nc.Dataset(ldt_file_path, 'r') as ds:
        if model_type == 'SURFACEMODEL':
            mask = ds.variables['LANDMASK'][:]
            global_tiles_2d = np.where(mask == 1, 1, 0).astype(int)
        elif model_type == 'ROUTING':
            mask = ds.variables['HYMAP_basin_mask'][:]
            if 'HYMAP_nextx' in ds.variables:
                nextx = ds.variables['HYMAP_nextx'][:]
                imis = ds.variables['HYMAP_nextx'].getncattr('_FillValue') \
                    if hasattr(ds.variables['HYMAP_nextx'], '_FillValue') else -9999
                valid_routing = (nextx != imis) & (mask > 0)
                global_tiles_2d = np.where(valid_routing, 1, 0).astype(int)
            else:
                global_tiles_2d = np.where(mask > 0, 1, 0).astype(int)
        else:
            raise ValueError("model_type must be 'SURFACEMODEL' or 'ROUTING'")
    return global_tiles_2d


def build_tile_mapping(global_tiles_2d, sub_tiles_2d, y0, x0, order='C'):
    """ Maps exact subdomain active tiles to global 1D vector index. """
    flattened_tiles = global_tiles_2d.flatten(order=order)
    start_indices_flat = np.cumsum(flattened_tiles) - flattened_tiles
    global_start_idx = start_indices_flat.reshape(global_tiles_2d.shape, order=order)

    map_local_to_global = []

    if order == 'C':
        for local_y in range(sub_tiles_2d.shape[0]):
            for local_x in range(sub_tiles_2d.shape[1]):
                if sub_tiles_2d[local_y, local_x] > 0:
                    g_idx = global_start_idx[y0 + local_y, x0 + local_x]
                    map_local_to_global.append(g_idx)
    elif order == 'F':
        for local_x in range(sub_tiles_2d.shape[1]):
            for local_y in range(sub_tiles_2d.shape[0]):
                if sub_tiles_2d[local_y, local_x] > 0:
                    g_idx = global_start_idx[y0 + local_y, x0 + local_x]
                    map_local_to_global.append(g_idx)

    return np.array(map_local_to_global, dtype=int)

# pylint: disable=too-many-locals, too-many-branches, too-many-arguments
def extract_regional_rst_from_global(global_rst_path, output_regional_rst,
                                     global_tiles_2d, region_def, order='C'):
    ''' Global LIS_RST to subdomain LIS_RST WITHOUT needing a template '''
    y0, x0 = region_def["y0"], region_def["x0"]
    sub_tiles_2d = region_def["sub_tiles_2d"]
    mapping = build_tile_mapping(global_tiles_2d, sub_tiles_2d, y0, x0, order=order)

    n_glob = int(np.sum(global_tiles_2d))
    n_sub = len(mapping)

    with nc.Dataset(global_rst_path, 'r') as src, nc.Dataset(output_regional_rst, 'w') as dst:
        dst.setncatts(src.__dict__)

        # 1. We determine the ensemble count directly from the master 'ntiles' dimension
        total_ntiles = src.dimensions['ntiles'].size
        k_ens = total_ntiles // n_glob

        for name, dim in src.dimensions.items():
            if dim.isunlimited():
                dst.createDimension(name, None)
            elif name == 'ntiles':
                dst.createDimension(name, n_sub * k_ens)
            else:
                dst.createDimension(name, len(dim))

        for name, var_glob in src.variables.items():
            fill_val = var_glob.getncattr('_FillValue') if hasattr(var_glob, '_FillValue') else None
            out_var = dst.createVariable(name, var_glob.datatype, var_glob.dimensions,
                                         fill_value=fill_val)

            attrs = {k: var_glob.getncattr(k) for k in var_glob.ncattrs() if k != '_FillValue'}
            if attrs:
                out_var.setncatts(attrs)

            data_glob = var_glob[:]

            if 'ntiles' not in var_glob.dimensions:
                out_var[:] = data_glob
                continue

            spatial_axis = var_glob.dimensions.index('ntiles')

            if k_ens > 1:
                # Unpack 'ntiles' from (K_ens * n_glob) -> (K_ens, n_glob)
                new_shape = list(var_glob.shape)
                new_shape[spatial_axis:spatial_axis+1] = [k_ens, n_glob]
                data_reshaped = data_glob.reshape(new_shape)

                # Slice along the spatial axis (pushed back by 1 because of the unpack)
                idx = [slice(None)] * len(new_shape)
                idx[spatial_axis + 1] = mapping
                data_reg_reshaped = data_reshaped[tuple(idx)]

                # Repack into (K_ens * n_sub)
                final_shape = list(var_glob.shape)
                final_shape[spatial_axis] = n_sub * k_ens
                out_var[:] = data_reg_reshaped.reshape(final_shape)
            else:
                # No ensembles, just pure spatial tiles
                idx = [slice(None)] * var_glob.ndim
                idx[spatial_axis] = mapping

                if np.ma.isMaskedArray(data_glob):
                    out_var[:] = data_glob[tuple(idx)]
                else:
                    out_var[:] = np.take(data_glob, mapping, axis=spatial_axis)

# pylint: disable=too-many-locals, too-many-branches, too-many-arguments
def merge_regional_rsts_to_global(regional_info_list, template_regional_rst, output_global_rst,
                                  global_tiles_2d, order='C'):
    ''' Merge subdomain LIS_RST to global LIS_RST using a regional file as a template '''
    n_glob = int(np.sum(global_tiles_2d))

    # Find the mapping size (n_sub) of the template file to calculate k_ens
    template_reg = next(r for r in regional_info_list if r['path'] == template_regional_rst)
    mapping_tmpl = build_tile_mapping(global_tiles_2d, template_reg['sub_tiles_2d'],
                                      template_reg['y0'], template_reg['x0'], order=order)
    n_sub_tmpl = len(mapping_tmpl)

    with nc.Dataset(template_regional_rst, 'r') as src, nc.Dataset(output_global_rst, 'w') as dst:
        dst.setncatts(src.__dict__)

        total_ntiles_tmpl = src.dimensions['ntiles'].size
        k_ens = total_ntiles_tmpl // n_sub_tmpl

        # Recreate Dimensions (Scaling UP spatial ones)
        for name, dim in src.dimensions.items():
            if dim.isunlimited():
                dst.createDimension(name, None)
            elif name == 'ntiles':
                dst.createDimension(name, n_glob * k_ens)
            else:
                dst.createDimension(name, len(dim))

        # Recreate Variables
        for name, var_src in src.variables.items():
            fill_val = var_src.getncattr('_FillValue') if hasattr(var_src, '_FillValue') else None
            out_var = dst.createVariable(name, var_src.datatype, var_src.dimensions,
                                         fill_value=fill_val)

            attrs = {k: var_src.getncattr(k) for k in var_src.ncattrs() if k != '_FillValue'}
            if attrs:
                out_var.setncatts(attrs)

            if 'ntiles' not in var_src.dimensions:
                out_var[:] = var_src[:]
                continue

            spatial_axis = var_src.dimensions.index('ntiles')

            # Universal unpacking shape: works for both k_ens=1 and k_ens>1
            unpacked_shape = list(var_src.shape)
            unpacked_shape[spatial_axis:spatial_axis+1] = [k_ens, n_glob]

            # Allocate the full global array in RAM
            fill_val_num = fill_val if fill_val is not None else -9999.0
            global_data = np.full(unpacked_shape, fill_val_num, dtype=var_src.datatype)

            # Inject all regions
            for reg in regional_info_list:
                mapping = build_tile_mapping(global_tiles_2d, reg['sub_tiles_2d'],
                                             reg['y0'], reg['x0'], order=order)
                if len(mapping) == 0:
                    continue

                with nc.Dataset(reg['path'], 'r') as ds_reg:
                    if name not in ds_reg.variables:
                        continue
                    var_reg = ds_reg.variables[name]

                    # Reshape regional data to [..., k_ens, n_sub, ...]
                    reg_unpacked_shape = list(var_reg.shape)
                    reg_unpacked_shape[spatial_axis:spatial_axis+1] = [k_ens, len(mapping)]
                    reg_data_reshaped = var_reg[:].reshape(reg_unpacked_shape)

                    # Slice it into the global RAM array
                    idx = [slice(None)] * len(unpacked_shape)
                    idx[spatial_axis + 1] = mapping
                    global_data[tuple(idx)] = reg_data_reshaped

            # Repack array back to native LIS format and write
            final_shape = list(var_src.shape)
            final_shape[spatial_axis] = n_glob * k_ens
            out_var[:] = global_data.reshape(final_shape)

# pylint: disable=too-many-locals
def get_dynamic_regions_config_from_ldt(global_ldt_path, subdomain_dir, domains, model_type):
    """ Dynamically calculates global y0, x0 bounding boxes for subdomains from LDT coords. """
    config = {}
    with xr.open_dataset(global_ldt_path) as g_ds:
        g_lat = g_ds['lat'].values
        g_lon = g_ds['lon'].values
        g_lat_1d = np.round(g_lat[:, 0] if g_lat.ndim == 2 else g_lat, 4)
        g_lon_1d = np.round(g_lon[0, :] if g_lon.ndim == 2 else g_lon, 4)

    for dom_name in domains:
        sub_ldt_path = os.path.join(subdomain_dir, f"lis_input_{dom_name}.nc")
        if not os.path.exists(sub_ldt_path):
            continue

        with xr.open_dataset(sub_ldt_path) as s_ds:
            s_lat = s_ds['lat'].values
            s_lon = s_ds['lon'].values
            s_lat_1d = np.round(s_lat[:, 0] if s_lat.ndim == 2 else s_lat, 4)
            s_lon_1d = np.round(s_lon[0, :] if s_lon.ndim == 2 else s_lon, 4)

            y0 = np.argmin(np.abs(g_lat_1d - s_lat_1d[0]))
            x0 = np.argmin(np.abs(g_lon_1d - s_lon_1d[0]))

        sub_tiles_2d = get_global_tiles_2d(sub_ldt_path, model_type=model_type)
        config[dom_name] = {"y0": int(y0), "x0": int(x0), "sub_tiles_2d": sub_tiles_2d}

    return config


# pylint: disable=too-many-arguments
def decompose_global_restart(global_rst_path, global_ldt_path, subdomain_ldt_dir,
                             domains, output_dir, model_type='SURFACEMODEL',
                             filename_template=None):
    """
    Decompose a global restart into subdomains. No templates required.
    """
    order = 'C' if model_type == 'SURFACEMODEL' else 'F'

    print(f"Decomposing Global {model_type} Restart...")
    config = get_dynamic_regions_config_from_ldt(global_ldt_path, subdomain_ldt_dir,
                                                 domains, model_type)
    global_tiles_2d = get_global_tiles_2d(global_ldt_path, model_type=model_type)

    output_files = {}
    for dom_name, c_data in config.items():
        out_dir = os.path.join(output_dir, dom_name, model_type)
        os.makedirs(out_dir, exist_ok=True)

        file_name = filename_template if filename_template else f"LIS_RST_{model_type}.nc"
        out_path = os.path.join(out_dir, file_name)

        extract_regional_rst_from_global(
            global_rst_path, out_path,
            global_tiles_2d, c_data, order=order
        )
        output_files[dom_name] = out_path

    print(f"Successfully decomposed {len(output_files)} domains into {output_dir}")
    return output_files

# pylint: disable=too-many-arguments, too-many-locals
def stitch_regional_restarts(regional_rst_dict, global_rst_template, global_ldt_path,
                             subdomain_ldt_dir, output_global_rst, model_type='SURFACEMODEL'):
    """
    regional_rst_dict: dictionary mapping domain_name -> path_to_regional_restart_file
    """
    order = 'C' if model_type == 'SURFACEMODEL' else 'F'
    domains = list(regional_rst_dict.keys())

    print(f"Stitching Regional {model_type} Restarts into Global...")
    config = get_dynamic_regions_config_from_ldt(global_ldt_path, subdomain_ldt_dir,
                                                 domains, model_type)
    global_tiles_2d = get_global_tiles_2d(global_ldt_path, model_type=model_type)

    regional_info_list = []
    for dom_name, path in regional_rst_dict.items():
        if dom_name in config and os.path.exists(path):
            regional_info_list.append({
                "name": dom_name,
                "path": path,
                "y0": config[dom_name]["y0"],
                "x0": config[dom_name]["x0"],
                "sub_tiles_2d": config[dom_name]["sub_tiles_2d"]
            })

    merge_regional_rsts_to_global(
        regional_info_list, global_rst_template, output_global_rst,
        global_tiles_2d, order=order
    )
    print(f"Successfully created global restart: {output_global_rst}")


def main():
    """ Main execution block for command line usage """

    parser = argparse.ArgumentParser()
    parser.add_argument('-c', '--config_file', required=True, type=str, help='config file')
    parser.add_argument('-m', '--yyyymm', required=True, type=str, help='YYYYMM')
    parser.add_argument('-t', '--ddhhmm', required=True, type=str, help='DDHHMM')
    parser.add_argument('-r', '--model_type', required=True, type=str, help='SURFACEMODEL, ROUTING')
    parser.add_argument('-o', '--output_mode', required=True, type=str, help='G2R, R2G')

    args = parser.parse_args()

    with open(args.config_file, 'r', encoding="utf-8") as file:
        config = yaml.safe_load(file)

    subdomain_val = config.get("EXP", {}).get("routing_model", {}).get("subdomains")
    subdomain_path = os.path.join(config['SETUP']['supplementarydir'],
                                  f"hymap_domains/{subdomain_val}/")
    global_ldt_file = os.path.join(config['SETUP']['supplementarydir'], "lis_darun",
                                   config['SETUP']['ldtinputfile'])

    hymap = HyMAPDomains(subdomain_path)

    regions_config = get_dynamic_regions_config_from_ldt(
        global_ldt_file, subdomain_path, hymap.domains, args.model_type
    )
    global_tiles_2d = get_global_tiles_2d(global_ldt_file, model_type=args.model_type)

    # Safely initialize variables
    model = None
    order = None
    prefix = None

    if args.model_type == 'SURFACEMODEL':
        model = config['EXP']['lsm'].upper()
        order = "C"
        prefix = f"LIS_RST_{model}"
    elif args.model_type == 'ROUTING':
        model = config['EXP']['routing_model']['model'].upper()
        order = "F"
        prefix = f"LIS_RST_{model}_router"
    else:
        raise ValueError(f"Unknown model_type: {args.model_type}")

    file_name_format = f"{prefix}_{args.yyyymm}{args.ddhhmm}.d01.nc"

    # ==========================================================
    # G2R: CHOP UP THE GLOBAL FILE INTO REGIONS
    # ==========================================================
    if args.output_mode.upper() == 'G2R':
        print(f"\n1. Chopping Original Global file into {len(hymap.domains)} pieces...")

        in_file = os.path.join(config['SETUP']['E2ESDIR'], 'lis_darun/output/',
                               f"{args.model_type}/{args.yyyymm}/{file_name_format}")

        for reg_name, config_data in regions_config.items():
            out_dir = os.path.join(config['SETUP']['E2ESDIR'], 'lis_darun/restarts/',
                                   f"{reg_name}/{args.model_type}/{args.yyyymm}/")
            os.makedirs(out_dir, exist_ok=True)
            out_file = os.path.join(out_dir, file_name_format)

            extract_regional_rst_from_global(
                in_file, out_file,
                global_tiles_2d, config_data, order=order
            )
        print("Done Decomposition.")

    # ==========================================================
    # R2G: STITCH 23 REGIONS INTO A GLOBAL FILE
    # ==========================================================
    elif args.output_mode.upper() == 'R2G':
        print("\n2. Stitching Regional files back into a Global file...")

        # Gather all existing regional paths
        regional_dict = {}
        for dom in hymap.domains:
            reg_path = os.path.join(config['SETUP']['E2ESDIR'], 'lis_darun/restarts/',
                                    f"{dom}/{args.model_type}/{args.yyyymm}/{file_name_format}")
            if os.path.exists(reg_path):
                regional_dict[dom] = reg_path

        if not regional_dict:
            raise FileNotFoundError("No regional files found to stitch!")

        # Grab the first available regional file to use as the NetCDF template
        first_region = list(regional_dict.keys())[0]
        regional_rst_template = regional_dict[first_region]
        print(f"  Using {first_region} as the NetCDF metadata template.")

        out_dir_global = os.path.join(config['SETUP']['E2ESDIR'], 'lis_darun/output/',
                                      f"{args.model_type}/{args.yyyymm}")
        os.makedirs(out_dir_global, exist_ok=True)
        out_file_global = os.path.join(out_dir_global, file_name_format)

        stitch_regional_restarts(
            regional_dict, regional_rst_template, global_ldt_file, subdomain_path,
            out_file_global, model_type=args.model_type
        )
        print("Done Stitching.")

if __name__ == "__main__":
    main()
