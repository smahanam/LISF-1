#-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
# NASA Goddard Space Flight Center
# Land Information System Framework (LISF)
# Version 7.8
#
# Copyright (c) 2026 United States Government as represented by the
# Administrator of the National Aeronautics and Space Administration.
# All Rights Reserved.
#-------------------------END NOTICE -- DO NOT EDIT-----------------------

'''
HYMAP dobdomain decomposition
'''
import glob
import os
import re
import platform
import shutil
from datetime import datetime, date
from dateutil.relativedelta import relativedelta
import numpy as np
from scipy.ndimage import distance_transform_edt
import xarray as xr
import dask
from dask.diagnostics import ProgressBar
import netCDF4 as nc
from ghis2s.main import s2s_api
from ghis2s.shared import utils
from ghis2s.lis_fcst import generate_lis_config_scriptfiles_fcst
from ghis2s.shared.logging_utils import TaskLogger

class HyMAPDomains():
    ''' Contains methods to decompose and stitch HyMAP domains '''
    def __init__(self, subdomain_path):
        self.domains = [
            'africa_1',
            'africa_2',
            'africa_3',
            'africa_4',
            'asia_1',
            'asia_4',
            'asia_5',
            'australia',
            'central_america',
            'europe_1',
            'europe_2',
            'greenland',
            'hawaii',
            'north_america_1',
            'north_america_2',
            'north_america_3',
            'russia_tip',
            'siberia_1',
            'siberia_2',
            'siberia_3',
            'south_america_1',
            'south_america_2',
            'south_asia']

        self.subdomain_path = subdomain_path
        self.domain_masks = self.read_file(self.subdomain_path + 'HyMAP_sub-domains.nc',
                                           var_name='HyMAP_sub-domains')

    def read_file(self, file, var_name=None):
        ''' reads mask file '''
        mask_xr = xr.open_dataset(file)
        domain_masks = mask_xr.rename({'north_south': 'lat', 'east_west': 'lon'})
        domain_masks = domain_masks.assign_coords(lat=mask_xr['lat'].values[:,0],
                                                  lon=mask_xr['lon'].values[0,:])
        if var_name is not None:
            domain_masks = domain_masks.sel(time=0)['HyMAP_sub-domains']
        return domain_masks

    def lis_darun(self, setup):
        '''lis_darun on subdomains'''
        # previous month
        date_obj = datetime.strptime(f"{setup.yyyy}-{setup.mm}-01", "%Y-%m-%d")
        previous_month_date = date_obj - relativedelta(months=1)
        yyyymmp = previous_month_date.strftime("%Y%m")
        yyyyp = yyyymmp[:4]
        mmp = yyyymmp[4:6]
        monp = int(mmp)
        pertmode = setup.config['EXP']['pertmode']

        # create subdomain job irectories
        for domain in self.domains:
            ldtfile = f'{self.subdomain_path}lis_input_{domain}.nc'
            os.makedirs(f'{setup.e2esdir}/lis_darun/restarts/{domain}/lis.config_files/',
                        exist_ok=True)
            cwd = f'{setup.scrdir}/lis_darun/{domain}/'
            os.makedirs(cwd + '/input/', exist_ok=True)
            os.chdir(cwd +'/input/')

            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/forcing_variables.txt',
                                 'forcing_variables.txt')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/noahmp401_parms',
                                 'noahmp401_parms')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/template_files',
                                 'template_files')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/attribs','attribs')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/tables','tables')
            setup.create_symlink(setup.supdir + '/lis_darun/cdf/' +setup.domain,'cdf')
            setup.create_symlink(setup.supdir + '/lis_darun/RS_DATA','RS_DATA')
            setup.create_symlink(ldtfile, f'lis_input_{domain}.nc')

            os.chdir(cwd)
            setup.create_symlink(setup.lisfdir + '/lis/LIS', 'LIS')
            setup.create_symlink(setup.e2esdir + '/lis_darun/restarts/' + domain, 'output')
            setup.create_symlink(setup.metforc, setup.metforc.rstrip('/').split('/')[-1])
            setup.create_symlink(f'{setup.scrdir}/lis_darun/logs/', 'logs')

            # write lisda_run.j
            # -----------------
            s2s_api.lis_job_file(setup.e2esroot +'/' + setup.config_file, f'lisda_{domain}_run.j',
                                 f'lisda_{domain}_', cwd, str(2))

            if 'discover' in platform.node() or 'borg' in platform.node():
                if 'mil' in setup.constraint:
                    command = './LIS'
                else:
                    slurm_ntasks = os.getenv('SLURM_NTASKS', '1')
                    command = f'mpirun -np {slurm_ntasks} ./LIS'
            else:
                command = 'srun ./LIS'

            # add LIS command
            # ---------------
            with open(f'lisda_{domain}_run.j', 'r', encoding="utf-8") as file:
                filedata = file.read()
            filedata = filedata.replace('COMMAND', command)
            if domain in ['russia_tip', 'hawaii']:
                filedata = filedata.replace(str(setup.config['FCST']['numprocy']), '60')
            with open(f'lisda_{domain}_run.j', 'w', encoding="utf-8") as file:
                file.write(filedata)

            shutil.copy(f'lisda_{domain}_run.j', f'lisda_{domain}_run.sh')
            utils.remove_sbatch_lines(f'lisda_{domain}_run.sh')
            setup.create_dict(f'{domain}/lisda_{domain}_run.j', 'lis_darun')

            # configure lis.config
            # --------------------
            shutil.copy(setup.e2esdir + '/lis_darun/input/template_files/lis.config_template.' +\
                        setup.domain + '_noDA', 'lis.config')
            dapertrstfile = './output/DAPERT/' + yyyyp + \
                mmp + f'/LIS_DAPERT_{yyyyp}{mmp}010000.d01.bin'
            noahmp401rstfile = './output/SURFACEMODEL/' + yyyyp + mmp +\
                f'/LIS_RST_NOAHMP401_{yyyyp}{mmp}010000.d01.nc'
            hymap2rstfile = './output/ROUTING/' + yyyyp + mmp +\
                f'/LIS_RST_HYMAP2_router_{yyyyp}{mmp}010000.d01.nc'
            lsmlislogfile = cwd + f'/logs_{yyyyp}{mmp}/lislog'

            with open('lis.config', 'r', encoding="utf-8") as file:
                filedata = file.read()

            filedata = filedata.replace('LDTINPUTFILE', f'lis_input_{domain}.nc')
            filedata = filedata.replace('DAPERTRSTFILE', dapertrstfile)
            filedata = filedata.replace('NOAHMP401RSTFILE', noahmp401rstfile)
            filedata = filedata.replace('HYMAP2RSTFILE', hymap2rstfile)
            filedata = filedata.replace('STARTYR', yyyyp)
            filedata = filedata.replace('STARTMO', str(monp))
            filedata = filedata.replace('STARTDA', '1')
            filedata = filedata.replace('FINALYR', setup.yyyy)
            filedata = filedata.replace('FINALMO', str(setup.month))
            filedata = filedata.replace('FINALDA', '1')
            filedata = filedata.replace('PERTMODE', pertmode)
            filedata = filedata.replace('LSMLISLOGFILE', lsmlislogfile)
            filedata = filedata.replace('NUMPROCX', str(setup.config['FCST']['numprocx']))
            if domain in ['russia_tip', 'hawaii']:
                filedata = filedata.replace('NUMPROCY', '60')
            else:
                filedata = filedata.replace('NUMPROCY', str(setup.config['FCST']['numprocy']))

            with open('lis.config', 'w', encoding="utf-8") as file:
                file.write(filedata)

            shutil.copy('lis.config', f'output/lis.config_files/lis.config_darun_{yyyyp}{mmp}')
            _ = TaskLogger(f'lisda_{domain}_run.j',
                           f'{setup.scrdir}/lis_darun/',
                           f'LISDA log files are at: \n{cwd}/logs_{yyyymmp[:6]}/')

        # job file to stitch up LIS_HIST
        jobname = 'stitch_lisda_'
        par_info = {}
        par_info['CPT'] = '1'
        par_info['NT']= str(1)
        par_info['MEM']= '120GB'
        par_info['TPN'] = None
        par_info['MP'] = True
        par_info['SKIP_ARG'] = True
        cwd = f'{setup.scrdir}/lis_darun/'
        os.chdir(cwd)
        command=[(f"python {setup.lishdir}/ghis2s/main/hymap_basins.py -c "
                  f"{setup.e2esroot}/{setup.config_file} "
                  f"-m {yyyyp}{mmp} -s LISDA")]
        tfile = setup.sublist_to_file(command, cwd)
        s2s_api.python_job_file(setup.e2esroot +'/' + setup.config_file, jobname + 'run.j', jobname,
                                str(1), str(2), cwd,  tfile.name, parallel_run=par_info)
        tfile.close()
        os.unlink(tfile.name)
        shutil.copy(f'{jobname}run.j', f'{jobname}run.sh')
        utils.remove_sbatch_lines(f'{jobname}run.sh')
        prev = [f"{key}" for key in setup.schedule.keys() if 'lisda_' in key]
        setup.create_dict(f'{jobname}run.j', 'lis_darun', prev=prev)
        os.chdir(setup.e2esdir)
        return setup.schedule

    def ldt_ics(self, setup, prev):
        ''' runs LDTICS in subdomains '''
        # create subdomain job irectories
        for domain in self.domains:
            ldtfile = f'{self.subdomain_path}lis_input_{domain}.nc'
            cwd = f'{setup.scrdir}/ldt_ics/{domain}/'
            os.makedirs(setup.e2esdir + f'/ldt_ics/{domain}/input/', exist_ok=True)
            os.chdir(setup.e2esdir + f'/ldt_ics/{domain}/')
            [os.makedirs(model, exist_ok=True) for model in setup.models]

            os.chdir(setup.e2esdir + f'/ldt_ics/{domain}/input/')
            setup.create_symlink(ldtfile, f"{setup.config['SETUP']['ldtinputfile']}")
            setup.create_symlink(setup.supdir + '/LS_PARAMETERS', 'LS_PARAMETERS')
            os.makedirs(cwd + '/input/', exist_ok=True)
            os.chdir(cwd +'/input/')
            setup.create_symlink(ldtfile, f"{setup.config['SETUP']['ldtinputfile']}")
            os.chdir(cwd)
            setup.create_symlink(setup.e2esdir + f'/lis_darun/restarts/{domain}/', 'lisda_output')
            setup.create_symlink(f'{setup.scrdir}/ldt_ics/logs/', 'logs')

            for model in setup.models:
                setup.create_symlink(setup.e2esdir + f'/ldt_ics/{domain}/{model}', model)

            # configure batch script
            # ----------------------
            s2s_api.python_job_file(setup.e2esroot +'/' + setup.config_file,
                                    f'ldtics_{domain}_run.j',
                                    f'ldtics_{domain}_', str(1), str(2), cwd, None)

            command=(f"python {setup.lishdir}/ghis2s/ldt_ics/generate_ldtconfig_files_ensrst_nrt.py -y"
                     f" {setup.yyyy} -m {setup.month} -i ./lisda_output -w {cwd} -s"
                     f" {setup.e2esdir}/{setup.config_file}")

            # add command
            # ---------------
            with open(f'ldtics_{domain}_run.j', 'r', encoding="utf-8") as file:
                filedata = file.read()
                filedata = filedata.replace('COMMAND', command)
            with open(f'ldtics_{domain}_run.j', 'w', encoding="utf-8") as file:
                file.write(filedata)

            setup.create_dict(f'{domain}/ldtics_{domain}_run.j', 'ldt_ics', prev=prev)
            shutil.copy(f'ldtics_{domain}_run.j', f'ldtics_{domain}_run.sh')
            utils.remove_sbatch_lines(f'ldtics_{domain}_run.sh')
            #utils.cylc_job_scripts(f'ldtics_{domain}_run.sh', 2, cwd, command_list=[command])

        os.chdir(setup.e2esdir)
        return setup.schedule

    def lis_fcst(self, setup, prev):
        ''' lis_fcst in subdomains '''
        # create subdomain job irectories
        for domain in self.domains:
            jobname= f'lis_fcst_{domain}'
            ldtfile = f'{self.subdomain_path}lis_input_{domain}.nc'
            os.makedirs(setup.scrdir + f'lis_fcst/{domain}/input/LDT_ICs/', exist_ok=True)
            os.chdir(setup.scrdir + f'lis_fcst/{domain}/input/')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/forcing_variables.txt',
                                 'forcing_variables.txt')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/noahmp401_parms',
                                 'noahmp401_parms')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_fcst/template_files','template_files')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_fcst/tables','tables')
            setup.create_symlink(ldtfile, f"{setup.config['SETUP']['ldtinputfile']}")

            os.chdir(setup.scrdir + f'lis_fcst/{domain}/input/LDT_ICs/')
            for model in setup.models:
                os.makedirs(setup.scrdir + \
                            f'lis_fcst/{domain}/{setup.yyyy}{setup.mm}/{model}/logs/',
                            exist_ok=True)
                setup.create_symlink(f'{setup.e2esdir}/ldt_ics/{domain}/{model}', model)

            os.chdir(setup.scrdir + f'lis_fcst/{domain}/input/')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/forcing_variables.txt',
                                 'forcing_variables.txt')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_darun/noahmp401_parms',
                                 'noahmp401_parms')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_fcst/template_files','template_files')
            setup.create_symlink(setup.lishdir + '/ghis2s/lis_fcst/tables','tables')
            setup.create_symlink(ldtfile, f"{setup.config['SETUP']['ldtinputfile']}")

            os.chdir(setup.scrdir + f'lis_fcst/{domain}/')
            os.makedirs(setup.scrdir + f'lis_fcst/{domain}/logs', exist_ok=True)
            cwd = setup.scrdir + f'lis_fcst/{domain}/'
            setup.create_symlink(setup.lisfdir + 'lis/LIS', 'LIS')
            setup.create_symlink(setup.e2esdir + 'bcsd_fcst', 'bcsd_fcst')

            generate_lis_config_scriptfiles_fcst.main(setup.e2esroot + setup.config_file,
                                                      setup.year, setup.month, cwd, jobname)
            for model in setup.models:
                if domain in ['russia_tip', 'hawaii']:
                    # 126 processors returned 0 land tiles for some processors
                    config_dir = f"input/lis.config_files/{model}/"
                    config_files = glob.glob(os.path.join(config_dir, "lis.config.*"))
                    for config_file in config_files:
                        with open(config_file, "rt", encoding="ascii") as file_obj:
                            data = file_obj.read()

                        data = re.sub(
                            r"Number of processors along y:\s+\d+", 
                            "Number of processors along y:          60", 
                            data
                        )
                        with open(config_file, "wt", encoding="ascii") as file_obj:
                            file_obj.write(data)

                    # update bash scripts
                    j_scripts = glob.glob(f"./*{model}*.j")
                    sh_scripts = glob.glob(f"./*{model}*.sh")
                    for jno, slurm_file in enumerate(j_scripts):
                        with open(slurm_file, "rt", encoding="ascii") as jfile_obj:
                            dataj = jfile_obj.read()
                        with open(sh_scripts[jno], "rt", encoding="ascii") as sfile_obj:
                            datas = sfile_obj.read()

                        # Update the SBATCH task request
                        dataj = re.sub(
                            r"#SBATCH\s+--ntasks-per-node=\d+", 
                            "#SBATCH --ntasks-per-node=60", 
                            dataj
                        )
                        # Update the Intel MPI environment variable
                        dataj = re.sub(
                            r"export I_MPI_PMI_VALUE_LENGTH_MAX=\d+", 
                            "export I_MPI_PMI_VALUE_LENGTH_MAX=60", 
                            dataj
                        )
                        datas = re.sub(
                            r"export I_MPI_PMI_VALUE_LENGTH_MAX=\d+", 
                            "export I_MPI_PMI_VALUE_LENGTH_MAX=60", 
                            datas
                        )

                        with open(slurm_file, "wt", encoding="ascii") as jfile_obj:
                            jfile_obj.write(dataj)
                        with open(sh_scripts[jno], "wt", encoding="ascii") as sfile_obj:
                            sfile_obj.write(datas)

                lindex = ''
                job_list = sorted(glob.glob(f"{jobname}_{model}*_run.j"))
                n_files = len(job_list)
                for file_no, jfile in enumerate(job_list):
                    if n_files > 1:
                        if file_no == 0:
                            setup.create_dict(f'{domain}/{jfile}', 'lis_fcst', prev=prev)
                        else:
                            setup.create_dict(f'{domain}/{jfile}', 'lis_fcst',
                                              prev=f'{domain}/{job_list[file_no-1]}')
                            lindex = f'_{file_no:02d}'
                    else:
                        setup.create_dict(f'{domain}/{jfile}', 'lis_fcst', prev=prev)
                        _ = TaskLogger(jfile,
                                       os.getcwd(),
                                       f'{model} log at: \n{setup.scrdir}/lis_fcst/{domain}/'
                                       f'{setup.yyyy}{setup.mm}/{model}/logs/lislog{lindex}.')

        # job file to stitch up LIS_HIST
        jobname = 'stitch_lisfcst_'
        # lead months string
        start_date = datetime(setup.year, setup.month, 1)
        month_strings = [(start_date + relativedelta(months=i)).strftime("%Y%m")
                         for i in range(setup.config["EXP"]["lead_months"]+1)]
        lead_months = ','.join(month_strings)

        par_info = {}
        par_info['CPT'] = str(len(month_strings))
        par_info['NT']= str(1)
        par_info['MEM']= '240GB'
        par_info['TPN'] = None
        par_info['MP'] = True
        par_info['SKIP_ARG'] = True
        cwd = f'{setup.scrdir}/lis_fcst/'
        os.chdir(cwd)

        slurm_commands = []
        for nmme_model in setup.models:
            for lead in month_strings:
                command=[(f"python {setup.lishdir}/ghis2s/main/hymap_basins.py "
                          f"-c {setup.e2esroot}/{setup.config_file} "
                          f"-m {lead} -s FCST -n {nmme_model} -i {month_strings[0]}")]
                slurm_commands.extend(command)

        prev = None
        fcst_list = [job for job in setup.schedule
                     if 'lis_fcst' in job] or None

        if len(fcst_list) > 0:
            prev=[]
            for domain in self.domains:
                sublist1 = sorted([item for item in fcst_list if domain in item])
                for model in setup.models:
                    sublist = sorted([item for item in sublist1 if model in item])
                    last_item = sublist[-1] if sublist else None
                    if last_item is not None:
                        prev.append(last_item)

        l_sub = len(month_strings)
        slurm_sub = setup.split_list(slurm_commands, l_sub)
        for i, sub_val in enumerate(slurm_sub):
            tfile = setup.sublist_to_file(sub_val, cwd)
            try:
                s2s_api.python_job_file(setup.e2esroot +'/' + setup.config_file, jobname + f'{i+1:02d}_run.j',
                                        jobname + f'{i+1:02d}_', str(1), str(3), cwd, tfile.name,
                                        parallel_run=par_info)
                setup.create_dict(jobname + f'{i+1:02d}_run.j', 'lis_fcst', prev=prev)
            finally:
                tfile.close()
                os.unlink(tfile.name)

            shutil.copy(jobname + f'{i+1:02d}_run.j', jobname + f'{i+1:02d}_run.sh')
            utils.remove_sbatch_lines(jobname + f'{i+1:02d}_run.sh')

        os.chdir(setup.e2esdir)
        return setup.schedule

    def stitch_lis(self, input_path, model, filename, output_file, logger,
                   fill_value=-9999.0, new_dims=None):
        '''
        Stitch LIS output netCDF files (LSM or Routing) from subdomains to global grid.
        Handles both:
          - LSM files:     variables with dims (north_south, east_west) and
                           (profile_dim, north_south, east_west)
          - Routing files: variables with dims (north_south, east_west) only

        Parameters
        ----------
        input_path : str  config["SETUP"]["E2ESDIR"]}/lis_darun/output/
        model : str /SURFACEMODEL/202512/  or  /ROUTING/202512/
        filename : str LIS_HIST_202512020000.d01.nc
        output_file : str Full path for the output global netCDF file
        fill_value : float Fill/missing value used in LIS files (default: -9999.0)
        new_dims : dict, optional Dimension rename map, e.g. {'north_south': 'lat', 
                   'east_west': 'lon'}
        '''

        def get_subdomain_path(dom_name):
            return os.path.join(input_path, f'{dom_name}{model}{filename}')

        # ----------------------------------------------------------------
        # 1. Global grid from domain_masks
        # ----------------------------------------------------------------
        global_lat = self.domain_masks['lat']
        global_lon = self.domain_masks['lon']
        n_lat      = len(global_lat)
        n_lon      = len(global_lon)

        global_lat_vals = np.round(global_lat.values, 2)
        global_lon_vals = np.round(global_lon.values, 2)
        lat_to_idx = {float(v): i for i, v in enumerate(global_lat_vals)}
        lon_to_idx = {float(v): i for i, v in enumerate(global_lon_vals)}

        # ----------------------------------------------------------------
        # 2. Locate first existing subdomain file
        # ----------------------------------------------------------------
        first_file = None
        for dom_name in self.domains:
            candidate = get_subdomain_path(dom_name)
            if os.path.exists(candidate):
                first_file = candidate
                #print(f"\nReading structure from : {candidate}")
                break

        if first_file is None:
            raise FileNotFoundError(
                f"No subdomain files found.\n"
                f"  input_path : {input_path}\n"
                f"  model      : {model}\n"
                f"  filename   : {filename}"
            )

        # ----------------------------------------------------------------
        # 3. Classify variables, cxclude 'lat' and 'lon'  coordinate variables
        # ----------------------------------------------------------------
        lis_coord_vars = {'lat', 'lon'}

        with xr.open_dataset(first_file) as first_ds:

            vars_to_stitch = []
            vars_to_keep   = []
            all_dims       = {}
            var_attrs      = {}

            for var_name, var in first_ds.data_vars.items():
                if var_name in lis_coord_vars:
                    continue

                all_dims[var_name]  = var.dims
                var_attrs[var_name] = dict(var.attrs)

                if 'north_south' in var.dims and 'east_west' in var.dims:
                    vars_to_stitch.append(var_name)
                else:
                    vars_to_keep.append(var_name)

            # Collect profile/extra dimension sizes SoilMoist_profiles
            extra_dim_sizes  = {}
            extra_dim_coords = {}

            for var_name in vars_to_stitch:
                for dim in all_dims[var_name]:
                    if dim in ('north_south', 'east_west'):
                        continue
                    if dim not in extra_dim_sizes:
                        extra_dim_sizes[dim] = first_ds.sizes[dim]
                        if dim in first_ds.coords:
                            extra_dim_coords[dim] = first_ds[dim].values

            kept_vars_data  = {}
            kept_vars_attrs = {}
            kept_vars_dims  = {}
            for var_name in vars_to_keep:
                kept_vars_data[var_name]  = first_ds[var_name].values.copy()
                kept_vars_attrs[var_name] = dict(first_ds[var_name].attrs)
                kept_vars_dims[var_name]  = first_ds[var_name].dims

            # Save lat/lon attrs to reproduce on output
            if 'ROUTING' in model:
                surf_model_path = model.replace('ROUTING', 'SURFACEMODEL')
                surf_first_file = first_file.replace(model, surf_model_path)
                with xr.open_dataset(surf_first_file) as surf_ds:
                    lat_attrs = dict(surf_ds['lat'].attrs) if 'lat' in surf_ds else {}
                    lon_attrs = dict(surf_ds['lon'].attrs) if 'lon' in surf_ds else {}
            else:
                lat_attrs         = dict(first_ds['lat'].attrs) if 'lat' in first_ds else {}
                lon_attrs         = dict(first_ds['lon'].attrs) if 'lon' in first_ds else {}

            global_file_attrs = dict(first_ds.attrs)

        # ----------------------------------------------------------------
        # 4. Initialise global arrays
        # ----------------------------------------------------------------
        global_vars = {}

        for var_name in vars_to_stitch:
            var_dims = all_dims[var_name]
            shape = []
            for dim in var_dims:
                if dim == 'north_south':   shape.append(n_lat)
                elif dim == 'east_west':   shape.append(n_lon)
                else:                      shape.append(extra_dim_sizes[dim])

            global_vars[var_name] = {
                'array': np.full(shape, fill_value, dtype=np.float32),
                'dims' : list(var_dims)
            }

        # ----------------------------------------------------------------
        # 5. Stitch loop
        #   5.1. Get domain bounding box in global index space from mask
        #   5.2. Map subdomain lat/lon coords → global indices via lookup
        #   5.3. Use subdomain's ACTUAL coordinate coverage as the crop
        #        extent  handles cases where subdomain file is slightly
        #        smaller than the mask bounding box (e.g. siberia_2 where
        #        subdomain starts at lon=58.05 but mask bbox starts at
        #        lon=57.95)
        #   5.4. Build local_mask from subdomain's actual coverage
        #   5.5  Apply mask + NaN filter → write into global array
        # ----------------------------------------------------------------

        n_missing = 0
        n_skipped = 0
        files_to_delete = []

        for i, dom_name in enumerate(self.domains):
            subdomain_file = get_subdomain_path(dom_name)

            if not os.path.exists(subdomain_file):
                logger[0].warning(f"  not found → {subdomain_file}", subtask=logger[1])
                n_missing += 1
                continue

            domain_mask = self.domain_masks == (i + 1)
            lat_indices, _ = domain_mask.values.nonzero()

            if len(lat_indices) == 0:
                logger[0].warning("  No pixels in mask, skipping...", subtask=logger[1])
                n_skipped += 1
                continue

            files_to_delete.append(subdomain_file)

            with xr.open_dataset(subdomain_file) as sub_ds:
                # ----------------------------------------------------------
                # Map every subdomain lat/lon value → global index.
                # ----------------------------------------------------------
                if 'ROUTING' in model:
                    surf_model_path = model.replace('ROUTING', 'SURFACEMODEL')
                    surf_subdomain_file = subdomain_file.replace(model, surf_model_path)

                    if not os.path.exists(surf_subdomain_file):
                        logger[0].warning(f"  SURFACEMODEL file missing → {surf_subdomain_file}",
                                          subtask=logger[1])
                        n_skipped += 1
                        continue

                    with xr.open_dataset(surf_subdomain_file) as surf_ds:
                        sub_lat_r = np.round(surf_ds['lat'].values, 2)
                        sub_lon_r = np.round(surf_ds['lon'].values, 2)
                else:
                    sub_lat_r = np.round(sub_ds['lat'].values, 2)
                    sub_lon_r = np.round(sub_ds['lon'].values, 2)

                if sub_lat_r.ndim == 2:
                    sub_lat_r = sub_lat_r[:, 0]
                if sub_lon_r.ndim == 2:
                    sub_lon_r = sub_lon_r[0, :]
                sub_lat_global = np.array(
                    [lat_to_idx.get(float(v), -1) for v in sub_lat_r]
                )
                sub_lon_global = np.array(
                    [lon_to_idx.get(float(v), -1) for v in sub_lon_r]
                )

                # Subdomain rows/cols that successfully map to global grid
                valid_sub_rows = np.where(sub_lat_global >= 0)[0]
                valid_sub_cols = np.where(sub_lon_global >= 0)[0]

                if len(valid_sub_rows) == 0 or len(valid_sub_cols) == 0:
                    logger[0].warning(f"  skipping: no coordinate overlap for {dom_name}",
                                      subtask=logger[1])
                    n_skipped += 1
                    continue

                # Contiguous subdomain row/col range covering the global grid
                sub_r0 = int(valid_sub_rows[0])
                sub_r1 = int(valid_sub_rows[-1])
                sub_c0 = int(valid_sub_cols[0])
                sub_c1 = int(valid_sub_cols[-1])

                # Corresponding global row/col range
                gbl_r0 = int(sub_lat_global[sub_r0])
                gbl_r1 = int(sub_lat_global[sub_r1])
                gbl_c0 = int(sub_lon_global[sub_c0])
                gbl_c1 = int(sub_lon_global[sub_c1])

                sub_lat_slice = slice(sub_r0, sub_r1 + 1)
                sub_lon_slice = slice(sub_c0, sub_c1 + 1)
                #local_mask = domain_mask.isel(
                #    lat=slice(gbl_r0, gbl_r1 + 1),
                #    lon=slice(gbl_c0, gbl_c1 + 1)
                #).values

                # ------------------------------------------------------
                # Stitch each variable
                # ------------------------------------------------------
                for var_name in vars_to_stitch:
                    if var_name not in sub_ds.data_vars:
                        logger[0].warning(f"  {var_name} missing from {dom_name}",
                                          subtask=logger[1])
                        continue

                    var_data = sub_ds[var_name].values
                    var_dims = global_vars[var_name]['dims']
                    ns_idx   = var_dims.index('north_south')
                    ew_idx   = var_dims.index('east_west')

                    # Crop subdomain data to its valid extent
                    sub_slices         = [slice(None)] * var_data.ndim
                    sub_slices[ns_idx] = sub_lat_slice
                    sub_slices[ew_idx] = sub_lon_slice
                    var_data_crop      = var_data[tuple(sub_slices)]

                    # Global slice  use actual subdomain coverage extent
                    slices_global         = [slice(None)] * len(var_dims)
                    slices_global[ns_idx] = slice(gbl_r0, gbl_r1 + 1)
                    slices_global[ew_idx] = slice(gbl_c0, gbl_c1 + 1)

                    valid_mask = (var_data_crop != fill_value) & (~np.isnan(var_data_crop))
                    global_array = global_vars[var_name]['array']
                    global_array[tuple(slices_global)][valid_mask] = \
                        var_data_crop[valid_mask]

        # ----------------------------------------------------------------
        # 6. Build global xarray Dataset
        # ----------------------------------------------------------------
        # lat/lon as auxiliary coordinate variables on north_south/east_west
        global_coords = {
            'lat': xr.Variable(
                'north_south', global_lat.values,
                attrs=lat_attrs if lat_attrs else {
                    'units'         : 'degree_north',
                    'standard_name' : 'latitude',
                    'long_name'     : 'latitude',
                    'missing_value' : fill_value,
                    '_FillValue'    : fill_value,
                }
            ),
            'lon': xr.Variable(
                'east_west', global_lon.values,
                attrs=lon_attrs if lon_attrs else {
                    'units'         : 'degree_east',
                    'standard_name' : 'longitude',
                    'long_name'     : 'longitude',
                    'missing_value' : fill_value,
                    '_FillValue'    : fill_value,
                }
            ),
        }

        for dim_name, coord_vals in extra_dim_coords.items():
            global_coords[dim_name] = coord_vals

        global_data_vars = {}

        for var_name in vars_to_stitch:
            var_info = global_vars[var_name]
            global_data_vars[var_name] = xr.Variable(
                dims  = var_info['dims'],
                data  = var_info['array'],
                attrs = var_attrs[var_name]
            )

        for var_name in vars_to_keep:
            if var_name in kept_vars_data:
                global_data_vars[var_name] = xr.Variable(
                    dims  = kept_vars_dims[var_name],
                    data  = kept_vars_data[var_name],
                    attrs = kept_vars_attrs[var_name]
                )

        # ----------------------------------------------------------------
        # 7. Update global attributes for the stitched domain
        # ----------------------------------------------------------------
        global_file_attrs['SOUTH_WEST_CORNER_LAT'] = float(global_lat.values[-1])
        global_file_attrs['SOUTH_WEST_CORNER_LON'] = float(global_lon.values[0])

        global_ds = xr.Dataset(
            data_vars = global_data_vars,
            coords    = global_coords,
            attrs     = global_file_attrs
        )

        if new_dims is not None:
            global_ds = global_ds.rename(new_dims)

        # ----------------------------------------------------------------
        # 8. Write to netCDF
        # ----------------------------------------------------------------
        encoding = {
            var_name: {
                'zlib'      : True,
                'complevel' : 6,
                '_FillValue': fill_value,
                'dtype'     : 'float32',
            }
            for var_name in vars_to_stitch
        }

        global_ds.to_netcdf(output_file, encoding=encoding)
        global_ds.close()

        # delete subdomain files
        [os.remove(f) for f in files_to_delete if os.path.exists(f)]

    def decompose(self, indata, output_path):
        ''' decompose global domain to subdomains - parallel processing '''

        os.makedirs(output_path, exist_ok=True)
        # Ensure data is chunked
        if not indata.chunks:
            print("Chunking indata dataset...")
            indata = indata.chunk({'lat': 100, 'lon': 100})

        spatial_dims = {'lat', 'lon'}
        tasks = []
        for i, dom_name in enumerate(self.domains):
            print(f"Preparing domain {i+1}/{len(self.domains)}: {dom_name}")

            domain_mask = self.domain_masks == (i + 1)
            mask_computed = domain_mask.compute()
            lat_indices, lon_indices = mask_computed.values.nonzero()

            if len(lat_indices) == 0:
                print(f"  WARNING: No pixels for {dom_name}, skipping...")
                continue

            lat_min, lat_max = lat_indices.min(), lat_indices.max()
            lon_min, lon_max = lon_indices.min(), lon_indices.max()

            subset_mask = domain_mask.isel(
                lat=slice(lat_min, lat_max + 1),
                lon=slice(lon_min, lon_max + 1)
            )

            subset_vars = {}
            subset_coords = {}
            for var_name in indata.data_vars:
                var = indata[var_name]
                var_dims = set(var.dims)

                if spatial_dims.issubset(var_dims):
                    subset_var = var.isel(
                        lat=slice(lat_min, lat_max + 1),
                        lon=slice(lon_min, lon_max + 1)
                    )
                    subset_vars[var_name] = subset_var.where(subset_mask)
                elif not var_dims.intersection(spatial_dims):
                    subset_vars[var_name] = var
                else:
                    print(f"  WARNING: {var_name} has unusual dimensions {var.dims}, keeping as-is")
                    subset_vars[var_name] = var

            for coord_name in indata.coords:
                coord = indata.coords[coord_name]
                coord_dims = set(coord.dims) if coord.dims else set()
                if coord_name == 'lat':
                    subset_coords['lat'] = indata['lat'].isel(lat=slice(lat_min, lat_max + 1))
                elif coord_name == 'lon':
                    subset_coords['lon'] = indata['lon'].isel(lon=slice(lon_min, lon_max + 1))
                elif spatial_dims.issubset(coord_dims):
                    subset_coords[coord_name] = coord.isel(
                        lat=slice(lat_min, lat_max + 1),
                        lon=slice(lon_min, lon_max + 1)
                    )
                elif not coord_dims.intersection(spatial_dims):
                    subset_coords[coord_name] = coord

            subset_ds = xr.Dataset(subset_vars, coords=subset_coords, attrs=indata.attrs.copy())
            output_file = os.path.join(output_path, f'{dom_name}.nc')
            encoding = {var: {'zlib': True, 'complevel': 4}
                       for var in subset_ds.data_vars}

            # Create delayed task
            task = dask.delayed(subset_ds.to_netcdf)(output_file, encoding=encoding, compute=True)
            tasks.append(task)

        print(f"\nWriting {len(tasks)} subdomain files in parallel...")
        with ProgressBar():
            dask.compute(*tasks)

        print(f"\nDecomposition complete! {len(tasks)} files written to {output_path}")

    def decompose_ldtfile(self, ldt_filename):
        '''
        Loads LDT file, aligns domain masks, propagates missing values
        using nearest-neighbor, subsets, and restores missing LIS dimensions.
        '''
        print(f"Loading {ldt_filename}...")

        # Extract raw dimensions
        with nc.Dataset(ldt_filename, 'r') as src:
            # Save the exact dimensions and their sizes straight from the source file
            raw_dimensions = {name: dim.size for name, dim in src.dimensions.items()}

        # Open with xarray for processing
        ds = xr.open_dataset(ldt_filename, decode_cf=False)
        original_vars = list(ds.variables.keys())

        ns_size = ds.sizes['north_south']
        ew_size = ds.sizes['east_west']
        hymap_subdomains = np.zeros((ns_size, ew_size), dtype=int)

        landmask = ds['LANDMASK'].values
        hymap_subdomains[landmask == 1.0] = 1000

        domain_mask_vals = self.domain_masks.values

        for i, dom_name in enumerate(self.domains):
            print(f"Assigning initial domain {i+1}/{len(self.domains)}: {dom_name}")
            hymap_subdomains[(domain_mask_vals == (i + 1)) & (hymap_subdomains == 1000)] = i + 1

        # ---------------------------------------------------------
        # HYMAP-BASED ROUTING CRACK FILLER
        # ---------------------------------------------------------
        print("Performing hydrological routing assignment for cracks...")
        
        basin_mask = ds['HYMAP_basin_mask'].values
        flow_x_global = ds['HYMAP_flow_direction_x'].values
        flow_y_global = ds['HYMAP_flow_direction_y'].values

        # Find pixels that actually have a downstream flow direction (ignore -9999.0)
        valid_flow = (flow_x_global > 0) & (flow_y_global > 0) & (basin_mask > 0)
        
        # Convert Fortran 1-based indices to Python 0-based indices for the whole global grid
        target_x_py = np.full_like(flow_x_global, -1, dtype=int)
        target_y_py = np.full_like(flow_y_global, -1, dtype=int)
        
        target_x_py[valid_flow] = flow_x_global[valid_flow].astype(int) - 1
        target_y_py[valid_flow] = flow_y_global[valid_flow].astype(int) - 1

        # Iteratively assign crack pixels (1000) by looking at their downstream targets
        changed = True
        iteration = 0
        while changed and iteration < 100:  # Safety cap of 100 iterations
            changed = False
            iteration += 1
            
            # Find pixels that are still cracks (1000) AND have valid downstream flow
            crack_mask = (hymap_subdomains == 1000) & valid_flow
            
            if np.any(crack_mask):
                # Get the Y/X coordinates of these crack pixels
                crack_y, crack_x = np.where(crack_mask)
                
                # Look up their downstream targets
                tx = target_x_py[crack_y, crack_x]
                ty = target_y_py[crack_y, crack_x]
                
                # Find the current subdomain ID of those downstream targets
                target_domains = hymap_subdomains[ty, tx]
                
                # We only want to inherit if the downstream pixel is a definitively assigned subdomain
                # (i.e., >= 1 and <= number of domains)
                valid_targets = (target_domains >= 1) & (target_domains <= len(self.domains))
                
                if np.any(valid_targets):
                    # Filter down to the crack pixels that have valid targets
                    crack_y_update = crack_y[valid_targets]
                    crack_x_update = crack_x[valid_targets]
                    
                    # Inherit the downstream pixel's subdomain ID!
                    hymap_subdomains[crack_y_update, crack_x_update] = target_domains[valid_targets]
                    
                    changed = True
                    print(f"  -> Routing fill Iter {iteration}: Inherited {np.sum(valid_targets)} pixels.")

        print("Performing nearest neighbor assignment for unassigned land pixels...")
        unassigned_mask = hymap_subdomains == 1000
        valid_mask = (hymap_subdomains >= 1) & (hymap_subdomains <= len(self.domains))

        dist_background = np.ones_like(hymap_subdomains)
        dist_background[valid_mask] = 0

        distances, nearest_indices = distance_transform_edt(dist_background, return_indices=True)
        hymap_subdomains[unassigned_mask] = \
            hymap_subdomains[tuple(nearest_indices[:, unassigned_mask])]

        orig_sw_lat = ds.attrs.get('SOUTH_WEST_CORNER_LAT', -59.95)
        orig_sw_lon = ds.attrs.get('SOUTH_WEST_CORNER_LON', -179.95)
        dy = ds.attrs.get('DY', 0.1)
        dx = ds.attrs.get('DX', 0.1)

        # ---------------------------------------------------------
        # DOMAIN ASSIGNMENT SANITY CHECK
        # ---------------------------------------------------------
        print("\n" + "="*55)
        print("DOMAIN ASSIGNMENT SANITY CHECK")
        print("="*55)

        # 1. Total valid land pixels in the global file
        total_land = np.sum(landmask == 1.0)
        print(f"Total LANDMASK pixels (Global):       {total_land}")

        # 2. Total pixels successfully assigned to subdomains
        total_assigned = np.sum((hymap_subdomains >= 1) & (hymap_subdomains <= len(self.domains)))
        print(f"Total pixels assigned to Subdomains:  {total_assigned}")

        # 3. Check for leftover 'cracks'
        leftover_cracks = np.sum(hymap_subdomains == 1000)
        print(f"Leftover unassigned 'crack' pixels:   {leftover_cracks}")

        # 4. Check Routed vs Non-Routed (Antarctica/Deserts) remainder overlap
        routed_pixels = np.sum((landmask == 1.0) & (basin_mask > 0) & ~np.isnan(basin_mask))
        non_routed_pixels = total_land - routed_pixels
        
        # Pixels that got assigned to a subdomain but are NOT in the basin mask
        assigned_non_routed = np.sum(
            (hymap_subdomains >= 1) & ((basin_mask <= 0) | np.isnan(basin_mask))
        )      
        print(f"  -> Routed land (HyMAP active):      {routed_pixels}")
        print(f"  -> Non-routed land (e.g. deserts):  {non_routed_pixels}")
        print(f"  -> Assigned non-routed pixels:      {assigned_non_routed}")

        # Final Validation
        if total_land == total_assigned and leftover_cracks == 0 and non_routed_pixels == assigned_non_routed:
            print("✅ SUCCESS: All land perfectly partitioned! No cracks remain.")
        else:
            print("❌ WARNING: Domain partition mismatch detected! Check arrays.")
        print("="*55 + "\n")
        
        for i, dom_name in enumerate(self.domains):
            dom_id = i + 1
            print(f"Subsetting and saving domain {dom_id}: {dom_name}...")

            dom_mask = hymap_subdomains == dom_id
            if not np.any(dom_mask):
                print(f"Warning: No pixels mapped to {dom_name}. Skipping.")
                continue

            rows, cols = np.where(dom_mask)
            min_y, max_y = rows.min(), rows.max()
            min_x, max_x = cols.min(), cols.max()

            subset_ds = ds.isel(
                north_south=slice(min_y, max_y + 1),
                east_west=slice(min_x, max_x + 1)
            )

            if 'north_south_b' in ds.dims:
                subset_ds = subset_ds.isel(north_south_b=slice(min_y, max_y + 5))
            if 'east_west_b' in ds.dims:
                subset_ds = subset_ds.isel(east_west_b=slice(min_x, max_x + 5))

            cropped_mask = dom_mask[min_y:max_y + 1, min_x:max_x + 1]

            # 1. Update DOMAINMASK and LANDMASK safely
            orig_landmask = subset_ds['LANDMASK'].values == 1.0
            active_land_mask = cropped_mask & orig_landmask

            subset_ds['DOMAINMASK'].values = active_land_mask.astype(subset_ds['DOMAINMASK'].dtype)
            subset_ds['LANDMASK'].values = active_land_mask.astype(subset_ds['LANDMASK'].dtype)

            # ---------------------------------------------------------
            # 2. Mask ALL HyMAP routing variables to match the domain
            # ---------------------------------------------------------
            for var in subset_ds.data_vars:
                if var.startswith('HYMAP_'):
                    var_vals = subset_ds[var].values
                    fill_val = -9999.0

                    # np.where automatically broadcasts the 2D active_land_mask
                    subset_ds[var].values = np.where(
                        active_land_mask, var_vals, fill_val).astype(var_vals.dtype)

            # -------------------------
            # 3. Shift Flow Directions
            # -------------------------
            if 'HYMAP_flow_direction_x' in subset_ds.variables and \
               'HYMAP_flow_direction_y' in subset_ds.variables:
                flow_x = subset_ds['HYMAP_flow_direction_x'].values
                flow_y = subset_ds['HYMAP_flow_direction_y'].values

                # Identify valid flow vectors
                valid_mask_flow = (flow_x != -9.0) & (flow_x != -9999.0) & (~np.isnan(flow_x)) & \
                                  (flow_y != -9.0) & (flow_y != -9999.0) & (~np.isnan(flow_y))

                # Convert to local 1-based indices (Run this shift ONLY ONCE)
                flow_x_local = flow_x[valid_mask_flow] - min_x
                flow_y_local = flow_y[valid_mask_flow] - min_y

                # Convert to Python 0-based indices to safely check the arrays
                target_x_py = flow_x_local.astype(int) - 1
                target_y_py = flow_y_local.astype(int) - 1

                ew_len = max_x - min_x + 1
                ns_len = max_y - min_y + 1

                # 1. Identify targets strictly OUTSIDE the rectangular bounding box
                oob = (target_x_py < 0) | (target_x_py >= ew_len) | \
                      (target_y_py < 0) | (target_y_py >= ns_len)

                # 2. Identify targets INSIDE the bounding box, but masked out (dead pixels)
                target_is_dead = np.zeros_like(oob, dtype=bool)
                in_bounds = ~oob
                # Only check active_land_mask for indices that are safely in-bounds
                target_is_dead[in_bounds] = ~active_land_mask \
                    [target_y_py[in_bounds], target_x_py[in_bounds]]

                # If a river flows out-of-bounds OR into a dead pixel, sever it!
                needs_severing = oob | target_is_dead

                original_global_x = flow_x[valid_mask_flow]
                # 1. If it was already Missing (-9999.0), KEEP it Missing!
                is_missing = (original_global_x == -9999.0)
                flow_x_local[is_missing] = -9999.0
                flow_y_local[is_missing] = -9999.0

                # 2. If it was already an Ocean Outlet (-9.0), KEEP it an Outlet!
                is_ocean = (original_global_x == -9.0)
                flow_x_local[is_ocean] = -9.0
                flow_y_local[is_ocean] = -9.0

                # 3. If it was a REAL river ( > 0 ), but it flows OOB in this subdomain, sever it!
                is_active_river_severed = needs_severing & ~is_missing & ~is_ocean
                flow_x_local[is_active_river_severed] = -9.0
                flow_y_local[is_active_river_severed] = -9.0
                severed_count = np.sum(is_active_river_severed)
                if severed_count > 0:
                    print(f"  ⚠️ WARNING: {dom_name} original mask severed {severed_count} active river pixels!")

                # Map the corrected local indices back to the global arrays
                flow_x[valid_mask_flow] = flow_x_local
                flow_y[valid_mask_flow] = flow_y_local

                subset_ds['HYMAP_flow_direction_x'].values = flow_x
                subset_ds['HYMAP_flow_direction_y'].values = flow_y

            # ---------------------------------------------------------
            # 4. Prevent missing land_grid_area (HyMAP routing divisor)
            # ---------------------------------------------------------
            if 'land_grid_area' in subset_ds.variables:
                area_vals = subset_ds['land_grid_area'].values
                valid_area = (area_vals != -9999.0) & (~np.isnan(area_vals))
                if np.any(valid_area):
                    mean_area = np.mean(area_vals[valid_area])
                    area_vals[~valid_area] = mean_area
                    subset_ds['land_grid_area'].values = area_vals

            # Update corners
            new_sw_lat = np.float32(round(orig_sw_lat + (min_y * dy), 3))
            new_sw_lon = np.float32(round(orig_sw_lon + (min_x * dx), 3))
            subset_ds.attrs['SOUTH_WEST_CORNER_LAT'] = new_sw_lat
            subset_ds.attrs['SOUTH_WEST_CORNER_LON'] = new_sw_lon

            subset_ds = subset_ds[original_vars]

            encoding = {}
            for var in subset_ds.variables:
                encoding[var] = {'_FillValue': None}
                if var in subset_ds.data_vars:
                    encoding[var].update({'zlib': True, 'complevel': 4})

            out_file = f"{self.subdomain_path}lis_input_{dom_name}.nc"
            subset_ds.to_netcdf(out_file, format='NETCDF4', encoding=encoding)
            subset_ds.close()

            # Restore missing dimensions
            with nc.Dataset(out_file, 'a') as rootgrp:
                for dim_name, dim_size in raw_dimensions.items():
                    if dim_name not in rootgrp.dimensions:
                        rootgrp.createDimension(dim_name, dim_size)

            print(f"Saved -> {out_file}")

        ds.close()
        print("Decomposition completed successfully.")

if __name__ == "__main__":
    import argparse
    import yaml
    parser = argparse.ArgumentParser()
    parser.add_argument('-c', '--config_file', required=True, type=str, help='config file')
    parser.add_argument('-s', '--stitch', required=False, default=None, type=str,
                        help='stitch options: LISDA, FCST')
    parser.add_argument('-m', '--yyyymm', required=False, default=None, type=str,
                    help='month(s) YYYYMM comma-separated (e.g. 202603 or 202603,202604,202605)')
    parser.add_argument('-i', '--ic_yyyymm', required=False, default=None, type=str,
                        help='Initial condition month YYYYMM (e.g. 202601)')
    parser.add_argument('-n', '--nmme_model', required=False, default=None, type=str,
                        help='NMME model name (e.g. CanESM5)')
    args = parser.parse_args()
    with open(args.config_file, 'r', encoding="utf-8") as file:
        config = yaml.safe_load(file)

    hymap = HyMAPDomains(config['SETUP']['supplementarydir'] + '/hymap_domains/10km/')

    if args.stitch is not None:
        task_name = os.environ.get('SCRIPT_NAME')
        LOG_MSG = 'main/hymap_basins.py is stitching subdomains to global'
        logger_ = TaskLogger(task_name, os.getcwd(), LOG_MSG)
        if args.yyyymm:
            yyyymm_list = [ym.strip() for ym in args.yyyymm.split(',')]
            for ym in yyyymm_list:
                if not re.match(r'^\d{6}$', ym):
                    logger_.error(
                        f"Invalid YYYYMM format: '{ym}'. Expected 6-digit string like 202603.")
        else:
            logger_.error("YYYYMM list must be provided.")

        # loop through forecast months
        for yyyymm in yyyymm_list:
            for model_ in ['ROUTING', 'SURFACEMODEL']:
                if args.stitch.lower() == 'lisda':
                    INDIR = f'{config["SETUP"]["E2ESDIR"]}/lis_darun/restarts/'
                    OUTDIR = f'{config["SETUP"]["E2ESDIR"]}/lis_darun/output/{model_}/{yyyymm}/'
                    os.makedirs(OUTDIR, exist_ok=True)
                    file_list = sorted(glob.glob(
                        f'{INDIR}/{hymap.domains[0]}/{model_}/{yyyymm}/LIS_HIST_*nc'))
                    basenames = [os.path.basename(f) for f in file_list]
                    for _file in basenames:
                        OUTFILE = f'{OUTDIR}/{_file}'
                        logger_.info(OUTFILE, subtask=f'{model_}-{yyyymm}')
                        hymap.stitch_lis(INDIR, f'/{model_}/{yyyymm}/', _file, OUTFILE,
                                         [logger_, f'{model_}-{yyyymm}'])

                if args.stitch.lower() == 'fcst':
                    if not args.ic_yyyymm or not args.nmme_model:
                        logger_.error("For FCST, both --ic_yyyymm and --nmme_model must be provided.")
                        exit(1)

                    ic_yyyymm = args.ic_yyyymm
                    nmme_model = args.nmme_model
                    INDIR_BASE = f'{config["SETUP"]["E2ESDIR"]}/scratch/{ic_yyyymm}/lis_fcst'
                    OUTDIR = (f'{config["SETUP"]["E2ESDIR"]}/lis_fcst/{ic_yyyymm}/'
                              f'{nmme_model}/{model_}/{yyyymm}/')
                    os.makedirs(OUTDIR, exist_ok=True)

                    search_dir = f'{INDIR_BASE}/{hymap.domains[0]}/{ic_yyyymm}/{nmme_model}/{model_}/{yyyymm}'
                    file_list = sorted(glob.glob(f'{search_dir}/LIS_HIST_*nc'))
                    basenames = [os.path.basename(f) for f in file_list]

                    if not basenames:
                        logger_.info(f"No files found in {search_dir}. Skipping.")
                        continue

                    for _file in basenames:
                        OUTFILE = f'{OUTDIR}/{_file}'
                        logger_.info(OUTFILE, subtask=f'{nmme_model}-{model_}-{yyyymm}')
                        suffix = f'/{ic_yyyymm}/{nmme_model}/{model_}/{yyyymm}/'
                        hymap.stitch_lis(INDIR_BASE, suffix, _file, OUTFILE,
                                         [logger_, f'{model_}-{yyyymm}'])
