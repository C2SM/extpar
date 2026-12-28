# Namelist Input {#namelist_input_for_extpar}

EXTPAR uses 3 types of namelists in order to determine in which way data is processed.

- Fortran namelists (`INPUT_`)
- Python dictionaries (`input_in namelist.py`)
- Fortran namelists written by Python scripts

Whereas for the Fortran namelists and the Python dictionaries the user can specify parameters and filenames, the Fortran namelists generated during runtime by the Python scripts do not allow any user interaction.

## Namelist files {#namelist_input_for_extpar_namelist_files}

| **Namelist file**    | **Purpose**                                                      | **Made by script**             | **Used by program**             |
| -------------------- | ---------------------------------------------------------------- | ------------------------------ | -----------------------------   |
| INPUT_grid_org       | define target grid type                                          | runscript                      | `extpar_consistency_check`, `extpar_aot_to_buffer`, `extpar_landuse_to_buffer`, `extpar_topo_to_buffer`, `extpar_cru_to_buffer`, `extpar_ndvi_to_buffer`, `extpar_soil_to_buffer`, `extpar_flake_to_buffer`, `extpar_isa_to_buffer`, `extpar_ahf_to_buffer`, `extpar_emiss_to_buffer`, `extpar_art_to_buffer` |
| INPUT_COSMO_GRID     | define target domain for COSMO grid                              | runscript                      | `extpar_consistency_check`, `extpar_aot_to_buffer`, `extpar_landuse_to_buffer`, `extpar_topo_to_buffer`, `extpar_cru_to_buffer`, `extpar_ndvi_to_buffer`, `extpar_soil_to_buffer`, `extpar_flake_to_buffer`, `extpar_isa_to_buffer`, `extpar_ahf_to_buffer`, `extpar_emiss_to_buffer`, `extpar_art_to_buffer` |
| INPUT_ICON_GRID      | define target domain for ICON grid                               | runscript                      | `extpar_consistency_check`, `extpar_aot_to_buffer`, `extpar_landuse_to_buffer`, `extpar_topo_to_buffer`, `extpar_cru_to_buffer`, `extpar_ndvi_to_buffer`, `extpar_soil_to_buffer`, `extpar_flake_to_buffer`, `extpar_isa_to_buffer`, `extpar_ahf_to_buffer`, `extpar_emiss_to_buffer` |
| INPUT_ORO            | settings for orography data                                      | runscript                      | `extpar_topo_to_buffer`           |
| INPUT_OROSMOOTH      | settings for orography smoothing                                 | runscript                      | `extpar_topo_to_buffer`           |
| INPUT_RADTOPO        | settings for generating topographical shading fields             | runscript                      | `extpar_topo_to_buffer`           |
| INPUT_SCALE_SEP      | settings to control scale separation for SSO an Z0 calculation   | runscript                      | `extpar_topo_to_buffer`           |
| INPUT_LU             | settings for landuse data                                        | runscript                      | `extpar_landuse_to_buffer`        |
| INPUT_AOT            | settings for aerosol data                                        | `extpar_aot_to_buffer`         | `extpar_aot_to_buffer`            |
| INPUT_ART            | settings for HWSD USDA data                                      | `extpar_art_to_buffer`          |                                   |
| INPUT_EDGAR          | settings for EDGAR data                                          | `extpar_edgar_to_buffer`        | `extpar_consistency_check`        |
| INPUT_GFASCLIM       | settings for GFASCLIM data                                       | `extpar_gfasclim_to_buffer`     | `extpar_consistency_check`        |
| INPUT_CDNC           | settings for cdnc data                                           | `extpar_cdnc_to_buffer`         | `extpar_consistency_check`        |
| INPUT_ERA            | settings for ERA data                                            | `extpar_era_to_buffer`          | `extpar_consistency_check`        |
| INPUT_CHECK          | settings for the consistency check                               | runscript                       | `extpar_consistency_check`        |
| INPUT_hiressoil | Multi-entry control for hiressoil aggregation (path, filename, varname, output per variable) | runscript / user | `extpar_hiressoil_to_buffer` |
| INPUT_HHS_KSAT, INPUT_HHS_ALFA, …, INPUT_HHS_CALA1, INPUT_HHS_SAND, INPUT_HHS_SILT, INPUT_HHS_CLAY | Single-entry HHS namelists (one variable each) | `extpar_hiressoil_to_buffer` (split) | `extpar_consistency_check` |

## Grid Definition {#namelist_input_for_extpar_grid_def}

The specification of the model type (COSMO or ICON) is done in the namelist file INPUT_grid_org, the detailed target grid description for the model domain has to be provided in the namelists files INPUT_COSMO_GRID or INPUT_ICON_GRID.

### General {#namelist_input_for_extpar_grid_def_general}

#### NAMELIST /grid_def/ (INPUT_grid_org) {#namelist-grid_def-input_grid_org .unnumbered}

The namelist /grid_def/ defines the target grid type and the filenames with the namelists of the detailed target grid definition.

| **Parameter**           | **Type**    | **Default**   | **Unit**   | **Description**                                                                 |
| ----------------------- | ----------- | ------------- | ---------- | ------------------------------------------------------------------------------- |
| igrid_type              | integer     |               |            | target grid type, 1 for ICON, 2 for COSMO                                       |
| domain_def_namelist     | character   |               |            | namelist file with domain definition                                            |
| domain_refinement       | character   |               |            | namelist file with domain refinement definition (e.g. for the ICON grid)        |

### ICON {#namelist_input_for_extpar_grid_def_icon}

#### NAMELIST /icon_grid_info/ (INPUT_ICON_GRID)  {#namelist-icon_grid_info-input_icon_grid .unnumbered}

The namelist /icon_grid_info/ specifies the filenames and the directory of the Icon grid files with the coordinates of the Icon grid.

| **Parameter**          | **Type**               | **Default**   | **Unit**   | **Description**                                                                 |
| ---------------------- | ---------------------- | ------------- | ---------- | ------------------------------------------------------------------------------- |
| icon_grid_dir          | character              |               |            | path to directory which contains the ICON grid file with the coordinates        |
| icon_grid_nc_file      | character (max_dom)    |               |            | filename of the ICON grid file with the coordinates                             |

### COSMO {#namelist_input_for_extpar_grid_def_cosmo}

#### NAMELIST /lmgrid/ (INPUT_COSMO_GRID)  {#namelist-lmgrid-input_cosmo_grid .unnumbered}

The COSMO grid is defined by a rotated latlon-grid.

| **Parameter**   | **Type**   | **Default**   | **Unit**   | **Description**                                                                 |
| --------------- | ---------- | ------------- | ---------- | --------------------------------------------------------------------------------|
| pollon          | real       | -170.         | deg        | longitude of the rotated north pole (in degrees, $E>0$)                         |
| pollat          | real       | 32.5          | deg        | latitude of the rotated north pole (in degrees, $N>0$)                          |
| polgam          | real       | 0\.           | deg        | longitude (in the rotated system) of the geographical north pole                |
| dlon            | real       | 0.08          | deg        | grid point distance in zonal direction (in degrees)                             |
| dlat            | real       | 0.08          | deg        | grid point distance in meridional direction (in degrees)                        |
| startlon_tot    | real       | -1.252        | deg        | transformed longitude of the lower left grid point of the total domain (in degrees, $E>0$) |
| startlat_tot    | real       | -7.972        | deg        | transformed latitude of the lower left grid point of the total domain (in degrees, $N>0$) |
| ie_tot          | integer    | 51            |            | number of grid points in zonal direction                                        |
| je_tot          | integer    | 51            |            | number of grid points in meridional direction                                   |
| ke_tot          | integer    | 0             |            | number of grid points in vertical direction                                     |

## Orography {#namelist_input_for_extpar_orography}

### NAMELIST /oro_runcontrol/ (INPUT_ORO) {#namelist-oro_runcontrol-input_oro .unnumbered}

| **Parameter**    | **Type**   | **Default**   | **Unit**   | **Description**                                                                 |
| ---------------- | ---------- | ------------- | ---------- | ------------------------------------------------------------------------------- |
| lcompute_sgsl    | logical    | .false.       |            | switch to activate subgrid-slope calculation                                    |

### NAMELIST /orography_raw_data/ (INPUT_ORO) {#namelist-orography_raw_data-input_oro .unnumbered}

| **Parameter**                | **Type**    | **Default**                        | **Unit**   | **Description**                                                                 |
| ---------------------------- | ----------- | ---------------------------------- | ---------- | --------------------------------------------------------------------------------|
| itopo_type                   | integer     |                                    |            | switch to choose an orography raw data set <br> 1: GLOBE <br> 2: ASTER <br> 3: MERIT/REMA <br> 4: Copernicus      |
| lsso_param                   | logical     |                                    |            | switch to choose if SSO parameters should be generated or not                   |
| raw_data_orography_path      | character   |                                    |            | path to orography raw data                                                      |
| ntiles_column                | integer     | GLOBE: 4 ASTER, MERIT/REMA: x      |            | number of tile columns of desired region                                        |
| ntiles_row                   | integer     | GLOBE: 4 ASTER, MERIT/REMA: x      |            | number of tile rows of desired region                                           |
| topo_files                   | character   |                                    |            | filenames of GLOBE (16 tiles) / ASTER (240 tiles)/ MERIT/REMA (72 tiles) raw data sets |
| lsubtract_mean_slope         | logical     | .FALSE. for operational NWP-ICON   |            | treatment of mean slope in computation of SSO parameters for ICON               |

### NAMELIST /orography_io_extpar/ (INPUT_ORO) {#namelist-orography_io_extpar-input_oro .unnumbered}

| **Parameter**             | **Type**    | **Default**   | **Unit**   | **Description**                                                                 |
| ------------------------- | ----------- | ------------- | ---------- | --------------------------------------------------------------------------------|
| orography_buffer_file     | character   |               |            | name for orography buffer file                                                  |
| orography_output_file     | character   |               |            | name for orography output file                                                  |

### NAMELIST /sgsl_io_extpar/ (INPUT_ORO) {#namelist-sgsl_io_extpar-input_oro .unnumbered}

| **Parameter**   | **Type**    | **Default**   | **Unit**   | **Description**                                                                 |
| --------------- | ----------- | ------------- | ---------- | --------------------------------------------------------------------------------|
| lpreproc_oro    | logical     | .false.       |            | read S_ORO from existing NetCDF (.false.) or preprocess from raw topography datasets (.true.) |
| sgsl_files      | character   |               |            | filenames of raw data tiles to be used S_ORO_A10 to S_ORO_P10 (GLOBE) or S_ORO_T001 to S_ORO_T240 |

### DICT `input_oro` (namelist.py)

The entries are only used by the Python module `extpar_radtopo_to_buffer` (`iradtopo_type` 2 and 3) and correspond to the ones in `INPUT_ORO` above.

| **Parameter**             | **Type**    | **Default**   | **Unit**   | **Description**                                                                 |
| ------------------------- | ----------- | ------------- | ---------- | --------------------------------------------------------------------------------|
| itopo_type                | integer     |               |            | switch to choose an orography raw data set (same as `itopo_type` in `/orography_raw_data/`) <br> 1: GLOBE <br> 2: ASTER <br> 3: MERIT/REMA <br> 4: Copernicus <br> GLOBE is not supported for `iradtopo_type` = 3 |
| orography_buffer_file     | character   |               |            | name of orography buffer file (same as `orography_buffer_file` in `/orography_io_extpar/`), from which the grid-scale topography is read, only used for `iradtopo_type` = 2 |
| raw_data_path             | character   |               |            | path to orography raw data (same as `raw_data_orography_path` in `/orography_raw_data/`), only used for `iradtopo_type` = 3 |

### NAMELIST /orography_smoothing/ (INPUT_OROSMOOTH) {#namelist-orography_smoothing-input_orosmooth .unnumbered}

| **Parameter**     | **Type**   | **Default**   | **Unit**   | **Description**                                                                 |
| ----------------- | ---------- | ------------- | ---------- | --------------------------------------------------------------------------------|
| lfilter_oro       | logical    | FALSE         |            | **Cosmo-only:** switch for orogaphy smoothing                                   |
| ilow_pass_oro     | integer    | 0             |            | type of orogaphy smoothing and stencil width                                    |
| numfilt_oro       | integer    | 1             |            | number of filter applications                                                   |
| eps_filter        | real       | 10            |            | smoothing parameter ("strength" of the filtering)                               |
| ifill_valley      | integer    | 1             |            | fill valleys before or after oro smoothing (1: before, 2: after)                |
| rfill_valley      | real       | 0             | m          | mask for valley filling (threshold value)                                       |
| ilow_pass_xso     | integer    | 1             |            | type of orogaphy eXtra SmOothing and stencil width (for steep orography)        |
| numfilt_xso       | integer    | 1             |            | number of applications of the eXtra filter                                      |
| lxso_first        | logical    | FALSE         |            | eXtra SmOothing before or after orography smoothing (TRUE/FALSE)                |
| rxso_mask         | real       | 0             | m          | mask for eXtra SmOothing (threshold value)                                      |

### NAMELIST /radtopo/ (INPUT_RADTOPO) {#namelist-radtopo-input_radtopo .unnumbered}

| **Parameter**    | **Type**   | **Default**   | **Unit**   | **Description**                                                                 |
| ---------------- | ---------- | ------------- | ---------- | ------------------------------------------------------------------------------- |
| lradtopo         | logical    |               |            | Switch for radiation corrected topography parameters. Not recommended to use if orographical smoothing is false and smoothing is performed in Int2lm later, because of resulting inconsistencies. |
| iradtopo_type    | integer    | 1             | -          | **Icon-only:** Radiation topography type: 1 old Fortran algorithm, 2: new ray-tracing based algorithm, 3: sub-grid ray-tracing based algorithm. |
| nhori            | integer    | 24            |            | Number of horizon angles                                                        |
| radius           | integer    | 40000         | m          | **Icon-only:** Radial distance considered for computation of horizon            |
| min_circ_cov     | integer    | 1             | -          | **Icon-only:** Number of gridcells to be skipped at circumference of circle. A value of 1 considers all points, whereas a value of 5 only consider every fifth point at the circumference. Note that the effect of this switch is dependent on the resolution of the grid as well on the radius choosen. |
| max_missing      | real       | 0.9           | -          | **Icon-only:** Upper limit for fraction of missingness for the horizon parameter. Grid-cells with values above will be set to 0. |
| itype_scaling    | integer    | 2             | -          | **Icon-only:** Power of the scaling factor *SIN(horizon-angle)* applied to the geometric skyview factor to account for the anisotropic nature of longwave radiation. |
| radtopo_buffer_file | character | 'radtopo_buffer.nc' |   | **Icon-only:** Name of the buffer file with the radiation topography parameters computed by the Python module `extpar_radtopo_to_buffer` (`iradtopo_type` 2 and 3). |

### DICT `input_radtopo` (namelist.py)

Depending on `iradtopo_type`, the radiation topography parameters are computed either by a Fortran or a Python routine. This is why a dictionary-style radtopo namelist is also provided. The entries `lradtopo`, `iradtopo_type`, `nhori`, `radius`, `itype_scaling` and `radtopo_buffer_file` are identical to the ones in `NAMELIST /radtopo/` above. The following entry is only used by the Python module `extpar_radtopo_to_buffer`:

| **Parameter**    | **Type**   | **Default**   | **Unit**   | **Description**                                                                 |
| ---------------- | ---------- | ------------- | ---------- | ------------------------------------------------------------------------------- |
| num_nodes        | integer    | 7             | -          | **Icon-only:** Number of total interpolation nodes for sub-grid direct shortwave radiation correction factors (only used for `iradtopo_type` = 3, minimal value: 5). |

### NAMELIST /scale_separated_raw_data/ (INPUT_SCALE_SEP) {#namelist-scale_separated_raw_data-input_scale_sep .unnumbered}

| **Parameter**                 | **Type**    | **Default**   | **Unit**   | **Description**                                                                 |
| ----------------------------- | ----------- | ------------- | ---------- | --------------------------------------------------------------------------------|
| lscale_separation             | logical     |               |            | Switch for scale separation. It can only be used in combination with GLOBE as raw data set. |
| raw_data_scale_sep_path       | character   |               |            | path to 3 km filtered topography                                                |
| scale_sep_files               | character   |               |            | filename of 3 km filtered topography                                            |

## Land Use Data {#namelist_input_for_extpar_lu}

### NAMELIST `/lu_raw_data/` (INPUT_LU)

| **Parameter**             | **Type**   | **Default** | **Unit** | **Description** |
|---------------------------|-----------|------------|---------|----------------|
| `raw_data_lu_path`       | character |            |         | path to land use data |
| `raw_data_lu_filename`   | character |            |         | filename of land use raw data |
| `i_landuse_data`         | integer   |            |         | switch to choose a land use raw data set: <br> 1: Globcover2009 <br> 2: GLC2000 <br> 3: GLCC <br> 5: ESA CCI-LC <br> 6: Ecoclimap-SG |
| `l_use_corine`          | logical   | .false.    |         | switch to use Corine land use dataset; only possible if `i_landuse_data = 1` |
| `ilookup_table_lu`       | integer   |            |         | switch to choose a lookup table:<br> - GLC2000 and GLCC:<br> 1: operational settings of GME (Ritter, 2007) <br> 2: operational settings of COSMO (Heise, 2005) <br> 3: experimental setting, analogous to lookup tables of ECOCLIMAP (Asensio 2010) <br> - GLOBCOVER 2009:<br>  1: operational settings (Asensio, 2011) <br> 2: experimental settings, analogous to lookup tables of ECOCLIMAP (Asensio 2010) <br> - ESA CCI-LC: <br> 1: experimental settings (Helmert, 2019) <br> - Ecoclimap-SG: <br> 1: Globcover analogue with added LCZs from Oke |
| `ntiles_globcover`       | integer   | 6          |         | number of tiles for GLOBCOVER data |
| `ncolumn_tiles`          | integer   |            |         | number of columns in tile matrix |
| `l_terra_urb`           | logical   | .false.    |         | switch to use TERRA-URB (see [TERRA-URB](#terra_urb)); only possible if `i_landuse_data = 6` |

### NAMELIST `/glcc_raw_data/` (INPUT_LU)

| **Parameter**             | **Type**   | **Default** | **Unit** | **Description** |
|---------------------------|-----------|------------|---------|----------------|
| `raw_data_glcc_path`     | character |            |         | path to GLCC data |
| `raw_data_glcc_filename` | character |            |         | filename of GLCC raw data |
| `ilookup_table_glcc`     | integer   |            |         | switch to choose a lookup table: <br> 1: operational settings of GME (Ritter, 2007) <br> 2: operational settings of COSMO (Heise, 2005) <br> 3: experimental setting, analogous to lookup tables of ECOCLIMAP (Asensio 2010) |

### NAMELIST `/glcc_io_extpar/` (INPUT_LU)

| **Parameter**            | **Type**   | **Default** | **Unit** | **Description** |
|--------------------------|-----------|------------|---------|----------------|
| `glcc_buffer_file`       | character |            |         | name for GLCC buffer file |

## Climatological 2m Temperature {#namelist_input_for_extpar_cru}

### DICT `input_tclim` (namelist.py)

| **Parameter**                  | **Type**   | **Default** | **Unit** | **Description** |
|---------------------------------|-----------|------------|---------|----------------|
| `raw_data_t_clim_path`         | character |            |         | path to T2m climatology data |
| `raw_data_t_clim_coarse`       | character |            |         | filename of coarse T2m climatology data |
| `raw_data_t_clim_fine`         | character |            |         | filename of fine T2m climatology data |
| `it_cl_type`                   | integer   |            |         | switch to choose between the <br> 1: Aggregates the fine data over land, sea points are not considered. No lapse rate correction of soil temperature based on difference between CRU and ICON model topography <br> 2: Aggregates the coarse data over sea and the fine data over land. Lapse rate correction takes place (lapse rate and additional temperature offset can be specified with `tcorr_lapse_rate` and `tcorr_offset`). |
| `tcorr_lapse_rate`             | real      | 0.0065     |         | Lapse rate used for correction of the climatological 2m temperature. **Only available for `it_cl_type=2`** |
| `tcorr_offset`                 | real      | 0.0        |         | Offset used for correction of the climatological 2m temperature. **Only available for `it_cl_type=2`** |
| `t_clim_buffer_file`           | character |            |         | name for T_clim buffer file |

## NDVI Data

### DICT `input_ndvi` (namelist.py)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `raw_data_ndvi_path` | character | | | Path to NDVI raw data |
| `raw_data_ndvi_filename` | character | | | Filename of NDVI raw data |
| `ndvi_buffer_file` | character | | | Name for NDVI buffer file |

## EDGAR Data

### DICT `input_edgar` (namelist.py)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `raw_data_edgar_path` | character | | | Path to EDGAR raw data |
| `raw_data_edgar_filename_bc` | character | | | Filename of EDGAR black carbon raw data |
| `raw_data_edgar_filename_oc` | character | | | Filename of EDGAR organic carbon raw data |
| `raw_data_edgar_filename_so2` | character | | | Filename of EDGAR sulfur dioxide raw data |
| `raw_data_edgar_filename_nh3` | character | | | Filename of EDGAR ammonia raw data |
| `raw_data_edgar_filename_nox` | character | | | Filename of EDGAR nitrogen oxides raw data |

## GFASCLIM Data

### DICT `input_gfasclim` (namelist.py)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `raw_data_gfasclim_path`     | character | | | Path to GFASCLIM raw data |
| `raw_data_gfasclim_filename` | character | | | Filename of GFASCLIM raw data |

## CDNC Data

### DICT `input_cdnc` (namelist.py)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `raw_data_cdnc_path` | character | | | Path to CDNC raw data |
| `raw_data_cdnc_filename` | character | | | Filename of CDNC raw data |
| `icdnc_type` | integer | 1 | | type of used CDNC data source <br> 1: MODIS Q06 <br> 2: MODIS G18 <br> 3: MODIS BR17 |

## Aerosol Optical Thickness Data

### DICT `input_aot` (namelist.py)

| **Parameter**           | **Type**  | **Default** | **Unit** | **Description**                                      |
|-------------------------|-----------|-------------|----------|------------------------------------------------------|
| `raw_data_isa_path`     | character |             |          | path to AOT raw data                                 |
| `raw_data_isa_filename` | character |             |          | filename of AOT raw data                             |
| `iaot_type`             | integer   |             |          | type of used AOT data source <br> 1: Tegen <br> 2: AeroCom |
| `aot_buffer_file`       | character |             |          | name for AOT buffer file                             |

## ART Data

### DICT `input_art` (namelist.py)

| **Parameter**           | **Type**  | **Default** | **Unit** | **Description**                                      |
|-------------------------|-----------|-------------|----------|------------------------------------------------------|
| `raw_data_art_path`     | character |             |          | path to ART raw data                                 |
| `raw_data_art_filename` | character |             |          | filename of ART raw data                             |
| `art_buffer_file`       | character |             |          | name for ART buffer file                             |

### NAMELIST `/art_nml/` (`INPUT_ART`)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `art_buffer_file` | character | | | name for art buffer file |

## Soil Data

### NAMELIST `/soil_raw_data/` (`INPUT_SOIL`)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `isoil_data` | integer | | | Switch to choose between raw soil data <br> 1: FAO <br> 2: HWSD v1.1 <br> 3: HWSD v1.1 with Terra mapping <br> 4: HWSD v2.0 with Terra mapping |
| `raw_data_soil_path` | character | | | Path to soil raw data |
| `raw_data_soil_filename` | character | | | Filename of soil raw data |

### NAMELIST `/soil_io_extpar/` (`INPUT_SOIL`)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `soil_buffer_file` | character | | | Name for soil buffer file |
| `soil_buffer_file_consistent` | character | | | Name for soil buffer file after consistency check |
| `soil_output_file_consistent` | character | | | Name for soil output file after consistency check |

### NAMELIST `/HWSD_index_files/` (`INPUT_SOIL`)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `path_HWSD_index_files` | character | | | Path to HWSD lookup tables |
| `lookup_table_HWSD` | character | | | Lookup table to convert soil type index from global to TERRA soil type |
| `HWSD_data` | character | | | Lookup table for sand, silt, clay, organic carbon, and bulk density (topsoil) |
| `HWSD_data_extpar` | character | | | Parameter for development purposes |


### NAMELIST `/hiressoil_nml/` (`INPUT_hiressoil`)

The file may contain **one or more** successive namelist groups. Each group must be closed with `/`.

| **Parameter** | **Type** | **Default** | **Unit** | **Description** |
|---------------|----------|-------------|----------|-----------------|
| `raw_data_hiressoil_path` | character | | | Path to directory of the raw 250 m NetCDF file |
| `raw_data_hiressoil_filename` | character | | | Filename of the raw NetCDF file |
| `raw_data_hiressoil_varname` | character | | | NetCDF variable name to aggregate |
| `hiressoil_output_file` | character | | | Output buffer filename (also used to derive `INPUT_HHS_*` suffix) |

**Example (excerpt):**

```fortran
&hiressoil_nml
  raw_data_hiressoil_path     = './',
  raw_data_hiressoil_filename = 'Ksat_M_250m_TOPSOIL.nc',
  raw_data_hiressoil_varname  = 'Ksat',
  hiressoil_output_file       = 'KSAT_extpar_ICON_hiressoil.nc'
/

&hiressoil_nml
  raw_data_hiressoil_path     = '/path/to/soil/',
  raw_data_hiressoil_filename = 'cala1_0-30cm_weightedMeanScaled_global_harmonized_rechunked.nc',
  raw_data_hiressoil_varname  = 'cala1',
  hiressoil_output_file       = 'CALA1_extpar_ICON_hiressoil.nc'
/

&hiressoil_nml
  raw_data_hiressoil_path     = '/path/to/soil/',
  raw_data_hiressoil_filename = 'sand_0-30cm_weightedMeanScaled_global_harmonized.nc',
  raw_data_hiressoil_varname  = 'sand',
  hiressoil_output_file       = 'SAND_extpar_ICON_hiressoil.nc'
/

&hiressoil_nml
  raw_data_hiressoil_path     = '/path/to/soil/',
  raw_data_hiressoil_filename = 'silt_0-30cm_weightedMeanScaled_global_harmonized.nc',
  raw_data_hiressoil_varname  = 'silt',
  hiressoil_output_file       = 'SILT_extpar_ICON_hiressoil.nc'
/

&hiressoil_nml
  raw_data_hiressoil_path     = '/path/to/soil/',
  raw_data_hiressoil_filename = 'clay_0-30cm_weightedMeanScaled_global_harmonized.nc',
  raw_data_hiressoil_varname  = 'clay',
  hiressoil_output_file       = 'CLAY_extpar_ICON_hiressoil.nc'
/
```

**Typical full set** in one `INPUT_hiressoil` may include: KSAT, ALFA, N, WCPF2, WCPF42, WCRES, WCSAT, ZROCG, CALA0, CALA1, **SAND, SILT, CLAY** (13 entries).

**Notes:**

- The program splits `INPUT_hiressoil` into `INPUT_HHS_<SUFFIX>` files for the consistency check.  
- Presence of `INPUT_HHS_*` in the consistency-check working directory enables the corresponding HHS field.  
- Ensure the last namelist group ends with `/`.  
- Texture layers (sand, silt, clay) use the same generic aggregation as hydraulic/thermal fields


## Freshwater Lake Data

### NAMELIST `/flake_raw_data/` (`INPUT_FLAKE`)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `raw_data_flake_path` | character | | | Path to flake raw data |
| `raw_data_flake_filename` | character | | | Filename of flake raw data |

### NAMELIST `/flake_io_extpar/` (`INPUT_FLAKE`)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `flake_buffer_file` | character | | | Name for flake buffer file |

## Albedo Data

### DICT `input_alb` (namelist.py)

| Parameter | Type | Default | Unit | Description |
|-----------|------|---------|------|-------------|
| `raw_data_alb_path` | character | | | Path to raw albedo data |
| `raw_data_alb_filename` | character | | | Filename of raw albedo data |
| `raw_data_alnid_filename` | character | | | Filename of raw NIR-albedo data |
| `raw_data_aluvd_filename` | character | | | Filename of raw UV-albedo data |
| `ialb_type` | integer | | | Switch to choose albedo type <br> 1: total albedo <br> 2: soil albedo <br> 3: as 1 without NI and UV fields |
| `alb_buffer_file` | character | | | Name for albedo buffer file |


## ISA Data {#namelist_input_for_extpar_isa}

### DICT `input_isa` (namelist.py)

| **Parameter**             | **Type**    | **Default** | **Unit** | **Description**                          |
|--------------------------|------------|------------|---------|------------------------------------------|
| `raw_data_isa_path`      | character  |            |         | path to ISA raw data                    |
| `raw_data_isa_filename`  | character  |            |         | filename of ISA raw data                |
| `isa_type`               | integer    |            |         | type of used ISA data source            |
| `isa_buffer_file`        | character  |            |         | name for ISA buffer file                |

## AHF Data {#namelist_input_for_extpar_ahf}

### DICT `input_ahf` (namelist.py)

| **Parameter**             | **Type**    | **Default** | **Unit** | **Description**                          |
|--------------------------|------------|------------|---------|------------------------------------------|
| `raw_data_ahf_path`      | character  |            |         | path to AHF raw data                    |
| `raw_data_ahf_filename`  | character  |            |         | filename of AHF raw data                |
| `iahf_type`              | integer    |            |         | type of used AHF data source            |
| `ahf_buffer_file`        | character  |            |         | name for AHF buffer file                |

## Emissivity Parameter {#namelist_input_for_extpar_emissivity}

### DICT `input_emiss` (namelist.py)

| **Parameter**             | **Type**    | **Default** | **Unit** | **Description**                          |
|--------------------------|------------|------------|---------|------------------------------------------|
| `iemiss_type`            | integer    |            |         | switch to choose between <br> 1: full-range <br> 2: long-wave emissivity data |
| `raw_data_emiss_path`    | character  |            |         | path to emissivity parameter raw data   |
| `raw_data_emiss_filename`| character  |            |         | filenames of emissivity raw data        |
| `emiss_buffer_file`      | character  |            |         | name for emissivity parameter buffer file |

## ERA Parameter {#namelist_input_for_extpar_era}

### DICT `input_era` (namelist.py)

| **Parameter**           | **Type**   | **Default** | **Unit** | **Description** |
|-------------------------|-----------|------------|---------|----------------|
| `iera_type`            | integer   |            |         | type of ERA climatology <br> 1: ERA5 <br> 2: ERA-I |
| `raw_data_era_path`    | character |            |         | path to ERA raw data |
| `raw_data_era_ORO`     | character |            |         | filenames of ERA ORO raw data |
| `raw_data_era_SD`      | character |            |         | filenames of ERA SD raw data |
| `raw_data_era_T2M`     | character |            |         | filenames of ERA T2M raw data |
| `raw_data_era_SST`     | character |            |         | filenames of ERA SST raw data |
| `era_buffer_file`      | character |            |         | name for ERA parameter buffer file |

## Consistency Check {#namelist_input_for_extpar_consistency_check}

### NAMELIST `/extpar_consistency_check_io/` (INPUT_CHECK)

| **Parameter**            | **Type**  | **Default**| **Unit**| **Description** |
|--------------------------|-----------|------------|---------|----------------|
| `l_use_array_cache`      | flag      | F          |         | flag indicating whether mmap-caching is used (reduces memory consumption but increases runtime) |
| `netcdf_output_filename` | character |            |         | filename for NetCDF output |
| `i_lsm_data`             | integer   |            |         | integer switch to choose if an external land-sea mask is desired <br> 0: no <br> 1: use external land-sea mask |
| `land_sea_mask_file`     | character |            |         | name of the file used as the external land-sea mask |
| `number_special_points`  | integer   |            |         | number of points that should be treated specially (max value: 3, choose 0 if not needed) |
| `lwrite_netcdf`          | logical   | T          |         | flag indicating whether NetCDF output for COSMO grid is desired |
| `tile_mode`              | integer   | 0          |         | if activated (`tile_mode=1`), process output for ICON tile structure |
| `lflake_correction`      | logical   | T          |         | if activated, `fr_lake` values of grid points next to the ocean are set to ocean values, and the lake depth value is set to undefined (default in EXTPAR version 4.0, but not in DWD EXTPAR version 2.10) |
| `l_use_art`              | logical   | F          |         | flag indicating whether art processing to be done |

### NAMELIST `/special_points/` (INPUT_SP_1)
Modifications for **Falkenberg**.

| **Parameter**    | **Type** | **Default** | **Unit**   | **Description** |
|-----------------|---------|------------|-----------|----------------|
| `lon_geo_sp`   | real    | 14.115     | deg east  | longitude coordinate of the special point |
| `lat_geo_sp`   | real    | 52.156     | deg north | latitude coordinate of the special point |
| `soiltype_sp`  | real    | 3.0        | -         | soil type of the special point |
| `z0_sp`        | real    | 0.03       | m         | roughness length of the special point |
| `rootdp_sp`    | real    | 0.6        | m         | rooting depth of the special point |
| `plcovmn_sp`   | real    | 0.55       | 1         | plant cover minimum of the special point |
| `plcovmx_sp`   | real    | 0.8        | 1         | plant cover maximum of the special point |
| `laimn_sp`     | real    | 0.5        | 1         | leaf area index minimum of the special point |
| `laimx_sp`     | real    | 2.5        | 1         | leaf area index maximum of the special point |
| `for_d_sp`     | real    |            | 1         | ground fraction covered by deciduous forest at the special point |
| `for_e_sp`     | real    |            | 1         | ground fraction covered by evergreen forest at the special point |
| `fr_land_sp`   | real    |            | 1         | fraction land cover of the special point |

### NAMELIST `/special_points/` (INPUT_SP_2)
Modifications for **Waldstation**.

| **Parameter**    | **Type** | **Default** | **Unit**   | **Description** |
|-----------------|---------|------------|-----------|----------------|
| `lon_geo_sp`   | real    | 13.954     | deg east  | longitude coordinate of the special point |
| `lat_geo_sp`   | real    | 52.186     | deg north | latitude coordinate of the special point |
| `soiltype_sp`  | real    | 3.0        | -         | soil type of the special point |
| `z0_sp`        | real    | 0.78       | m         | roughness length of the special point |
| `rootdp_sp`    | real    | 0.6        | m         | rooting depth of the special point |
| `plcovmn_sp`   | real    | 0.79       | 1         | plant cover minimum of the special point |
| `plcovmx_sp`   | real    | 0.81       | 1         | plant cover maximum of the special point |
| `laimn_sp`     | real    | 3.0        | 1         | leaf area index minimum of the special point |
| `laimx_sp`     | real    | 4.0        | 1         | leaf area index maximum of the special point |
| `for_d_sp`     | real    |            | 1         | ground fraction covered by deciduous forest at the special point |
| `for_e_sp`     | real    |            | 1         | ground fraction covered by evergreen forest at the special point |
| `fr_land_sp`   | real    |            | 1         | fraction land cover of the special point |


