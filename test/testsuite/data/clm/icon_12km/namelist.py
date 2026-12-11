input_tclim = {
    'raw_data_t_clim_path': '',
    'raw_data_tclim_coarse': 'absolute_hadcrut3.nc',
    'raw_data_tclim_fine': 'CRU_T_SOIL_clim.nc',
    't_clim_buffer_file': 'tclim_buffer.nc',
    'it_cl_type': 2,
    'tcorr_lapse_rate': 0.0065,
    'tcorr_offset': 0
}

input_alb = {
    'ialb_type': 1,
    'raw_data_alb_path': '',
    'raw_data_alb_filename': 'alb_new.nc',
    'raw_data_alnid_filename': 'alnid_new.nc',
    'raw_data_aluvd_filename': 'aluvd_new.nc',
    'alb_buffer_file': 'alb_buffer.nc'
}

input_ndvi = {
    'raw_data_ndvi_path': '',
    'raw_data_ndvi_filename': 'NDVI_1998_2003.nc',
    'ndvi_buffer_file': 'ndvi_buffer.nc'
}

input_era = {
    'iera_type': 1,
    'raw_data_era_path': '',
    'raw_data_era_ORO': 'ERA5_ORO_1990.nc',
    'raw_data_era_T2M': 'ERA5_T2M_1990_2019.nc',
    'raw_data_era_SST': 'ERA5_SST_1990_2019.nc',
    'raw_data_era_SD': 'ERA5_SD_1990_2019.nc',
    'era_buffer_file': 'era_buffer.nc',
}

input_aot = {
    'iaot_type': 1,
    'raw_data_aot_path': '',
    'raw_data_aot_filename': 'aot_GACP_sea_salt_fixed.nc',
    'aot_buffer_file': 'aot_buffer.nc'
}
