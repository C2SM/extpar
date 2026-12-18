#!/usr/bin/env python3
import logging
import os
from time import perf_counter
import sys
import numpy as np
import xarray as xr

from namelist import input_radtopo as iradtopo
from namelist import input_oro as ioro

if (not iradtopo["lradtopo"]) or (iradtopo.get("iradtopo_type", 1) == 1):
    sys.exit()

import horayzon_extpar as hray

# extpar modules from lib
try:
    from extpar.lib import (
        utilities as utils,
        grid_def,
        buffer,
        metadata,
        fortran_namelist,
        radtopo,
    )
except ImportError:
    import utilities as utils
    import grid_def
    import buffer
    import metadata
    import fortran_namelist
    import radtopo

# initialize logger (redirect C++ output to logging file)
log_file = 'extpar_radtopo_to_buffer.log'
open(log_file, 'w').close()
logging.basicConfig(filename=log_file,
                    level=logging.INFO,
                    format='%(message)s',
                    filemode='a')
sys.stdout.flush()
sys.stderr.flush()
log_fd = os.open(log_file, os.O_WRONLY | os.O_APPEND)
os.dup2(log_fd, sys.stdout.fileno())
os.dup2(log_fd, sys.stderr.fileno())
os.close(log_fd)

logging.info('============= start extpar_radtopo_to_buffer ======')
logging.info('')

#--------------------------------------------------------------------------
#--------------------------------------------------------------------------
logging.info('')
logging.info('============= init variables from namelist =====')
logging.info('')

igrid_type, grid_namelist = utils.check_gridtype('INPUT_grid_org')

if (igrid_type == 1):
    path_to_grid = \
        fortran_namelist.read_variable(grid_namelist,
                                       'icon_grid_dir',
                                       str)

    icon_grid = \
        fortran_namelist.read_variable(grid_namelist,
                                       'icon_grid_nc_file',
                                       str)

    icon_grid = utils.clean_path(path_to_grid, icon_grid)

    tg = grid_def.IconGrid(icon_grid)

else:
    error_message = "RADTOPO with HORAYZON only works with ICON"
    logging.error(error_message)
    raise ValueError(error_message)

topo_data_set = {1: "GLOBE", 2: "ASTER", 3: "MERIT", 4: "COPERNICUS"}

if iradtopo["nhori"] < 4:
    error_message = "Minimal allowed value for 'nhori' is 4"
    logging.error(error_message)
    raise ValueError(error_message)

#--------------------------------------------------------------------------
# Compute radiation-topography parameters on grid-scale
#--------------------------------------------------------------------------
if iradtopo["iradtopo_type"] == 2:

    # Settings (hard-coded)
    refine_factor = 10  # [-]
    ray_offset_factor = 2.5  # [-] (offset needed for robust ray casting)
    horizon_acc = 0.125  # horizon accuracy [deg]
    elev_angle_min = -10.0  # threshold for sampling in negative elevation
    # angle direction (relevant for 'void regions' at edge of mesh) [deg]
    size_horizon_max = 1.0  # [GB]

    # Settings (dynamic)
    num_azim_agg = iradtopo["nhori"]
    num_azim = refine_factor * num_azim_agg
    azim_offset = -(360.0 / (num_azim_agg * 2.0)) + (360 / (num_azim * 2.0))
    # offset of first azimuth position from 0.0 [deg]
    dist_search = float(iradtopo["radius"])  # horizon search distance [m]

    logging.info('')
    logging.info('==== compute grid-scale radtopo parameters =====')
    logging.info('')

    # Load ICON grid
    with xr.open_dataset(icon_grid) as ds:
        clon = ds["clon"].values  # (num_cell) [rad]
        clat = ds["clat"].values  # (num_cell) [rad]
        vlon = ds["vlon"].values  # (num_vertex) [rad]
        vlat = ds["vlat"].values  # (num_vertex) [rad]
        cells_of_vertex = ds["cells_of_vertex"].values - 1  # (6, num_vertex)
        neighbor_cell_index = ds["neighbor_cell_index"].values - 1
        # (3, num_cell)
        # build_tri_mesh_circ_vert() expects -1 as padding
        cells_of_vertex[cells_of_vertex == -2] = -1
        neighbor_cell_index[neighbor_cell_index == -2] = -1

    # Load ICON topography (elevation of cell circumcenters)
    orography_buffer_file = ioro.get("orography_buffer_file",
                                     "topography_buffer.nc")
    with xr.open_dataset(orography_buffer_file) as ds:
        elevation = ds["HSURF"].values.squeeze()  # (num_cell, float32) [m]
        logging.info(f"DEM source: {ds['HSURF'].data_set}")

    # Check size of vertices array
    num_tri_vert = clon.size + vlon.size  # ICON circumcenters and vertices
    size_float32 = (num_tri_vert * 3 * 4) / 1e9  # [GB]
    logging.info(
        f"Triangle vertices array size: {size_float32:.2f} GB (32-bit float)")
    if size_float32 > 16.0:
        error_message = "Triangle vertices array is larger than 16 GB"
        logging.error(error_message)
        raise ValueError(error_message)

    # Generate Embree triangle mesh from ICON grid
    tri_vert, tri_face = radtopo.build_tri_mesh_circ_vert(
        clon,
        clat,
        elevation.astype(np.float64),
        vlon,
        vlat,
        cells_of_vertex,
        neighbor_cell_index,
    )
    logging.info(f"Number of ICON triangles: {clon.size}")
    logging.info(f"Number of Embree triangles: {tri_face.shape[0]}")
    if tri_face.shape[0] > np.iinfo(np.int32).max:
        error_message = ("Number of triangles exceeds the maximum supported "
                         "by HORAYZON (int32)")
        logging.error(error_message)
        raise ValueError(error_message)

    # Coordinate transformation (lon/lat to ECEF)
    radtopo.lonlat2ecef(tri_vert)
    earth_centre = np.array([0.0, 0.0, 0.0], dtype=np.float64).reshape((1, 3))
    north_pole = np.array([0.0, 0.0, radtopo.RADIUS_EARTH],
                          dtype=np.float64).reshape((1, 3))

    # Coordinate transformation (ECEF to ENU)
    if not tg.global_grid:
        coord_origin = tri_vert.mean(axis=0)
        radius = np.sqrt((coord_origin**2).sum())
        lon_origin = np.arctan2(coord_origin[1], coord_origin[0])  # y / x
        lat_origin = np.arcsin(coord_origin[2] / radius)  # z / radius
        # works correctly for ICON domains containing the North/South Pole
        # and/or crossing the +/- 180 deg meridian
        logging.info(f"Origin of ENU system: "
                     f"lon = {np.rad2deg(lon_origin):.3f} deg, "
                     f"lat = {np.rad2deg(lat_origin):.3f} deg")
        radtopo.ecef2enu(tri_vert, lon_origin, lat_origin)
        radtopo.ecef2enu(earth_centre, lon_origin, lat_origin)
        radtopo.ecef2enu(north_pole, lon_origin, lat_origin)

    # Type casting to float32 for Embree
    tri_vert = tri_vert.astype(np.float32)
    earth_centre = earth_centre[0, :].astype(np.float32)
    north_pole = north_pole[0, :].astype(np.float32)

    # Build Embree BVH from terrain triangle mesh
    terrain = hray.Terrain()
    terrain.initialise(
        tri_vert,
        tri_face,
        earth_centre,
        north_pole,
    )

    # Compute horizon in blocks to limit memory allocation
    size_horizon = (clon.size * num_azim * 4) / 1e9  # [GB]
    num_iter = int(np.ceil(size_horizon / size_horizon_max))
    logging.info(f"Number of iterations: {num_iter}")
    slice_locs = np.linspace(0, clon.size, num_iter + 1, dtype=np.uint32)
    horizon_agg = np.empty((clon.size, num_azim_agg), dtype=np.float32)
    sky_view_factor = np.empty(clon.size, dtype=np.float32)
    for idx_iter in range(num_iter):

        # Compute horizon
        slice_loc = slice_locs[idx_iter:(idx_iter + 2)]
        horizon = terrain.horizon_vertex(
            num_azim,
            azim_offset,
            slice_loc,
            dist_search,
            ray_offset_factor,
            horizon_acc,
            elev_angle_min,
        )
        if not ((horizon.min() >= (elev_angle_min - 2.0 * horizon_acc)) and
                (horizon.max() < 90.0)):
            error_message = "Horizon value(s) out of bounds"
            logging.error(error_message)
            raise ValueError(error_message)

        horizon.clip(min=0.0, out=horizon)

        logging.info(f"Size of horizon array: {horizon.nbytes / 1e9:.2f} GB")

        # Aggregate horizon ('refine_factor' neighbouring values)
        horizon_agg[slice_loc[0]:slice_loc[1], :] = horizon.reshape(
            horizon.shape[0], num_azim_agg, refine_factor).mean(axis=2)

        # Compute the geometric sky view factor
        svf = radtopo.geometric_svf(
            horizon,
            scaling=iradtopo["itype_scaling"],
        )
        sky_view_factor[slice_loc[0]:slice_loc[1]] = svf
        del horizon, svf

    del terrain
    del tri_vert, tri_face, earth_centre, north_pole

    # Check output arrays (NaN values fail all comparisons)
    if not (np.all(horizon_agg >= 0.0) and np.all(horizon_agg < 90.0)):
        error_message = "Horizon value(s) out of range [0.0, 90.0) deg"
        logging.error(error_message)
        raise ValueError(error_message)
    if not (np.all(sky_view_factor >= 0.0) and np.all(sky_view_factor <= 1.0)):
        error_message = "Sky view factor(s) out of range [0.0, 1.0]"
        logging.error(error_message)
        raise ValueError(error_message)

    logging.info('')
    logging.info('============= write to buffer file =============')
    logging.info('')

    ie_tot = clon.size
    lon = np.rad2deg(clon)
    lat = np.rad2deg(clat)
    je_tot = 1
    buffer_file = buffer.init_netcdf(iradtopo['radtopo_buffer_file'], je_tot,
                                     ie_tot)

    buffer_file = buffer.add_dimension_azimuth(buffer_file)
    buffer.write_field_to_buffer(buffer_file, lon, metadata.Lon())
    buffer.write_field_to_buffer(buffer_file, lat, metadata.Lat())

    horizon_meta = metadata.Horizon()
    buffer.write_field_to_buffer(buffer_file, horizon_agg.transpose(),
                                 horizon_meta)
    buffer_file["HORIZON"].data_set = topo_data_set[ioro["itopo_type"]]

    svf_meta = metadata.SkyviewFactor(scaling=iradtopo["itype_scaling"])
    buffer.write_field_to_buffer(buffer_file, sky_view_factor, svf_meta)
    buffer_file["SKYVIEW"].data_set = topo_data_set[ioro["itopo_type"]]

    buffer.close_netcdf(buffer_file)

#--------------------------------------------------------------------------
# Compute radiation-topography parameters on subgrid-scale
#--------------------------------------------------------------------------
elif iradtopo["iradtopo_type"] == 3:

    # Settings (hard-coded)
    ray_offset_factor = 2.5  # [-] (offset needed for robust ray casting)
    horizon_acc = 0.125  # horizon accuracy [deg]
    elev_angle_min = -10.0  # [deg]
    size_horizon_max = 2.0  # [GB]
    num_elev = 361  # number of sampled elevation angles (0.25 deg spacing)
    sw_dir_cor_agg_max = 10.0  # maximum for aggregated values (this value
    # should be identical to the capping value used in ICON) [-]
    eta_sel = 2.0  # set hard-coded value in ICON code accordingly [-]
    enu_dev_max = 0.2  # maximum allowed deviation of local ENU coordinate
    # systems in ICON cells [deg]

    # Settings (dynamic)
    num_azim = iradtopo["nhori"]
    dist_search = float(iradtopo["radius"])  # horizon search distance [m]
    num_nodes = iradtopo.get("num_nodes", 7)
    subgrid_inc_area = bool(iradtopo.get("subgrid_inc_area", False))

    if num_nodes < 5:
        error_message = "Minimal allowed value for 'num_nodes' is 5"
        logging.error(error_message)
        raise ValueError(error_message)

    logging.info('')
    logging.info('=== compute subgrid-scale radtopo parameters ===')
    logging.info('')

    raw_data_path = ioro.get("raw_data_path", "")

    if tg.global_grid:
        error_message \
            = "Global ICON grids are not supported for subgrid-scale radtopo"
        logging.error(error_message)
        raise ValueError(error_message)

    # Check input topography
    itopo_type = ioro["itopo_type"]
    if itopo_type == 1:
        error_message = "GLOBE not supported for subgrid-scale radtopo"
        logging.error(error_message)
        raise ValueError(error_message)
    elif itopo_type == 2:
        logging.info(
            'ASTER not supported for subgrid-scale radtopo due to artefacts.\n'
            'Copernicus DEM is used instead.')
        itopo_type = 4

    # Input DEM settings
    if itopo_type == 3:  # MERIT
        dem_spacing = 3.0 / 3600.0  # [deg]
        num_tile_lon, num_tile_lat = 12, 6
    else:  # COPERNICUS
        dem_spacing = 1.0 / 3600.0  # [deg]
        num_tile_lon, num_tile_lat = 18, 18

    # Resolution of DEM
    earth_circ = 40_075_000.0  # equatorial circumference of Earth [m]
    dem_spacing_m = (earth_circ / 360.0) * dem_spacing  # ~max. spacing [m]
    logging.info(f"DEM resolution: {(dem_spacing_m):.1f} m")
    cell_area_dem = dem_spacing_m**2  # [m2]

    # Load ICON grid with specific resolution
    with xr.open_dataset(icon_grid) as ds:
        clon = ds["clon"].values  # (num_cell) [rad]
        clat = ds["clat"].values  # (num_cell) [rad]
        vlon = ds["vlon"].values  # (num_vert) [rad]
        vlat = ds["vlat"].values  # (num_vert) [rad]
        cartesian_x_vertices = ds["cartesian_x_vertices"].values
        cartesian_y_vertices = ds["cartesian_y_vertices"].values
        cartesian_z_vertices = ds["cartesian_z_vertices"].values
        vertex_of_cell = ds["vertex_of_cell"].values - 1  # (3, num_cell)
        # ordered counter-clockwise
        edge_of_cell = ds["edge_of_cell"].values - 1  # (3, num_cell)
        # ordered counter-clockwise
        edge_vertices = ds["edge_vertices"].values - 1  # (2, num_edge)
    res_icon = tg.resolution * 1000.0  # [m]
    logging.info(f"ICON resolution: {res_icon:.1f} m")
    cell_area_icon = res_icon**2  # [m2]

    # Check deviation of local ENU coordinate systems within ICON cells
    rot_max = radtopo.rotation_enu_max(clon, clat, vlon, vlat, vertex_of_cell)
    rot_max_deg = np.rad2deg(rot_max.max())
    logging.info("Max. deviation in local ENU in ICON cells: "
                 f"{rot_max_deg:.4f} deg")
    if rot_max_deg > enu_dev_max:
        error_message = (
            "Deviation in local ENU coordinate systems within ICON grid "
            "cells too large (too large cells or too close to a pole)")
        logging.error(error_message)
        raise ValueError(error_message)

    # Cartesian coordinates (unit sphere)
    vertices = np.column_stack(
        (cartesian_x_vertices, cartesian_y_vertices, cartesian_z_vertices))

    # Compute refinement level
    logging.info(" Computed refinement level ".center(60, "-"))
    # n ** 2 = cell_area_icon / cell_area_dem -> solve for n
    n_sel = np.sqrt(cell_area_icon / cell_area_dem)
    n_sel = round(n_sel)  # closest to DEM resolution
    logging.info(f"Division steps (n): {n_sel}")
    if n_sel < 3:
        error_message = ("Resolution difference between ICON and DEM "
                         "insufficient for subgrid scheme")
        logging.error(error_message)
        raise ValueError(error_message)
    res_icon_fine = np.sqrt(cell_area_icon / (n_sel**2))
    logging.info(f"Refined mesh resolution: {res_icon_fine:.1f} m")
    num_tri_fine = vertex_of_cell.shape[1] * (n_sel**2)
    logging.info(f"Number of resulting triangles: {num_tri_fine:,}".replace(
        ",", "'"))
    logging.info(
        f"Size of 'faces_child' array: {(12 * num_tri_fine / 1e9):.2f} GB")
    logging.info("-" * 60)

    # Check size of vertices array
    num_vert_fine = (vertices.shape[0] + edge_vertices.shape[1] * (n_sel - 1) +
                     vertex_of_cell.shape[1] * (n_sel - 1) * (n_sel - 2) // 2)
    size_float32 = (num_vert_fine * 3 * 4) / 1e9  # [GB]
    logging.info(
        f"Triangle vertices array size: {size_float32:.2f} GB (32-bit float)")
    if size_float32 > 16.0:
        error_message = "Triangle vertices array is larger than 16 GB"
        logging.error(error_message)
        raise ValueError(error_message)
    if num_tri_fine > np.iinfo(np.int32).max:
        error_message = ("Number of triangles exceeds the maximum supported "
                         "by HORAYZON (int32)")
        logging.error(error_message)
        raise ValueError(error_message)

    # Refine ICON triangle mesh
    vertices_child, faces_child = radtopo.refine_tri_mesh(
        vertices,
        vertex_of_cell,
        edge_of_cell,
        edge_vertices,
        n_sel,
    )

    # Values relevant for child-parent triangle relation
    num_cell_parent = vertex_of_cell.shape[1]
    num_cell_child_per_parent = n_sel**2

    # Compute spherical coordinates (longitude/latitude) of child vertices
    t_beg = perf_counter()
    np.arctan2(vertices_child[:, 1],
               vertices_child[:, 0],
               out=vertices_child[:, 0])
    np.arcsin(vertices_child[:, 2], out=vertices_child[:, 1])
    vertices_child[:, 2] = np.nan  # defined later...
    t_end = perf_counter()
    logging.info(f"Coordinate transformation: {t_end - t_beg:.1f} s")

    # Interpolate elevation data from raw DEM on refined mesh vertices
    logging.info(f"Input DEM: {topo_data_set[itopo_type]}")
    idx_lin_tile = radtopo.assign_points_to_tiles(
        vertices_child[:, 0],
        vertices_child[:, 1],
        num_tile_lon,
        num_tile_lat,
    )
    elevation_interp = np.empty(idx_lin_tile.size, dtype=np.float32)
    num_tile = (num_tile_lon, num_tile_lat)
    for idx_lin in np.unique(idx_lin_tile):

        # Get relevant points for tile
        mask = (idx_lin_tile == idx_lin)
        lon_vert_tile = vertices_child[mask, 0]
        lat_vert_tile = vertices_child[mask, 1]

        # Bounding box for DEM domain (keep margin of two DEM spacings to
        # reliably interpolate, e.g. at the poles)
        crop_margin = 2.0 * dem_spacing
        lon_min = np.rad2deg(lon_vert_tile.min()) - crop_margin
        lon_max = np.rad2deg(lon_vert_tile.max()) + crop_margin
        lat_min = np.rad2deg(lat_vert_tile.min()) - crop_margin
        lat_max = np.rad2deg(lat_vert_tile.max()) + crop_margin

        # Longitude (i) and latitude (j) tile index
        i = idx_lin % num_tile_lon
        j = idx_lin // num_tile_lon

        # Get a list of required DEM tiles
        dem_tiles = [
            radtopo.get_tile_name(i, j, *num_tile),
            radtopo.get_tile_name(i + 1, j, *num_tile),
        ]
        if itopo_type == 4:  # COPERNICUS
            if j + 1 < 18:
                dem_tiles.append(radtopo.get_tile_name(i, j + 1, *num_tile))
                dem_tiles.append(radtopo.get_tile_name(i + 1, j + 1,
                                                       *num_tile))
            dem_tiles = [(f"COPERNICUS_{tile[0]}.nc", tile[1])
                         for tile in dem_tiles]
            var_elevation = "elevation"
        else:  # MERIT
            if j - 1 >= 0:
                dem_tiles.append(radtopo.get_tile_name(i, j - 1, *num_tile))
                dem_tiles.append(radtopo.get_tile_name(i + 1, j - 1,
                                                       *num_tile))
            dem_tiles = [(f"MERIT_{tile[0]}.nc" if tile[0][:3] != "S60" else
                          f"REMA_BKG_{tile[0]}.nc", tile[1])
                         for tile in dem_tiles]
            var_elevation = "Elevation"
        logging.info("\n".join([i[0] for i in dem_tiles]))

        # Load DEM data
        data_sets = []
        for tile, lon_shift in dem_tiles:
            with xr.open_dataset(utils.clean_path(raw_data_path, tile),
                                 mask_and_scale=False) as ds:
                ds = ds[[var_elevation
                         ]].assign_coords(lon=ds["lon"] + lon_shift)
                ds = ds.sel(lon=slice(lon_min, lon_max),
                            lat=slice(lat_max, lat_min)).load()
            if ds.sizes["lon"] > 0 and ds.sizes["lat"] > 0:
                data_sets.append(ds)
        ds = xr.combine_by_coords(data_sets,
                                  combine_attrs="drop",
                                  join="exact")
        lon_dem = np.deg2rad(ds["lon"].values)  # [rad]
        lat_dem = np.deg2rad(ds["lat"].values)  # [rad]
        elevation_dem = ds[var_elevation].values  # [m]
        del data_sets, ds
        if itopo_type == 3:  # MERIT
            elevation_dem[elevation_dem == -32767] = 0
        elevation_dem = elevation_dem.astype(np.float32)
        logging.info(f"Elevation range: {elevation_dem.min():.1f} "
                     f"– {elevation_dem.max():.1f} m")

        # Interpolate elevation bilinearly from DEM to triangle mesh vertices
        tol = np.deg2rad(1.01 * dem_spacing)
        # a larger tolerance is used because extrapolation is required near
        # the poles
        if ((lon_vert_tile.min() < lon_dem.min() - tol)
                or (lon_vert_tile.max() > lon_dem.max() + tol)
                or (lat_vert_tile.min() < lat_dem.min() - tol)
                or (lat_vert_tile.max() > lat_dem.max() + tol)):
            error_message = "Interpolation point(s) outside of source grid"
            logging.error(error_message)
            raise ValueError(error_message)
        atol_grid = np.deg2rad(1.0e-8)  # max. ~1 mm on earth surface
        elevation_interp[mask] = radtopo.interp_bilinear(
            elevation_dem,
            lon_dem,
            lat_dem,
            lon_vert_tile,
            lat_vert_tile,
            atol_grid,
        )
        del lon_dem, lat_dem, elevation_dem
        del lon_vert_tile, lat_vert_tile, mask
    vertices_child[:, 2] = elevation_interp
    del idx_lin_tile, elevation_interp

    # Coordinate transformation (lon/lat to ECEF)
    radtopo.lonlat2ecef(vertices_child)
    earth_centre = np.array([0.0, 0.0, 0.0], dtype=np.float64).reshape((1, 3))
    north_pole = np.array([0.0, 0.0, radtopo.RADIUS_EARTH],
                          dtype=np.float64).reshape((1, 3))

    # Coordinate transformation (ECEF to ENU)
    coord_origin = vertices_child.mean(axis=0)
    radius = np.sqrt((coord_origin**2).sum())
    lon_origin = np.arctan2(coord_origin[1], coord_origin[0])  # y / x
    lat_origin = np.arcsin(coord_origin[2] / radius)  # z / radius
    # works correctly for ICON domains containing the North/South Pole
    # and/or crossing the +/- 180 deg meridian
    logging.info(f"Origin of ENU system: "
                 f"lon = {np.rad2deg(lon_origin):.3f} deg, "
                 f"lat = {np.rad2deg(lat_origin):.3f} deg")
    radtopo.ecef2enu(vertices_child, lon_origin, lat_origin)
    radtopo.ecef2enu(earth_centre, lon_origin, lat_origin)
    radtopo.ecef2enu(north_pole, lon_origin, lat_origin)

    # Type casting to float32 for Embree
    vertices_child = vertices_child.astype(np.float32)
    earth_centre = earth_centre[0, :].astype(np.float32)
    north_pole = north_pole[0, :].astype(np.float32)

    # Build Embree BVH from terrain triangle mesh
    terrain = hray.Terrain()
    terrain.initialise(
        vertices_child,
        faces_child,
        earth_centre,
        north_pole,
    )

    # Compute block size and number of iterations
    size_horizon_ppt = (num_cell_child_per_parent * num_azim * 4) / 1e9
    # horizon array size per parent triangle [GB]
    num_ptpi = int(size_horizon_max / size_horizon_ppt)
    # number of parent triangles per iteration
    if num_ptpi == 0:
        error_message \
            = "'size_horizon_max' too small for a single parent triangle"
        logging.error(error_message)
        raise ValueError(error_message)

    num_iter = int(np.ceil(num_cell_parent / num_ptpi))
    logging.info(f"Number of iterations: {num_iter}")
    slice_locs_child = np.linspace(
        0, num_cell_parent, num_iter + 1,
        dtype=np.uint32) * num_cell_child_per_parent

    # Allocate output arrays
    svf_agg_all = np.empty(num_cell_parent, dtype=np.float32)
    sw_dir_cor_sparse_all = np.empty((num_cell_parent, num_azim, num_nodes),
                                     dtype=np.float32)
    terrain_normal_all = np.empty((num_cell_parent, 3), dtype=np.float32)
    elev_shadow_all = np.empty((num_cell_parent, num_azim, 3),
                               dtype=np.float32)

    # Loop
    for idx_iter in range(num_iter):

        logging.info(f" Iteration {idx_iter + 1}/{num_iter} ".center(60, "-"))

        # Compute horizon
        slice_loc_child = slice_locs_child[idx_iter:(idx_iter + 2)]
        horizon = terrain.horizon_centroid(
            num_azim,
            slice_loc_child,
            dist_search,
            ray_offset_factor,
            horizon_acc,
            elev_angle_min,
        )
        if not ((horizon.min() >= (elev_angle_min - 2.0 * horizon_acc)) and
                (horizon.max() < 90.0)):
            error_message = "Horizon value(s) out of bounds"
            logging.error(error_message)
            raise ValueError(error_message)
        horizon.clip(min=0.0, out=horizon)

        # Compute the geometric sky view factor (spatially aggregated)
        svf = radtopo.geometric_svf(
            horizon,
            scaling=iradtopo["itype_scaling"],
        )
        slice_loc_parent = (slice_loc_child /
                            num_cell_child_per_parent).astype(int)
        svf_agg = np.mean(svf.reshape(-1, num_cell_child_per_parent), axis=1)
        svf_agg_all[slice_loc_parent[0]:slice_loc_parent[1]] = svf_agg

        elev = np.linspace(0.0, 90.0, num_elev)  # [deg]
        faces_child_sel = faces_child[slice_loc_child[0]:slice_loc_child[1], :]

        radtopo.process_block(
            num_cell_child_per_parent,
            num_nodes,
            sw_dir_cor_agg_max,
            eta_sel,
            slice_loc_parent,
            elev,
            vertices_child,
            faces_child_sel,
            earth_centre,
            north_pole,
            horizon,
            terrain_normal_all,
            elev_shadow_all,
            sw_dir_cor_sparse_all,
            subgrid_inc_area,
        )
        del horizon, svf, svf_agg, faces_child_sel

    del terrain
    del vertices_child, faces_child, earth_centre, north_pole

    # Check output arrays (NaN values fail all comparisons)
    if not (np.all(elev_shadow_all >= 0.0)
            and np.all(elev_shadow_all <= 90.0)):
        error_message = "Shadow angle(s) out of range [0.0, 90.0] deg"
        logging.error(error_message)
        raise ValueError(error_message)
    if not np.all(elev_shadow_all[:, :, 0] < elev_shadow_all[:, :, 1]):
        error_message = ("Shadow angle(s) of total shadow not below those of "
                         "full illumination")
        logging.error(error_message)
        raise ValueError(error_message)
    if not (np.all(elev_shadow_all[:, :, 0] < elev_shadow_all[:, :, 2])
            and np.all(elev_shadow_all[:, :, 2] <= elev_shadow_all[:, :, 1])):
        error_message = "Shadow angle(s) of majority illumination erroneous"
        logging.error(error_message)
        raise ValueError(error_message)
    if not (np.all(sw_dir_cor_sparse_all >= 0.0)
            and np.all(sw_dir_cor_sparse_all <= sw_dir_cor_agg_max)):
        error_message = ("Direct shortwave correction factor(s) out of range "
                         f"[0.0, {sw_dir_cor_agg_max}]")
        logging.error(error_message)
        raise ValueError(error_message)
    if not np.all(np.isfinite(terrain_normal_all)):
        error_message = "Non-finite value(s) in terrain normal"
        logging.error(error_message)
        raise ValueError(error_message)
    if not (np.all(svf_agg_all >= 0.0) and np.all(svf_agg_all <= 1.0)):
        error_message = "Sky view factor(s) out of range [0.0, 1.0]"
        logging.error(error_message)
        raise ValueError(error_message)

    logging.info('')
    logging.info('============= write to buffer file =============')
    logging.info('')

    ie_tot = clon.size
    lon = np.rad2deg(clon)
    lat = np.rad2deg(clat)
    je_tot = 1
    buffer_file = buffer.init_netcdf(iradtopo['radtopo_buffer_file'], je_tot,
                                     ie_tot)

    buffer_file = buffer.add_dimension_shadow_angle(buffer_file)
    buffer_file = buffer.add_dimension_vector_component(buffer_file)
    buffer_file = buffer.add_dimension_element(buffer_file)
    buffer.write_field_to_buffer(buffer_file, lon, metadata.Lon())
    buffer.write_field_to_buffer(buffer_file, lat, metadata.Lat())

    shp = (num_cell_parent, num_azim * 3)
    shadow_angle = elev_shadow_all.reshape(shp).transpose()
    shadow_angle_meta = metadata.ShadowAngle()
    buffer.write_field_to_buffer(buffer_file, shadow_angle, shadow_angle_meta)
    buffer_file["SHADOW_ANGLE"].data_set = topo_data_set[itopo_type]

    svf_meta = metadata.SkyviewFactor(scaling=iradtopo["itype_scaling"])
    buffer.write_field_to_buffer(buffer_file, svf_agg_all, svf_meta)
    buffer_file["SKYVIEW"].data_set = topo_data_set[itopo_type]

    shp = (num_cell_parent, num_azim * (num_nodes - 2))
    swdir_cor = sw_dir_cor_sparse_all[:, :, 1:-1].reshape(shp).transpose()
    swdir_cor_meta = metadata.ShortwaveCorrection()
    buffer.write_field_to_buffer(buffer_file, swdir_cor, swdir_cor_meta)
    buffer_file["SWDIR_COR"].data_set = topo_data_set[itopo_type]

    terrain_normal_meta = metadata.TerrainNormal()
    buffer.write_field_to_buffer(buffer_file, terrain_normal_all.transpose(),
                                 terrain_normal_meta)
    buffer_file["TERRAIN_NORMAL"].data_set = topo_data_set[itopo_type]

    buffer.close_netcdf(buffer_file)

else:
    error_message = ("Invalid value for 'iradtopo_type': "
                     f"{iradtopo['iradtopo_type']}")
    logging.error(error_message)
    raise ValueError(error_message)

logging.info('')
logging.info('============= extpar_radtopo_to_buffer done =======')
logging.info('')
