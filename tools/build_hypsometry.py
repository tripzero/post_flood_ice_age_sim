#!/usr/bin/env python3
"""Build data/hypsometry.npz from a global relief grid.

Standalone on purpose (no project imports): run it in isolated mode on a grid
downloaded into its own directory, e.g.

    curl -LO https://oceania.generic-mapping-tools.org/server/earth/earth_relief/earth_relief_10m_g.grd
    python3 -I tools/build_hypsometry.py /path/to/earth_relief_10m_g.grd data/hypsometry.npz

The grid is the GMT "earth_relief" product at 10 arc-minutes (surface elevation
in metres, ice-sheet surface included).  The output is the area of the Earth's
surface in each 5-degree latitude band and 10 m elevation bin, between -300 m
and +6,000 m relative to today's sea level; everything outside goes to the end bins.
"""
import sys

import h5py
import numpy as np

EARTH_RADIUS_KM = 6371.0
LAT_STEP = 5.0
Z_EDGES = np.arange(-300.0, 6000.0 + 10.0, 10.0)


def main(src, dst):
    with h5py.File(src, "r") as f:
        lat = np.asarray(f["lat"][:], float)
        lon = np.asarray(f["lon"][:], float)
        z = np.asarray(f["z"][:], float)
        # h5py returns the packed integers; unpack them (this grid stores half-metres)
        z = z * float(np.ravel(f["z"].attrs.get("scale_factor", 1.0))[0]) + float(
            np.ravel(f["z"].attrs.get("add_offset", 0.0))[0])
    if z.shape != (lat.size, lon.size):
        raise SystemExit(f"unexpected grid shape {z.shape}")
    # gridline-registered: each node stands for a cell centred on it; the poles get half cells
    dlat, dlon = abs(lat[1] - lat[0]), abs(lon[1] - lon[0])
    south = np.clip(lat - dlat / 2, -90.0, 90.0)
    north = np.clip(lat + dlat / 2, -90.0, 90.0)
    row_area = EARTH_RADIUS_KM ** 2 * np.radians(dlon) * (np.sin(np.radians(north)) - np.sin(np.radians(south)))
    lon_weight = np.ones(lon.size)
    if np.isclose(lon[-1] - lon[0], 360.0):                 # first and last meridian are the same line
        lon_weight[0] = lon_weight[-1] = 0.5

    lat_edges = np.arange(-90.0, 90.0 + LAT_STEP, LAT_STEP)
    band = np.clip(np.digitize(lat, lat_edges) - 1, 0, lat_edges.size - 2)
    zbin = np.clip(np.digitize(z, Z_EDGES) - 1, -1, Z_EDGES.size - 1) + 1     # 0 = below range, last = above
    area = np.zeros((lat_edges.size - 1, Z_EDGES.size + 1))
    weights = row_area[:, None] * lon_weight[None, :]
    np.add.at(area, (np.broadcast_to(band[:, None], z.shape), zbin), weights)
    np.savez_compressed(dst, lat_edges=lat_edges, z_edges=Z_EDGES, area_km2=area,
                        source="GMT earth_relief_10m_g (10 arc-minute global relief)")
    total = area.sum()
    land = area[:, 1 + np.searchsorted(Z_EDGES, 0.0):].sum()
    print(f"total {total / 1e6:.1f} million km2 (sphere: {4 * np.pi * EARTH_RADIUS_KM ** 2 / 1e6:.1f}); "
          f"above today's sea level {land / 1e6:.1f} million km2 ({land / total:.1%})")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
