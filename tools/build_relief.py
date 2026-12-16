#!/usr/bin/env python3
"""Convert the GMT 10-arc-minute relief grid to data/relief_10m.npz for the map animation.

Standalone on purpose (no project imports); run it in isolated mode:

    python3 -I tools/build_relief.py /path/to/earth_relief_10m_g.grd data/relief_10m.npz

Output: elevation in metres as int16 on the grid's own 2160 x 1080 cells (the
duplicate 180 E meridian and the south-pole row are dropped; nothing is resampled).
"""
import sys

import h5py
import numpy as np


def main(src, dst):
    with h5py.File(src, "r") as f:
        lat = np.asarray(f["lat"][:], float)
        lon = np.asarray(f["lon"][:], float)
        z = np.asarray(f["z"][:], float)
        z = z * float(np.ravel(f["z"].attrs.get("scale_factor", 1.0))[0]) + float(
            np.ravel(f["z"].attrs.get("add_offset", 0.0))[0])
    if z.shape != (1081, 2161):
        raise SystemExit(f"unexpected grid shape {z.shape}")
    z, lat, lon = z[1:, :-1], lat[1:], lon[:-1]            # 1080 x 2160
    np.savez_compressed(dst, lat=lat.astype(np.float32), lon=lon.astype(np.float32),
                        z=np.round(z).astype(np.int16))
    print(f"{z.shape[1]} x {z.shape[0]} cells, elevation {z.min():.0f} to {z.max():.0f} m, "
          f"{(z > 0).mean():.1%} of nodes above sea level")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
