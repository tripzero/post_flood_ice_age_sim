"""Land area with a viable growing season, from real hypsometry.

``data/hypsometry.npz`` (built by ``tools/build_hypsometry.py`` from the GMT
10-arc-minute global relief grid) holds the area of the Earth's surface in each
5-degree latitude band and 10 m elevation bin relative to today's sea level.

Sea level enters twice.  It decides what is land (ground above the sea of the
time), and it sets each place's height above that sea, which is the elevation
the growing-season transect is indexed by.  The fill is a plain "bathtub":
ground below the sea level counts as flooded whether or not it connects to the
ocean, and ice-sheet surfaces count as ground.
"""
from __future__ import annotations

import os

import numpy as np

import transect as tx

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "hypsometry.npz")


def load_hypsometry(path=DATA):
    with np.load(path) as d:
        z_edges = d["z_edges"]
        return {
            "lat": 0.5 * (d["lat_edges"][:-1] + d["lat_edges"][1:]),
            "z": 0.5 * (z_edges[:-1] + z_edges[1:]),               # bin centres, today's datum [m]
            "area": d["area_km2"][:, 1:-1],                         # (n_lat, n_z); the overflow bins are dropped
            "above": d["area_km2"][:, -1],                          # ground above the top edge
        }


def land_area(hyp, sea_level=0.0, cap=None):
    """Land area [km2] above ``sea_level`` (m, relative to today), optionally at or below ``cap`` (today's datum)."""
    z = hyp["z"]
    keep = z > sea_level
    if cap is not None:
        keep &= z <= cap
        return float(hyp["area"][:, keep].sum())
    return float(hyp["area"][:, keep].sum() + hyp["above"].sum())


def days_on_hypsometry(days, latitudes, elevations, hyp, sea_level=0.0):
    """Growing days at every (latitude band, elevation bin), for a given sea level.

    ``days`` has shape (n_lat, n_elev) on the transect grid, whose elevation is
    height above the sea of the time.  Both hemispheres use the same values;
    land poleward of the last transect latitude gets zero.
    """
    days = np.asarray(days, float)
    lat = np.abs(hyp["lat"])
    by_band = np.stack([np.interp(lat, latitudes, days[:, j]) for j in range(days.shape[1])], axis=1)
    by_band[lat > np.max(latitudes)] = 0.0             # no transect values there: not counted as growable
    height = hyp["z"] - sea_level
    return np.stack([np.interp(height, elevations, row) for row in by_band], axis=0)


def growable_area(days, latitudes, elevations, hyp, sea_level=0.0, cap=tx.ARARAT_ELEVATION_M, viable=tx.VIABLE_DAYS):
    """Land area [km2] at or below ``cap`` (today's datum) with at least ``viable`` growing days."""
    z = hyp["z"]
    land = (z > sea_level) & (z <= cap)
    ok = days_on_hypsometry(days, latitudes, elevations, hyp, sea_level) >= viable
    return float((hyp["area"] * (ok & land[None, :])).sum())


def sea_level_effect(days, latitudes, elevations, hyp, sea_level, **kw):
    """Growable area with the sea at today's level and at ``sea_level``, and why they differ.

    Returns million km2: today's-datum area, shifted area, the part of the change
    that is land flooded or exposed, and the part that is the same land sitting
    lower or higher above the sea (warmer or colder).
    """
    cap = kw.get("cap", tx.ARARAT_ELEVATION_M)
    viable = kw.get("viable", tx.VIABLE_DAYS)
    base = growable_area(days, latitudes, elevations, hyp, 0.0, **kw)
    shifted = growable_area(days, latitudes, elevations, hyp, sea_level, **kw)
    z = hyp["z"]
    lo, hi = min(0.0, sea_level), max(0.0, sea_level)
    always_land = (z > hi) & (z <= cap)
    ok0 = days_on_hypsometry(days, latitudes, elevations, hyp, 0.0) >= viable
    ok1 = days_on_hypsometry(days, latitudes, elevations, hyp, sea_level) >= viable
    thermal = float((hyp["area"] * ((ok1.astype(int) - ok0.astype(int)) * always_land[None, :])).sum())
    return {"today_datum": base / 1e6, "shifted": shifted / 1e6, "coastline": (shifted - base - thermal) / 1e6,
            "thermal": thermal / 1e6, "strip_km2": float(hyp["area"][:, (z > lo) & (z <= hi)].sum())}


def site_timeline(series, tr, mode, latitude, elevation, viable=tx.VIABLE_DAYS):
    """Year-by-year state of one named place: is it above the sea, and can it be farmed?

    ``series`` is one mode's run, ``mode`` its index in the transect (0 = A, 1 = B),
    ``elevation`` the place's height above today's sea level.  Climate comes from
    the transect at that latitude and at the place's height above the sea of the time.
    """
    lats, elevs, ik = tr["latitudes"], tr["elevations"], tr["i_k"]
    sea = np.asarray(series["sea_level_vs_today"], float)
    height = elevation - sea
    i = int(np.clip(np.searchsorted(lats, abs(latitude)) - 1, 0, lats.size - 2))
    f = (abs(latitude) - lats[i]) / (lats[i + 1] - lats[i])

    def at_site(field):
        grid = field[:, ik, mode] if field.ndim == 5 else field[ik][None]
        by_lat = (1.0 - f) * grid[:, i, :] + f * grid[:, i + 1, :]              # (years, n_elev)
        h = np.broadcast_to(np.maximum(height, 0.0) if field.ndim == 5 else elevation, by_lat.shape[:1])
        return np.array([np.interp(h[y], elevs, by_lat[y]) for y in range(by_lat.shape[0])])

    out = {k: at_site(tr[k]) for k in ("grow_days", "t_mean", "t_max", "t_min")}
    out["today"] = {k: float(at_site(tr["today"][k])[0]) for k in ("grow_days", "t_mean", "t_max", "t_min")}
    out.update(year=np.asarray(series["year"]), sea_level=sea, dry=height > 0.0)
    out["farmable"] = out["dry"] & (out["grow_days"] >= viable)
    return out


def spans(mask, years):
    """Contiguous runs of True as (first year, last year) pairs."""
    mask = np.asarray(mask, bool)
    edges = np.flatnonzero(np.diff(np.concatenate(([False], mask, [False])).astype(int)))
    return [(int(years[a]), int(years[b - 1])) for a, b in zip(edges[::2], edges[1::2])]
