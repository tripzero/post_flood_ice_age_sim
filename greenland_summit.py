#!/usr/bin/env python3
"""Snow and ice at the latitude of Greenland's summit, in the box model.

    python greenland_summit.py [--years 1000] [--t-ocean 30] [--dimming 0.25]

Runs the default Mode A / Mode B comparison, then the growing-season transect
at 72.6 N (Summit Camp) on three kinds of ground:

    0 m       sea level
    981 m     the summit's ground in the PlaSim run, where today's ice sheet
              was lowered to a third of its height (~/flood_gcm, runs/flood_b1)
    3,216 m   today's ice surface at Summit

For each it reports the year from which snow survives every summer, the ice
left at the summer minimum (metres of ice) and the warmest 5 days of the year.

Limits: the transect's record of today's climate stops at 70 N, so 72.6 N uses
70 N's present-day temperatures with 72.6 N's sunlight. The model has no
geography, so any land at that latitude and height gives the same answer. The
pile of snow never flows outward, so it is the most ice the site could hold.
"""
from __future__ import annotations

import argparse
import sys

import numpy as np

import physics as ph
import simulator as sim
import transect

SUMMIT_LATITUDE = 72.6
ELEVATIONS = (0.0, 981.0, 3216.0)
YEARS_SHOWN = (100, 300, 500, 1000)
MODES = {"A": 0, "B": 1}


def run(years=1000, t_ocean_C=30.0, dimming=0.25, params=None, elevations=ELEVATIONS, steps_per_year=73):
    """Mode A / Mode B comparison and the transect at the summit latitude (latent heat on, as by default)."""
    p = ph.Params() if params is None else params
    res = sim.run_comparison(t_ocean_C, dimming, years=years, params=p, steps_per_year=steps_per_year,
                             latent_heat=True)
    tr = transect.run_transect(res, t_ocean_C, dimming, params=p, latitudes=np.array([SUMMIT_LATITUDE]),
                               elevations=np.asarray(elevations, float), steps_per_year=steps_per_year,
                               latent_heat=True)
    return res, tr


def site_rows(tr, mode="B"):
    """One dict per elevation: snow kept from which year, ice by year, warmest 5 days by year."""
    ik, m = tr["i_k"], MODES[mode]
    rows = []
    for j, elev in enumerate(tr["elevations"]):
        ice = tr["snow_min"][:, ik, m, 0, j]
        bare = np.nonzero(ice <= 0.0)[0]
        if not bare.size:
            kept_from = 1
        elif bare[-1] + 1 < ice.size:
            kept_from = int(bare[-1]) + 2
        else:
            kept_from = None
        rows.append(dict(elevation=float(elev), kept_from=kept_from, ice=ice,
                         warmest=tr["t_max"][:, ik, m, 0, j], mean=tr["t_mean"][:, ik, m, 0, j]))
    return rows


def table(rows, years):
    shown = [y for y in YEARS_SHOWN if y <= years]
    late = slice(min(200, years) - 1, years)
    out = ["| Ground height | Snow survives every summer from year | "
           + " | ".join(f"Ice at year {y:,}" for y in shown)
           + f" | Warmest 5 days, years {min(200, years)}–{years:,} | Mean, years {min(200, years)}–{years:,} |",
           "|---|---|" + "---|" * len(shown) + "---|---|"]
    for r in rows:
        w, t = r["warmest"][late], r["mean"][late]
        out.append(f"| {r['elevation']:,.0f} m | {r['kept_from'] if r['kept_from'] else 'never'} | "
                   + " | ".join(f"{r['ice'][y - 1]:.0f} m" for y in shown)
                   + f" | {w.min():.0f} to {w.max():.0f} °C | {t.min():.0f} to {t.max():.0f} °C |")
    return "\n".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--years", type=int, default=1000)
    ap.add_argument("--t-ocean", type=float, default=30.0, help="starting ocean temperature, C (default 30)")
    ap.add_argument("--dimming", type=float, default=0.25, help="starting volcanic dimming (default 0.25)")
    args = ap.parse_args(argv)
    res, tr = run(args.years, args.t_ocean, args.dimming)
    for mode in "BA":
        rows = site_rows(tr, mode)
        print(f"\nMode {mode} at {SUMMIT_LATITUDE} N (ice in metres of ice, left at the summer minimum):\n")
        print(table(rows, args.years))
        if args.years >= 1000:
            print("growth, m of ice a year, years 100-300 / 700-1,000: "
                  + ", ".join(f"{r['elevation']:,.0f} m {(r['ice'][299] - r['ice'][99]) / 200:.2f} / "
                              f"{(r['ice'][999] - r['ice'][699]) / 300:.2f}" for r in rows))
    ik = tr["i_k"]
    print("\ntoday (control): warmest / coldest 5 days, C: "
          + ", ".join(f"{e:,.0f} m {tr['today']['t_max'][ik, 0, j]:.0f} / {tr['today']['t_min'][ik, 0, j]:.0f}"
                      for j, e in enumerate(tr["elevations"])))
    b = res["B"]
    print(f"Mode B continental ice (the main model) at year {args.years:,}: {b['ice_thickness'][-1]:.0f} m")
    return 0


if __name__ == "__main__":
    sys.exit(main())
