#!/usr/bin/env python3
"""Aerosol history from the sulfate in the GISP2 ice core, on a young-earth timescale.

    python core_aerosol.py [--sulfate nss] [--fraction 0.8] [--years 700] [--write cut.txt]

Assumption (switchable): the bottom ``fraction`` of the GISP2 core, by depth,
formed in the first ``years`` years after the Flood, one model year per equal
slice of depth (bedrock = year 0). The rest of the core, above it, formed
evenly from then until today (``flood_age`` years after the Flood).

Each model year's slice of ice gives a sulfate concentration (the
length-weighted mean of the samples in it; slices that fall in a gap between
samples take the value interpolated between the neighbouring samples). That
becomes a cut in sunlight in five steps:

    deposition  D = concentration x ice laid down that year (kg per km2 per year)
    loading     L = D x 2e9 km2                      Gao et al. 2007 (range 1-3e9)
    optical depth tau = L / 150 Tg                    Stothers 1984, as used by Gao et al. 2008
    forcing     F = -20 W m-2 x tau                   Wigley et al. 2005, as used by Gao et al. 2008
    cut         F / 240 W m-2 of absorbed sunlight    today's global mean

The loading factor was calibrated on single eruptions (bomb tests, Pinatubo,
Tambora), each cleared from the air within about a year, so a year's
deposition is taken as that year's mean loading. ``large="crowley"`` damps
loadings above 15 Tg by the power 2/3 (Crowley 2000), for aerosol growing
into larger, less reflective particles in very large clouds.

Which sulfate counts (``sulfate``):

    total     everything measured
    nss       non-sea-salt sulfate: total minus 0.252 x sodium (sea water's ratio)
    volcanic  spikes of non-sea-salt sulfate above a running median of 31 samples,
              where they exceed it by two median absolute deviations (the
              criterion of Gao et al. 2008); only the excess counts

The method, its sources and its limits are written up in aerosols.md.

Data: GISP2 deep-core ions, Mayewski et al. (1997), J. Geophys. Res. 102,
26345-26366, from NOAA NCEI (data/gisp2/iond.txt): 12,188 samples from 2.6 m to
3,040.3 m. Bedrock is at 3,053.4 m; the lowest 13 m takes the deepest sample's
value. Ice is counted at 917 kg/m3 throughout (the firn in the top ~80 m only
affects years near the present).
"""
from __future__ import annotations

import argparse
import functools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IOND = os.path.join(HERE, "data", "gisp2", "iond.txt")

BEDROCK_M = 3053.44                 # GISP2 depth to bedrock
RHO_ICE = 917.0
SEA_SALT_SO4_PER_NA = 0.252          # mass ratio of sulfate to sodium in sea water
LOADING_FACTOR_KM2 = 2.0e9           # Gao et al. 2007, tropical eruptions, per ice sheet
TG_PER_UNIT_TAU = 150.0              # Stothers 1984
FORCING_PER_UNIT_TAU = 20.0          # W m-2, Wigley et al. 2005
ABSORBED_SUNLIGHT = 240.0            # W m-2, global mean today
CROWLEY_THRESHOLD_TG = 15.0
SULFATE_KINDS = ("total", "nss", "volcanic")
LARGE_LOADING = ("linear", "crowley")
GRID_M = 0.02                        # depth grid for averaging, m


@functools.lru_cache(maxsize=None)
def read_ions(path=IOND):
    """Sample tops, bottoms (m), sodium and sulfate (ppb), sorted by depth."""
    rows = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 12:
                continue
            try:
                rows.append([float(x) for x in parts])
            except ValueError:
                continue
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    keep = (a[:, 2] < 999999) & (a[:, 9] < 999999)
    a = a[keep]
    return a[:, 0], a[:, 1], a[:, 2], a[:, 9]


def running_median(x, n=31):
    """Centred running median and median absolute deviation over n samples (edges use what exists)."""
    h = n // 2
    med, mad = np.empty_like(x), np.empty_like(x)
    for i in range(x.size):
        w = x[max(0, i - h): i + h + 1]
        m = np.median(w)
        med[i], mad[i] = m, np.median(np.abs(w - m))
    return med, mad


@functools.lru_cache(maxsize=None)
def read_ages(path=IOND):
    """The core's own dating of each sample (Meese/Sowers, years before 1950), NaN where undated."""
    rows = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 12:
                continue
            try:
                rows.append([float(x) for x in parts])
            except ValueError:
                continue
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    a = a[(a[:, 2] < 999999) & (a[:, 9] < 999999)]
    age = (a[:, 10] + a[:, 11]) / 2
    age[(a[:, 10] >= 999999) | (a[:, 11] >= 999999)] = np.nan
    return age


@functools.lru_cache(maxsize=None)
def sample_sulfate(kind="nss", path=IOND):
    """Sulfate per sample (ppb) of the chosen kind, with sample tops and bottoms."""
    if kind not in SULFATE_KINDS:
        raise ValueError(f"unknown sulfate kind {kind!r}; choose from {SULFATE_KINDS}")
    top, bot, na, so4 = read_ions(path)
    if kind == "total":
        value = so4
    else:
        value = np.maximum(so4 - SEA_SALT_SO4_PER_NA * na, 0.0)
        if kind == "volcanic":
            med, mad = running_median(value)
            value = np.where(value > med + 2.0 * mad, value - med, 0.0)
    return top, bot, value


@functools.lru_cache(maxsize=None)
def depth_profile(kind="nss", path=IOND):
    """Sulfate on a regular depth grid from the surface to bedrock: inside a sample its value,
    in a gap the value interpolated between the neighbouring sample midpoints."""
    top, bot, value = sample_sulfate(kind, path)
    z = np.arange(0.0, BEDROCK_M, GRID_M) + GRID_M / 2
    out = np.interp(z, (top + bot) / 2, value)
    idx = np.searchsorted(top, z, side="right") - 1
    inside = (idx >= 0) & (z < bot[np.clip(idx, 0, None)])
    out[inside] = value[idx[inside]]
    return z, out


def year_slices(n_years, fraction=0.8, years=700.0, flood_age=4350.0):
    """Top and bottom depth (m) of the ice laid down in each model year 1..n_years."""
    y = np.arange(1, n_years + 1, dtype=float)
    split = (1.0 - fraction) * BEDROCK_M
    lower = BEDROCK_M / 1.0 - fraction * BEDROCK_M * np.minimum(y, years) / years        # depth reached by end of year
    upper_rate = split / max(flood_age - years, 1e-9)
    shallow = split - upper_rate * np.clip(y - years, 0.0, None)
    bottom_of_year = np.where(y <= years, lower, shallow)
    y0 = y - 1.0
    top_prev = np.where(y0 <= years, BEDROCK_M - fraction * BEDROCK_M * np.minimum(y0, years) / years,
                        split - upper_rate * np.clip(y0 - years, 0.0, None))
    deep, shal = np.maximum(top_prev, bottom_of_year), np.minimum(top_prev, bottom_of_year)
    return np.clip(shal, 0.0, BEDROCK_M), np.clip(deep, 0.0, BEDROCK_M)


@functools.lru_cache(maxsize=None)
def yearly(n_years=1000, sulfate="nss", fraction=0.8, years=700.0, flood_age=4350.0,
           factor_km2=LOADING_FACTOR_KM2, large="linear"):
    """Year-by-year series for model years 1..n_years.

    Returns a dict of arrays: year, top_m, bottom_m, sulfate_ppb, deposition (kg km-2 yr-1),
    loading_tg, tau, forcing (W m-2, negative), cut (fraction of sunlight).
    """
    if large not in LARGE_LOADING:
        raise ValueError(f"unknown large-loading rule {large!r}; choose from {LARGE_LOADING}")
    z, prof = depth_profile(sulfate)
    shallow, deep = year_slices(n_years, fraction, years, flood_age)
    edges = np.searchsorted(z, shallow), np.searchsorted(z, deep)
    csum = np.concatenate(([0.0], np.cumsum(prof)))
    count = np.maximum(edges[1] - edges[0], 1)
    conc = (csum[edges[1]] - csum[edges[0]]) / count
    empty = edges[1] <= edges[0]                       # slice thinner than the grid, or past the surface
    conc[empty] = np.interp((shallow[empty] + deep[empty]) / 2, z, prof)
    ice_kg_m2 = (deep - shallow) * RHO_ICE
    deposition = conc * 1e-9 * ice_kg_m2 * 1e6         # kg per km2 per year
    loading = deposition * factor_km2 / 1e9            # Tg (kg/km2 x km2 = kg; 1 Tg = 1e9 kg)
    if large == "crowley":
        loading_eff = np.where(loading > CROWLEY_THRESHOLD_TG,
                               CROWLEY_THRESHOLD_TG * (loading / CROWLEY_THRESHOLD_TG) ** (2.0 / 3.0), loading)
    else:
        loading_eff = loading
    tau = loading_eff / TG_PER_UNIT_TAU
    forcing = -FORCING_PER_UNIT_TAU * tau
    cut = np.clip(-forcing / ABSORBED_SUNLIGHT, 0.0, 0.95)
    return dict(year=np.arange(1, n_years + 1), top_m=shallow, bottom_m=deep, sulfate_ppb=conc,
                deposition=deposition, loading_tg=loading, tau=tau, forcing=forcing, cut=cut)


def cut_at(t_years, **settings):
    """Cut in sunlight at model times t (years since the Flood); each year holds its own value."""
    t = np.asarray(t_years, dtype=float)
    n = int(np.ceil(t.max())) if t.size else 1
    cut = yearly(max(n, 1), **settings)["cut"]
    return cut[np.clip(np.floor(t).astype(int), 0, cut.size - 1)]


def summary_table(series, blocks=((1, 100), (101, 200), (201, 300), (301, 400), (401, 500), (501, 600),
                                  (601, 700), (701, 800), (801, 1000))):
    lines = ["| Years | Depth (m) | Sulfate (ppb) | Deposition (kg/km² a year) | Load (Tg) | Optical depth | Cut in sunlight |",
             "|---|---|---|---|---|---|---|"]
    n = series["year"].size
    for a, b in blocks:
        if a > n:
            break
        s = slice(a - 1, min(b, n))
        lines.append(f"| {a}–{min(b, n)} | {series['bottom_m'][s].max():,.0f}–{series['top_m'][s].min():,.0f} | "
                     f"{series['sulfate_ppb'][s].mean():.0f} | {series['deposition'][s].mean():,.0f} | "
                     f"{series['loading_tg'][s].mean():,.0f} | {series['tau'][s].mean():.2f} | "
                     f"{100 * series['cut'][s].mean():.1f} % (max {100 * series['cut'][s].max():.0f} %) |")
    return "\n".join(lines)


def depth_to_year(depth_m, fraction=0.8, years=700.0, flood_age=4350.0):
    """Years after the Flood at which ice now at ``depth_m`` was laid down (bedrock = year 0)."""
    d = np.asarray(depth_m, float)
    split = (1.0 - fraction) * BEDROCK_M
    deep = years * (BEDROCK_M - d) / (fraction * BEDROCK_M)
    shallow = years + (flood_age - years) * (split - d) / split
    return np.where(d >= split, deep, shallow)


def year_to_depth(t_years, fraction=0.8, years=700.0, flood_age=4350.0):
    t = np.asarray(t_years, float)
    split = (1.0 - fraction) * BEDROCK_M
    return np.where(t <= years, BEDROCK_M - t * fraction * BEDROCK_M / years,
                    split - (t - years) * split / (flood_age - years))


def plot(path, fraction=0.8, years=700.0, flood_age=4350.0, n_years=1000, smooth=10):
    """Two panels on one time axis (years after the Flood): the measured sulfate, each sample placed at
    the year its depth maps to, and the cut in sunlight it gives (``smooth``-year means), against
    Oard's 25 % and the fading default. The same ice sits at the same x in both panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, ink2, muted, grid, base, surface = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
    blue, orange, aqua = "#2a78d6", "#eb6834", "#1baf7a"
    plt.rcParams.update({"font.size": 11, "axes.edgecolor": base, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.titlecolor": ink, "figure.facecolor": surface,
                         "axes.facecolor": surface, "savefig.facecolor": surface})
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 11), sharex=True, gridspec_kw=dict(hspace=0.42))
    when = dict(fraction=fraction, years=years, flood_age=flood_age)

    top, bot, nss = sample_sulfate("nss")
    _, _, volc = sample_sulfate("volcanic")
    t_mid = depth_to_year((top + bot) / 2, **when)
    order = np.argsort(t_mid)
    a1.plot(t_mid[order], np.maximum(nss[order], 0.5), color=blue, lw=0.6, label="non-sea-salt sulfate, each sample")
    flag = volc > 0
    a1.scatter(t_mid[flag], nss[flag], s=10, color=aqua, lw=0, zorder=3,
               label=f"samples counted as volcanic spikes ({flag.sum():,})")
    a1.set_yscale("log"); a1.set_ylim(10, 2000)
    a1.set_ylabel("sulfate in the ice (ppb, log scale)")
    a1.set_title("Sulfate measured in the GISP2 ice core, each sample placed at the year its depth gives",
                 loc="left", fontsize=13, y=1.2)
    a1.text(0, 1.13, f"Mayewski et al. 1997, NOAA NCEI: {top.size:,} samples from 2.6 m to 3,040 m. Bedrock (3,053 m) is year 0; "
            f"the bottom {fraction:.0%} of the core (to {(1 - fraction) * BEDROCK_M:,.0f} m)\nis spread evenly over years 0-{years:,.0f}, "
            f"the top {1 - fraction:.0%} over years {years:,.0f}-{flood_age:,.0f}. All sulfate (not drawn) is within a few % of non-sea-salt.",
            transform=a1.transAxes, color=ink2, fontsize=9.5, va="bottom")
    depth_ax = a1.secondary_xaxis("top", functions=(lambda t: year_to_depth(t, **when), lambda d: depth_to_year(d, **when)))
    depth_ax.set_xticks([3000, 2800, 2600, 2400, 2200, 2000, 1800, 1600, 1400, 1200, 1000, 800, 600])
    depth_ax.set_xlabel("depth in the core (m)", color=ink2, fontsize=10)
    depth_ax.tick_params(colors=ink2, labelsize=9)
    marks = ((float(depth_to_year(2808.0, **when)), "folded basal ice | glacial ice"),
             (float(depth_to_year(1678.0, **when)), "glacial | Holocene ice"),
             (years, f"bottom {fraction:.0%} ends"))
    for y, txt in marks:
        for ax in (a1, a2):
            ax.axvline(y, color=grid, lw=1, zorder=0)
        a2.text(y + 6, 98, txt, color=muted, fontsize=9, rotation=90, va="top")
    a1.tick_params(labelbottom=True)

    def mean(x):
        k = np.ones(smooth) / smooth
        return np.convolve(x, k, mode="same")

    yrs = np.arange(1, n_years + 1)
    cases = [("non-sea-salt sulfate", dict(sulfate="nss"), blue),
             ("non-sea-salt, very large loads damped (Crowley)", dict(sulfate="nss", large="crowley"), orange),
             ("volcanic spikes only", dict(sulfate="volcanic"), aqua)]
    for label, kw, col in cases:
        cut = 100 * yearly(n_years, fraction=fraction, years=years, flood_age=flood_age, **kw)["cut"]
        line = mean(cut)
        a2.plot(yrs, line, color=col, lw=2, label=label)
    a2.axhline(25, color=ink2, lw=1.2, ls="--")
    a2.text(n_years - 5, 26, "Oard: 25 %, held", ha="right", va="bottom", color=ink2, fontsize=10)
    a2.plot(yrs, 25 * np.exp(-(yrs - 0.5) / 200), color=muted, lw=1.4, ls=":",
            label="this project's default: 25 %, fading (200-year e-folding)")
    a2.set_xlim(0, n_years); a2.set_ylim(0, 100)
    a2.set_xlabel("years after the Flood")
    a2.set_ylabel(f"cut in sunlight (%, {smooth}-year means)")
    a2.set_title(f"Aerosol implied by that sulfate, if the bottom {fraction:.0%} of the core formed in {years:,.0f} years", loc="left", y=1.04,
                 fontsize=13, pad=26)
    a2.text(0, 1.02, f"{fraction * BEDROCK_M / years:.1f} m of ice a year. Sulfate laid down x 2 × 10⁹ km² (Gao et al. 2007) = global load; "
            "÷ 150 Tg = optical depth;\n× −20 W/m² = forcing, taken as a share of the 240 W/m² of sunlight absorbed. "
            "All sulfate (not drawn) stays within 5 points of non-sea-salt.",
            transform=a2.transAxes, color=ink2, fontsize=9.5)
    for ax in (a1, a2):
        ax.grid(True, color=grid, lw=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.legend(loc="upper right" if ax is a1 else "upper center", frameon=False, fontsize=10,
                  labelcolor=ink2, ncol=1 if ax is a1 else 2, bbox_to_anchor=None if ax is a1 else (0.5, -0.13),
                  markerscale=2)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sulfate", choices=SULFATE_KINDS, default="nss")
    ap.add_argument("--fraction", type=float, default=0.8, help="bottom share of the core laid down first (default 0.8)")
    ap.add_argument("--years", type=float, default=700.0, help="years it took (default 700)")
    ap.add_argument("--flood-age", type=float, default=4350.0, help="years from the Flood to today (default 4,350)")
    ap.add_argument("--factor", type=float, default=LOADING_FACTOR_KM2, help="deposition-to-loading factor, km² (default 2e9)")
    ap.add_argument("--large", choices=LARGE_LOADING, default="linear", help="damping of very large loadings (default linear)")
    ap.add_argument("--n-years", type=int, default=1000, help="model years to compute (default 1,000)")
    ap.add_argument("--plot", default=None, help="save the two-panel figure to this PNG")
    ap.add_argument("--write", default=None, help="write 'year cut' lines to this file (for PlaSim's run_years.py --cut-file)")
    args = ap.parse_args(argv)
    s = yearly(args.n_years, args.sulfate, args.fraction, args.years, args.flood_age, args.factor, args.large)
    print(f"GISP2 {args.sulfate} sulfate; bottom {args.fraction:.0%} of the core in {args.years:,.0f} years "
          f"({args.fraction * BEDROCK_M / args.years:.2f} m of ice a year), the rest by year {args.flood_age:,.0f}; "
          f"loading factor {args.factor:.2g} km², {args.large} for large loadings\n")
    print(summary_table(s))
    if args.plot:
        print("\nwrote", plot(args.plot, args.fraction, args.years, args.flood_age, args.n_years))
    if args.write:
        with open(args.write, "w") as f:
            f.write(f"# GISP2 {args.sulfate} sulfate, fraction {args.fraction}, years {args.years}, flood_age {args.flood_age}, "
                    f"factor {args.factor:g} km2, large {args.large}\n# year cut\n")
            for y, c in zip(s["year"], s["cut"]):
                f.write(f"{y} {c:.5f}\n")
        print(f"\nwrote {args.write}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
