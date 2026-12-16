#!/usr/bin/env python3
"""Snow storms a year at Greenland's summit in PlaSim, against one storm per GISP2 layer.

    python summit_storms.py [--plot summit_storms.png] [--recompute]

The young-earth reading of the core used here lays the bottom 80 % of GISP2
(by depth) down in 700 years, 3.49 m of ice a year. If each counted layer is
one storm rather than one year, model year y must hold every layer in its
3.49 m slice of the core: the slice from bedrock - y x 3.49 m up to
bedrock - (y - 1) x 3.49 m. The layer count is the core's own timescale (Meese
et al. 1997, ages of the dated samples); it stops at 2,808 m, so the first 70
model years (the folded basal ice) have no count.

PlaSim counts, at its summit cell (74.7 N, 320.6 E, ground 981 m):
    storm     a spell of consecutive snow days (each >= 1 mm of water) totalling >= 5 mm of water
    snow day  a day with >= 1 mm of water as snow (the most generous count: every snow day its own layer)
Lines are 11-year running means. The present-day run (summit on 2,942 m of ice) is
drawn for scale.
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import os
import sys

import numpy as np

import core_aerosol as ca

FLOOD_GCM = os.path.expanduser("~/flood_gcm")
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "results", "summit_storms_cache.npz")
RUNS = ("flood_held25", "flood_b1", "flood_core_nss_crowley")
LABELS = {"flood_held25": "Oard: 25 % held", "flood_b1": "Fading 25 %",
          "flood_core_nss_crowley": "Ice-core sulfate, damped", "control_present": "PlaSim today"}
COLORS = {"flood_held25": "#2a78d6", "flood_b1": "#eb6834", "flood_core_nss_crowley": "#1baf7a"}
FRACTION, YEARS = 0.8, 700


def _plasim_summit():
    spec = importlib.util.spec_from_file_location("plasim_greenland_summit",
                                                  os.path.join(FLOOD_GCM, "analysis", "greenland_summit.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def count_year(daily_mm):
    """Snow days and storms in one year of daily snowfall (mm of water)."""
    snow = daily_mm >= 1.0
    storms, total = 0, 0.0
    for d, s in zip(daily_mm, snow):
        if s:
            total += d
        else:
            storms += total >= 5.0
            total = 0.0
    storms += total >= 5.0
    return int(snow.sum()), int(storms)


def run_counts(name, gs):
    run = os.path.join(FLOOD_GCM, "runs", name)
    g = gs.grid(run)
    rows = []
    for p in sorted(glob.glob(os.path.join(run, "years", "y????.npz"))):
        year = int(os.path.basename(p)[1:5])
        daily = np.load(p)["snowfall"][:365, g["gi"], g["gj"]] * 86400e3
        rows.append((year,) + count_year(daily))
    return np.array(rows)


def counts(recompute=False):
    """{run: array of (year, snow days, storms)}, cached while the runs' year counts are unchanged."""
    names = RUNS + ("control_present",)
    sizes = [len(glob.glob(os.path.join(FLOOD_GCM, "runs", n, "years", "y????.npz"))) for n in names]
    if not recompute and os.path.exists(CACHE):
        d = np.load(CACHE)
        if list(d["sizes"]) == sizes:
            return {n: d[n] for n in names}
    gs = _plasim_summit()
    out = {n: run_counts(n, gs) for n in names}
    out["control_present"] = out["control_present"][out["control_present"][:, 0] >= 2]   # year 1 spins up
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    np.savez(CACHE, sizes=np.array(sizes), **out)
    return out


def layers_per_year(fraction=FRACTION, years=YEARS):
    """Counted GISP2 layers in each model year's slice of the core (NaN where the core is undated)."""
    top, bot, _, _ = ca.read_ions()
    age = ca.read_ages()
    ok = np.isfinite(age)
    d, a = ((top + bot) / 2)[ok], age[ok]
    a = np.maximum.accumulate(a[np.argsort(d)])
    d = np.sort(d)
    rate = fraction * ca.BEDROCK_M / years
    y = np.arange(1, years + 1)
    deep, shallow = ca.BEDROCK_M - (y - 1) * rate, ca.BEDROCK_M - y * rate
    n = np.interp(deep, d, a) - np.interp(shallow, d, a)
    n[deep > d.max()] = np.nan
    total = float(np.interp(ca.BEDROCK_M - fraction * ca.BEDROCK_M, d, a))
    return y, n, float(a.max() - total), rate


def running_mean(x, n=11):
    k = np.ones(n) / n
    return np.convolve(np.pad(x.astype(float), n // 2, mode="edge"), k, "valid")


def plot(data, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, ink2, muted, grid, base, surface = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
    plt.rcParams.update({"font.size": 10.5, "axes.edgecolor": base, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.titlecolor": ink, "figure.facecolor": surface,
                         "axes.facecolor": surface, "savefig.facecolor": surface})
    y, need, total, rate = layers_per_year()
    fig, axes = plt.subplots(2, 1, figsize=(12, 10.5), sharex=True, gridspec_kw=dict(hspace=0.16))
    ctrl = data["control_present"]
    for ax, col, what in ((axes[0], 2, "Storms a year"), (axes[1], 1, "Snow days a year")):
        ax.plot(y, need, color=ink, lw=2.2, label="one storm per GISP2 layer (that year's slice of the core)")
        ax.axhline(total / YEARS, color=ink, lw=1.2, ls="--",
                   label=f"same, spread evenly: {total / YEARS:.0f} a year ({total:,.0f} layers in 700 years)")
        for name in RUNS:
            a = data[name]
            ax.plot(a[:, 0], np.maximum(running_mean(a[:, col]), 1e-3), color=COLORS[name], lw=2,
                    label=f"PlaSim, {LABELS[name]} ({len(a)} years)")
        ax.axhline(ctrl[:, col].mean(), color=muted, lw=1.4, ls=":",
                   label=f"PlaSim today: {ctrl[:, col].mean():.0f} a year (summit on 2,942 m of ice)")
        ax.set_yscale("log")
        ax.set_ylim(0.5, 3000)
        ax.set_title(what, loc="left", fontsize=12.5)
        ax.grid(True, color=grid, lw=0.6, which="major")
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.axvspan(0, 70.3, color=grid, alpha=0.5, lw=0)
    axes[0].text(35, 1500, "folded\nbasal ice:\nno layer\ncount", ha="center", va="top", fontsize=9, color=ink2)
    axes[0].legend(loc="upper right", frameon=False, fontsize=9.5, labelcolor=ink2)
    axes[0].text(1.0, 1.02, "storm: a spell of snow days (each ≥ 1 mm of water) adding up to ≥ 5 mm of water",
                 transform=axes[0].transAxes, fontsize=9.5, color=muted, ha="right", va="bottom")
    axes[1].text(1.0, 1.02, "snow day: ≥ 1 mm of water as snow; the most generous count, every snow day its own layer",
                 transform=axes[1].transAxes, fontsize=9.5, color=muted, ha="right", va="bottom")
    axes[1].set_xlabel("years after the Flood")
    axes[1].set_xlim(0, YEARS)
    fig.suptitle("Greenland's summit: snow storms in PlaSim against one storm per GISP2 layer",
                 x=0.125, ha="left", fontsize=14, color=ink, y=0.975)
    fig.text(0.125, 0.927, f"Bottom 80 % of the core in 700 years ({rate:.2f} m of ice a year); layers counted by the "
             "core's own timescale (Meese et al. 1997), down to 2,808 m.\nPlaSim's summit cell: 74.7° N, ground 981 m. "
             "Lines are 11-year means; log scale.", fontsize=10, color=ink2)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--plot", default="summit_storms.png")
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args(argv)
    data = counts(args.recompute)
    y, need, total, rate = layers_per_year()
    print(f"GISP2 layers in the dated part of the bottom 80 %: {total:,.0f} ({total / YEARS:.0f} a year over 700)")
    print("| Run | Years | Storms a year: min / mean / max | Snow days a year: min / mean / max | "
          "Storms in years 71–end vs layers | Snow days in years 71–end vs layers |")
    print("|---|---|---|---|---|---|")
    for name in RUNS + ("control_present",):
        a = data[name]
        late = a[:, 0] > 70
        last = int(a[-1, 0])
        need_sum = np.nansum(need[70:min(last, YEARS)])
        ratio = (lambda col: f"{a[late, col].sum():,.0f} of {need_sum:,.0f} ({a[late, col].sum() / need_sum:.1%})") \
            if name != "control_present" else (lambda col: "–")
        print(f"| {LABELS[name]} | {len(a)} | {a[:, 2].min():.0f} / {a[:, 2].mean():.1f} / {a[:, 2].max():.0f} | "
              f"{a[:, 1].min():.0f} / {a[:, 1].mean():.0f} / {a[:, 1].max():.0f} | {ratio(2)} | {ratio(1)} |")
    print("wrote", plot(data, args.plot))
    return 0


if __name__ == "__main__":
    sys.exit(main())
