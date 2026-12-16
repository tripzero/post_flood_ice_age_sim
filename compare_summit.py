#!/usr/bin/env python3
"""Greenland's summit in the box model and in PlaSim, under three aerosol histories.

    python compare_summit.py [--years 700] [--plot summit_comparison.png] [--recompute]

One column per aerosol history:

    Oard: 25 % held          box: volcanic_profile 'constant'   PlaSim: runs/flood_held25
    Fading 25 %              box: the default (200-year fade)   PlaSim: runs/flood_b1
    Ice-core sulfate, damped box: profile 'core', nss, crowley  PlaSim: runs/flood_core_nss_crowley

Top row: ice at the summit, as snow left at its lowest point in the year (the
part that survived the summer), in metres of ice, on a log scale. The box model
is its transect at 72.6 N on 981 m of ground (Modes A and B); PlaSim is its
summit cell, 74.7 N on 981 m. The grey line is the 3.49 m of ice a year the
young-earth reading of the core needs (bottom 80 % in 700 years).
Bottom row: the cut in sunlight that drove both models.

PlaSim runs are read as far as they have got; a run still going shows its
latest year. The box-model runs take about 10 minutes and are cached in
results/summit_box_cache.npz; --recompute redoes them.
"""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import os
import sys
from dataclasses import replace

import numpy as np

import core_aerosol as ca
import greenland_summit as box_summit
import physics as ph

FLOOD_GCM = os.path.expanduser("~/flood_gcm")
RHO_WATER_PER_ICE = 1000.0 / 917.0
YARDSTICK = 0.8 * ca.BEDROCK_M / 700.0          # m of ice a year
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "summit_box_cache.npz")

CASES = [
    dict(title="Oard: 25 % held", params=dict(volcanic_profile="constant"), dimming=0.25, plasim="flood_held25"),
    dict(title="Fading 25 % (200-year e-folding)", params={}, dimming=0.25, plasim="flood_b1"),
    dict(title="Ice-core sulfate, non-sea-salt, damped",
         params=dict(volcanic_profile="core", core_sulfate="nss", core_large="crowley"), dimming=1.0,
         plasim="flood_core_nss_crowley"),
]


def plasim_summit(run):
    """Year and summit ice (m of ice that survived the summer) from a PlaSim run, as far as it has got."""
    path = os.path.join(FLOOD_GCM, "analysis", "greenland_summit.py")
    spec = importlib.util.spec_from_file_location("plasim_greenland_summit", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    with contextlib.redirect_stdout(io.StringIO()):
        rows = mod.summarize(os.path.join(FLOOD_GCM, "runs", run), 10 ** 6)
    year = np.array([r["year"] for r in rows])
    ice = np.array([r["left"] for r in rows]) * RHO_WATER_PER_ICE / 1e3
    return year, ice


def box_runs(years=700, recompute=False):
    """cut, Mode A and Mode B summit ice per case, from the cache when it holds this many years."""
    if not recompute and os.path.exists(CACHE):
        d = np.load(CACHE)
        if int(d["years"]) == years:
            return [dict(cut=d[f"cut{i}"], box_a=d[f"a{i}"], box_b=d[f"b{i}"]) for i in range(len(CASES))]
    out, flat = [], dict(years=years)
    for i, case in enumerate(CASES):
        p = replace(ph.Params(), **case["params"])
        res, tr = box_summit.run(years, 30.0, case["dimming"], params=p, elevations=(981.0,))
        r = dict(cut=np.asarray(res["B"]["dimming"])[:years],
                 box_a=box_summit.site_rows(tr, "A")[0]["ice"][:years],
                 box_b=box_summit.site_rows(tr, "B")[0]["ice"][:years])
        out.append(r)
        flat.update({f"cut{i}": r["cut"], f"a{i}": r["box_a"], f"b{i}": r["box_b"]})
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    np.savez(CACHE, **flat)
    return out


def compute(years=700, recompute=False):
    out = []
    for case, box in zip(CASES, box_runs(years, recompute)):
        py, pice = plasim_summit(case["plasim"])
        out.append(dict(case, **box, plasim_year=py[py <= years], plasim_ice=pice[py <= years]))
    return out


def plot(cases, path, years=700):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, ink2, muted, grid, base, surface = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
    blue, orange, aqua = "#2a78d6", "#eb6834", "#1baf7a"
    plt.rcParams.update({"font.size": 10.5, "axes.edgecolor": base, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.titlecolor": ink, "figure.facecolor": surface,
                         "axes.facecolor": surface, "savefig.facecolor": surface})
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.6), sharex=True, sharey="row",
                             gridspec_kw=dict(height_ratios=[3, 1.1], hspace=0.12, wspace=0.08))
    yr = np.arange(1, years + 1)
    floor = 0.1
    for col, c in enumerate(cases):
        top, bot = axes[0, col], axes[1, col]
        top.plot(yr, YARDSTICK * yr, color=muted, lw=1.2, ls="--",
                 label=f"ice-core assumption: {YARDSTICK:.2f} m of ice a year")
        series = [(c["box_a"], yr, aqua, "box model, Mode A"),
                  (c["box_b"], yr, blue, "box model, Mode B"),
                  (c["plasim_ice"], c["plasim_year"], orange, "PlaSim")]
        for ice, x, color, label in series:
            y = np.where(ice >= floor, ice, np.nan)
            top.plot(x, y, color=color, lw=2, label=label)
            if ice.size and ice[-1] >= 1.0:          # end value: Mode B's below its line, the others above
                below = label.endswith("Mode B")
                top.annotate(f"{ice[-1]:.0f} m", (x[-1], ice[-1]), xytext=(-2, -5 if below else 5),
                             textcoords="offset points", ha="right", va="top" if below else "bottom",
                             fontsize=9.5, color=ink2)
        pmax = c["plasim_ice"].max() if c["plasim_ice"].size else 0.0
        last = int(c["plasim_year"][-1]) if c["plasim_year"].size else 0
        running = not os.path.exists(os.path.join(FLOOD_GCM, "runs", c["plasim"], "DONE")) and \
            not os.path.exists(os.path.join(FLOOD_GCM, "runs", c["plasim"], "STOPPED")) and c["plasim"] == "flood_core_nss_crowley"
        notes = []
        if last < years:
            notes.append(f"PlaSim {'running, at' if running else 'stopped at'} year {last}")
        if 0.0 < pmax < 1.0:
            notes.append(f"PlaSim's most: {pmax:.1f} m, year {int(c['plasim_year'][np.argmax(c['plasim_ice'])])}")
        elif pmax == 0.0:
            notes.append("PlaSim: no snow has survived a summer yet")
        elif c["plasim_ice"][-1] < 0.1:              # built some ice, then lost it
            k = int(np.argmax(c["plasim_ice"]))
            gone = next((int(y) for y, v in zip(c["plasim_year"][k:], c["plasim_ice"][k:]) if v <= 0.0), None)
            notes.append(f"PlaSim's most: {pmax:.1f} m, year {int(c['plasim_year'][k])}"
                         + (f",\nall melted by year {gone}" if gone else ""))
        if notes:                                    # lift the note when PlaSim has ice along the bottom right
            late = c["plasim_year"] > 0.45 * years
            lift = bool(np.any(c["plasim_ice"][late] >= floor))
            top.text(0.98, 0.47 if lift else 0.03, "\n".join(notes), transform=top.transAxes, ha="right",
                     va="bottom", fontsize=9, color=ink2)
        top.set_title(c["title"], loc="left", fontsize=12)
        top.set_yscale("log")
        top.set_ylim(floor, 4000)
        bot.plot(yr, 100 * c["cut"], color=ink2, lw=1.4)
        bot.set_ylim(0, 30)
        bot.set_xlabel("years after the Flood")
        for ax in (top, bot):
            ax.grid(True, color=grid, lw=0.6)
            ax.set_axisbelow(True)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        bot.set_xlim(0, years)
    axes[0, 0].set_ylabel("ice at the summit (m of ice, log scale)")
    axes[1, 0].set_ylabel("cut in sunlight (%)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=10, labelcolor=ink2,
               bbox_to_anchor=(0.5, -0.04))
    for col in range(3):
        axes[1, col].text(0.98, 0.08, "the same cut drives both models", transform=axes[1, col].transAxes,
                          ha="right", va="bottom", fontsize=8.5, color=muted) if col == 0 else None
    fig.suptitle("Greenland's summit (981 m ground): ice that survived the summer, box model and PlaSim, "
                 "under three aerosol histories", x=0.125, ha="left", fontsize=13.5, color=ink, y=0.985)
    fig.text(0.125, 0.935, "Box model: its transect at 72.6° N. PlaSim: its summit cell, 74.7° N. Both start from a "
             "30 °C ocean with Greenland's ice removed. Ice below 0.1 m is not drawn.",
             fontsize=10, color=ink2)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--years", type=int, default=700)
    ap.add_argument("--plot", default="summit_comparison.png")
    ap.add_argument("--recompute", action="store_true", help="rerun the box model instead of using the cache")
    args = ap.parse_args(argv)
    cases = compute(args.years, args.recompute)
    print(f"| Aerosol | Mean cut, years 1–{args.years} | Box A at 100 / 300 / {args.years} | "
          f"Box B at 100 / 300 / {args.years} | PlaSim at 100 / 300 / last year | PlaSim years run |")
    print("|---|---|---|---|---|---|")
    for c in cases:
        def at(ice, x, y):
            k = np.nonzero(x == y)[0]
            return f"{ice[k[0]]:.1f}" if k.size else "–"
        yr = np.arange(1, args.years + 1)
        py, pi = c["plasim_year"], c["plasim_ice"]
        print(f"| {c['title']} | {c['cut'].mean():.0%} | "
              f"{at(c['box_a'], yr, 100)} / {at(c['box_a'], yr, 300)} / {at(c['box_a'], yr, args.years)} m | "
              f"{at(c['box_b'], yr, 100)} / {at(c['box_b'], yr, 300)} / {at(c['box_b'], yr, args.years)} m | "
              f"{at(pi, py, 100)} / {at(pi, py, 300)} / {pi[-1] if pi.size else 0:.1f} m (year {py[-1] if py.size else 0}) | "
              f"{py.size} |")
    print(f"yardstick: {YARDSTICK:.2f} m a year = {YARDSTICK * args.years:,.0f} m by year {args.years}")
    print("wrote", plot(cases, args.plot, args.years))
    return 0


if __name__ == "__main__":
    sys.exit(main())
