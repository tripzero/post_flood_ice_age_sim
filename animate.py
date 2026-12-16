#!/usr/bin/env python3
"""Map animation of the growing season through a run.

    python animate.py                       # Mode B, default scenario -> growing_days_mode_B.webm
    python animate.py --mode A --step 5
    python animate.py --profile constant --out growing_days_mode_B_held25.webm   # 25 % held throughout

Every map cell is coloured by the transect's value for its latitude and its
height above the sea of the time, and the coastline follows the model's sea
level.  The climate model has no geography: two places at the same latitude and
height always get the same colour.  The map is drawn at the relief grid's own
resolution (10 arc-minutes, 2160 x 1080 cells) and encoded as lossless VP9 in RGB,
which browsers decode exactly (lossless RGB H.264 is decoded with wrong colours by Chrome).
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

import landarea
import physics as ph
import simulator as sim
import transect

HERE = os.path.dirname(os.path.abspath(__file__))
RELIEF = os.path.join(HERE, "data", "relief_10m.npz")
SURFACE, INK, INK2, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"

# class colours: neutral chrome for what is not land with a value, one green ramp for the season length
CLASSES = (
    ("sea", "#cfdcea"),
    ("land today, under water then", "#9db7d3"),
    ("not assessed: above {cap:,.0f} m or poleward of {maxlat:.0f}°", "#c3c2b7"),
    ("no growing season", "#f3f2ee"),
    ("1–89 days", "#86c47d"),
    ("90–179 days", "#55a94c"),
    ("180–269 days", "#2a8a2c"),
    ("270–365 days", "#0a5a13"),
    ("today's coastline", "#52514e"),
)
SEA, FLOODED, UNASSESSED, NONE, COAST = 0, 1, 2, 3, 8
DAY_EDGES = (1.0, 90.0, 180.0, 270.0)
PLACES = (("Ararat", 39.7, 44.3, (10, 8)), ("Babylon", 32.5, 44.4, (10, -16)))
WIDTH, HEIGHT, DPI = 2400, 1350, 100            # frame; the map inside is exactly 2160 x 1080


def _history(p):
    return {"decay": f"fading with a {p.volcanic_decay:.0f}-year e-folding time",
            "sustained": f"held {p.volcanic_duration:.0f} years then fading",
            "periodic": f"one eruption every {p.eruption_interval:.0f} years",
            "constant": "held throughout",
            "core": f"from the GISP2 sulfate ({p.core_sulfate}, {p.core_large})"}[p.volcanic_profile]


def _hex(c):
    return [int(c[i:i + 2], 16) for i in (1, 3, 5)]


def load_relief(path=RELIEF):
    with np.load(path) as d:
        return d["lat"].astype(float), d["lon"].astype(float), d["z"].astype(np.float32)


def classify(z, lat, days_grid, lats, elevs, sea_level, cap):
    """Class index for every map cell in one year."""
    step = elevs[1] - elevs[0]
    by_row = np.stack([np.interp(np.abs(lat), lats, days_grid[:, j]) for j in range(elevs.size)], axis=1)
    height = z - sea_level
    pos = np.clip(height / step, 0.0, elevs.size - 1 - 1e-6)
    i0 = pos.astype(np.intp)
    frac = pos - i0
    rows = np.arange(lat.size)[:, None]
    days = (1.0 - frac) * by_row[rows, i0] + frac * by_row[rows, i0 + 1]
    land = height > 0.0
    cls = np.full(z.shape, SEA, np.uint8)
    cls[(z > 0.0) & ~land] = FLOODED
    season = (NONE + sum((days >= e).astype(np.uint8) for e in DAY_EDGES)).astype(np.uint8)
    cls[land] = season[land]
    cls[land & ((z > cap) | (np.abs(lat) > lats.max())[:, None])] = UNASSESSED
    return cls


def coastline(z):
    """Cells on today's shoreline (land next to sea)."""
    land = z > 0.0
    edge = np.zeros_like(land)
    edge[:, 1:] |= land[:, 1:] != land[:, :-1]
    edge[1:, :] |= land[1:, :] != land[:-1, :]
    return edge & land


def build(mode="B", t_ocean0=30.0, dimming=0.25, years=1000, cap=transect.ARARAT_ELEVATION_M,
          params: ph.Params = ph.Params()):
    """Run the scenario and the transect on a finer latitude grid for the map."""
    res = sim.run_comparison(t_ocean0, dimming, years=years, params=params)
    tr = transect.run_transect(res, t_ocean0, dimming, params=params, latitudes=np.arange(0.0, 70.1, 2.5),
                               ararat_elevation=cap, k_scales=(1.0,))
    m = "AB".index(mode)
    return res[mode], tr["grow_days"][:, 0, m], tr


def render(out, mode="B", step=2, fps=25, t_ocean0=30.0, dimming=0.25, years=1000,
           cap=transect.ARARAT_ELEVATION_M, poster=None, poster_year=400, params: ph.Params = ph.Params()):
    series, days, tr = build(mode, t_ocean0, dimming, years, cap, params)
    lats, elevs = tr["latitudes"], tr["elevations"]
    lat, lon, z = load_relief()
    hyp = landarea.load_hypsometry()
    coast = coastline(z)
    lut = np.array([_hex(c) for _, c in CLASSES], np.uint8)
    today_area = landarea.growable_area(tr["today"]["grow_days"][0], lats, elevs, hyp, 0.0, cap=cap) / 1e6
    shape_t = ph.aerosol_shape(series["year"] - 0.5, params)

    plt.rcParams.update({"font.family": "sans-serif", "figure.facecolor": SURFACE, "savefig.facecolor": SURFACE})
    fig = plt.figure(figsize=(WIDTH / DPI, HEIGHT / DPI), dpi=DPI)
    ax = fig.add_axes([120 / WIDTH, 150 / HEIGHT, 2160 / WIDTH, 1080 / HEIGHT])
    image = ax.imshow(np.zeros(z.shape + (3,), np.uint8), origin="lower", extent=(-180, 180, -90, 90),
                      interpolation="nearest", aspect="auto")
    ax.set_xticks([])
    ax.set_yticks([-60, -30, 0, 30, 60])
    ax.set_yticklabels(["60°S", "30°S", "0°", "30°N", "60°N"], color=INK2, fontsize=13)
    ax.tick_params(length=0, pad=8)
    for side in ax.spines.values():
        side.set_color("#c3c2b7")
    halo = [pe.withStroke(linewidth=4, foreground=SURFACE)]
    for name, plat, plon, offset in PLACES:
        ax.plot([plon], [plat], "o", ms=9, mfc=SURFACE, mec=INK, mew=2)
        ax.annotate(name, (plon, plat), xytext=offset, textcoords="offset points", fontsize=14, color=INK,
                    fontweight="bold", path_effects=halo)

    label = {"A": "Mode A (uncoupled)", "B": "Mode B (energy-conserving)"}[mode]
    fig.text(0.05, 0.972, f"Growing season after the Flood: {label}", fontsize=27, fontweight="bold",
             color=INK, va="top")
    fig.text(0.05, 0.928, f"Days per year with mean temperature above {transect.GROWING_THRESHOLD_C:.0f} °C.  "
             f"Ocean starts at {t_ocean0:g} °C; "
             f"{'volcanic dimming' if params.volcanic_profile == 'core' else f'{dimming:.0%} volcanic dimming'} "
             f"{'worldwide' if params.dim_over_ocean else 'over land only'}, {_history(params)}.  "
             "Zonal model on real terrain: climate varies only with latitude and height above the sea.",
             fontsize=13.5, color=INK2, va="top")
    year_text = fig.text(0.95, 0.975, "", fontsize=34, fontweight="bold", color=INK, va="top", ha="right")
    status = fig.text(0.05, 0.094, "", fontsize=16, color=INK, va="top")

    order = (7, 6, 5, 4, 3, 2, 0, 1)
    handles = [Patch(facecolor=CLASSES[i][1], edgecolor="#c3c2b7",
                     label=CLASSES[i][0].format(cap=cap, maxlat=lats.max())) for i in order]
    handles.append(plt.Line2D([], [], color=CLASSES[COAST][1], lw=2, label=CLASSES[COAST][0]))
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.045, 0.004), ncol=5, frameon=False,
               fontsize=13.5, labelcolor=INK2, columnspacing=1.8, handlelength=1.6)

    def draw(year):
        i = year - 1
        level = float(series["sea_level_vs_today"][i])
        cls = classify(z, lat, days[i], lats, elevs, level, cap)
        cls[coast] = COAST
        image.set_data(lut[cls])
        area = landarea.growable_area(days[i], lats, elevs, hyp, level, cap=cap) / 1e6
        year_text.set_text(f"Year {year:,}")
        status.set_text(
            f"Sea level {level:+.0f} m vs. today      Mean ocean {series['t_ocean_mean'][i]:.1f} °C      "
            f"Volcanic dimming {dimming * shape_t[i]:.0%}      "
            f"Land with at least {transect.VIABLE_DAYS} growing days: {area:.0f} million km² (today {today_area:.0f})")
        fig.canvas.draw()
        return np.asarray(fig.canvas.buffer_rgba())[..., :3]

    if poster:
        draw(min(poster_year, years))
        fig.savefig(poster, dpi=DPI)

    frames = list(range(1, years + 1, step))
    if frames[-1] != years:
        frames.append(years)
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{WIDTH}x{HEIGHT}",
           "-r", str(fps), "-i", "-", "-c:v", "libvpx-vp9", "-lossless", "1", "-pix_fmt", "gbrp",
           "-row-mt", "1", "-threads", "16", "-cpu-used", "5", out]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    try:
        for n, year in enumerate(frames):
            frame = draw(year).tobytes()
            hold = fps if n == 0 else 2 * fps if n == len(frames) - 1 else 1     # pause on the first and last year
            for _ in range(hold):
                proc.stdin.write(frame)
            if n % 50 == 0:
                print(f"  frame {n + 1}/{len(frames)} (year {year})", file=sys.stderr, flush=True)
    finally:
        proc.stdin.close()
        code = proc.wait()
    plt.close(fig)
    if code:
        raise RuntimeError(f"ffmpeg exited with status {code}")
    return out


def to_webp(video):
    """Copy a finished animation to a lossless animated WebP beside it (pixel-identical frames)."""
    out = os.path.splitext(video)[0] + ".webp"
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", video, "-c:v", "libwebp_anim", "-lossless", "1",
                    "-compression_level", "4", "-pix_fmt", "bgra", "-loop", "0", out], check=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=("A", "B"), default="B")
    ap.add_argument("--t-ocean", type=float, default=30.0)
    ap.add_argument("--dimming", type=float, default=25.0, help="percent")
    ap.add_argument("--years", type=int, default=1000)
    ap.add_argument("--step", type=int, default=2, help="model years per frame (default 2)")
    ap.add_argument("--fps", type=int, default=25)
    ap.add_argument("--ararat-elevation", type=float, default=transect.ARARAT_ELEVATION_M)
    ap.add_argument("--snow-albedo", type=float, default=None)
    ap.add_argument("--land-only", action="store_true", help="dimming over land only (default: worldwide)")
    ap.add_argument("--original-brief", action="store_true",
                    help="dimming over land only, held 500 years, then a 50-year fade")
    ap.add_argument("--decay", type=float, default=None, help="e-folding time of the fade, years")
    ap.add_argument("--profile", choices=("decay", "constant", "core"), default="decay",
                    help="aerosol history: fading from year 0 (default), held at --dimming throughout "
                         "(Oard's 25 %% held), or the GISP2 non-sea-salt sulfate with large loads damped")
    ap.add_argument("--out", default=None)
    ap.add_argument("--poster", default=None, help="also save one frame as a PNG")
    ap.add_argument("--poster-year", type=int, default=400)
    ap.add_argument("--no-webp", action="store_true", help="skip the lossless animated WebP copy")
    args = ap.parse_args(argv)
    from dataclasses import replace
    params = replace(ph.Params(), dim_over_ocean=not args.land_only)
    if args.original_brief:
        params = replace(params, dim_over_ocean=False, volcanic_profile="sustained", volcanic_duration=500.0,
                         volcanic_decay=50.0)
    if args.decay is not None:
        params = replace(params, volcanic_decay=args.decay)
    if args.profile == "constant":
        params = replace(params, volcanic_profile="constant")
    elif args.profile == "core":
        params = replace(params, volcanic_profile="core", core_sulfate="nss", core_large="crowley")
    if args.snow_albedo is not None:
        params = replace(params, albedo_snow=args.snow_albedo)
    out = args.out or f"growing_days_mode_{args.mode}.webm"
    dimming = 1.0 if args.profile == "core" else args.dimming / 100.0   # the core profile gives the cut itself
    print("Wrote", render(out, args.mode, args.step, args.fps, args.t_ocean, dimming, args.years,
                          args.ararat_elevation, args.poster, args.poster_year, params))
    if not args.no_webp:
        print("Wrote", to_webp(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
