"""Figures for the post-Flood ice-age box model (matplotlib, static PNG)."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

import physics as ph

# palette: two categorical slots (validated for colour-vision deficiency), neutral chrome
MODE_COLOR = {"A": "#2a78d6", "B": "#eb6834"}
MODE_LABEL = {"A": "Mode A  uncoupled", "B": "Mode B  coupled"}
SURFACE, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SEQ_BLUE = LinearSegmentedColormap.from_list(
    "seq_blue", ["#f0efec", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
DIVERGING = LinearSegmentedColormap.from_list(
    "blue_red", ["#104281", "#3987e5", "#b7d3f6", "#f0efec", "#f3b3b2", "#e34948", "#8f1f1f"])

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 10,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 11.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 2.0,
})


def _reference(ax, y, text, x=0.995, va="bottom"):
    ax.axhline(y, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=3)
    ax.annotate(text, xy=(x, y), xycoords=("axes fraction", "data"), xytext=(0, 3 if va == "bottom" else -3),
                textcoords="offset points", ha="right", va=va, color=INK2, fontsize=8.5)


def _temperature_panel(ax, results, mean, hi, lo, title):
    for m in "AB":
        r = results[m]
        ax.fill_between(r["year"], r[lo], r[hi], color=MODE_COLOR[m], alpha=0.13, lw=0)
        ax.plot(r["year"], r[mean], color=MODE_COLOR[m], label=MODE_LABEL[m])
    _reference(ax, 0.0, "freezing, 0 °C", va="top")
    ax.set_title(title)
    ax.set_ylabel("°C")
    lo_y, hi_y = ax.get_ylim()
    ax.set_ylim(lo_y, hi_y + 0.24 * (hi_y - lo_y))          # headroom so the legend clears the data
    ax.legend(loc="upper right", title="line: annual mean · band: coldest to warmest 5 days",
              title_fontsize=8.5, ncol=2)


def plot_comparison(results, path="simulation_results.png", *, scenario="", params: ph.Params = ph.Params()):
    """Six-panel summary of a Mode A / Mode B comparison."""
    a, b = results["A"], results["B"]
    years = a["year"]
    fig, axes = plt.subplots(3, 2, figsize=(14, 14))
    fig.subplots_adjust(left=0.055, right=0.985, top=0.918, bottom=0.04, hspace=0.26, wspace=0.13)
    fig.text(0.012, 0.985, "Post-Flood rapid ice age: uncoupled assumption vs. conservation of energy",
             ha="left", va="top", fontsize=15, fontweight="bold", color=INK)
    fig.text(0.012, 0.961, scenario, ha="left", va="top", fontsize=10, color=INK2)

    # 1 ocean -----------------------------------------------------------------
    ax = axes[0, 0]
    for m in "AB":
        ax.plot(years, results[m]["t_ocean_mean"], color=MODE_COLOR[m], label=MODE_LABEL[m])
    _reference(ax, params.t_ocean_present_C, f"present-day sea surface, {params.t_ocean_present_C:g} °C")
    ax.set_title("Ocean temperature (volume mean)")
    ax.set_ylabel("°C")
    ax.legend(loc="upper right")

    # 2 continent -------------------------------------------------------------
    _temperature_panel(axes[0, 1], results, "t_land", "t_land_max", "t_land_min",
                       "High-latitude continental air temperature")

    # 3 regional box ----------------------------------------------------------
    ax = axes[1, 0]
    _temperature_panel(ax, results, "t_region", "t_region_max", "t_region_min",
                       f"{params.region_name}: air temperature")
    _reference(ax, params.t_region_present_C, f"present-day annual mean, {params.t_region_present_C:g} °C")

    # 4 snow vs rain ----------------------------------------------------------
    ax = axes[1, 1]
    for m in "AB":
        ax.plot(years, results[m]["snow"], color=MODE_COLOR[m], label=f"{MODE_LABEL[m]}: snow")
        ax.plot(years, results[m]["rain"], color=MODE_COLOR[m], ls=(0, (4, 2)), lw=1.6,
                label=f"{MODE_LABEL[m]}: rain")
    ax.set_title("Continental precipitation: snow (solid) vs. rain (dashed)")
    ax.set_ylabel("m water equivalent per year")
    ax.set_ylim(bottom=0)
    ax.legend(loc="upper right", ncol=2)

    # 5 ice thickness ---------------------------------------------------------
    ax = axes[2, 0]
    for m in "AB":
        ax.plot(years, results[m]["ice_thickness"], color=MODE_COLOR[m], label=MODE_LABEL[m])
    _reference(ax, ph.MODERN_ICE_SHEET_THICKNESS, "modern Greenland / Antarctic ice-sheet scale, 3,000 m", va="top")
    for mark in (500, 700):
        if mark <= years[-1]:
            ax.axvline(mark, color=MUTED, lw=1.0, ls=(0, (1, 2)), zorder=1)
            vals = "\n".join(f"{'AB'[j]}: {results['AB'[j]]['ice_thickness'][mark - 1]:,.0f} m" for j in range(2))
            ax.annotate(f"year {mark}\n{vals}", xy=(mark, 0.52), xycoords=("data", "axes fraction"),
                        xytext=(5, 0), textcoords="offset points", ha="left", va="center",
                        color=INK2, fontsize=8.5)
            for m in "AB":
                ax.plot([mark], [results[m]["ice_thickness"][mark - 1]], "o", ms=7, color=MODE_COLOR[m],
                        mec=SURFACE, mew=2, zorder=5)
    ax.set_title("Perennial ice thickness, mean over the continental box")
    ax.set_ylabel("m of ice")
    ax.set_ylim(0, ph.MODERN_ICE_SHEET_THICKNESS * 1.08)
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.72))

    # 6 energy ----------------------------------------------------------------
    ax = axes[2, 1]
    for m in "AB":
        ax.plot(years, results[m]["toa"], color=MODE_COLOR[m], label=f"{MODE_LABEL[m]}: net top-of-atmosphere")
    ax.plot(years, -a["leak_land"] * ph.LAND_AREA / ph.EARTH_AREA, color=MODE_COLOR["A"], ls=(0, (4, 2)), lw=1.6,
            label="Mode A: heat taken from the ocean and never delivered")
    ax.axhline(0, color=AXIS, lw=1.0, zorder=1)
    ax.set_title("Net planetary energy imbalance (negative = planet losing heat)")
    ax.set_ylabel("W m$^{-2}$, global mean")
    ax.legend(loc="lower right")

    for ax in axes.flat:
        ax.set_xlim(0, years[-1])
        ax.set_xlabel("years after the Flood")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_sweep(sweep, path="sweep_results.png", *, default=(30.0, 0.25), params: ph.Params = ph.Params()):
    """Heat maps over initial ocean temperature x volcanic dimming, both modes."""
    t, d = sweep["t_ocean"], sweep["dimming"] * 100.0
    dt, dd = (t[1] - t[0]) if len(t) > 1 else 1.0, (d[1] - d[0]) if len(d) > 1 else 5.0
    extent = (d[0] - dd / 2, d[-1] + dd / 2, t[0] - dt / 2, t[-1] + dt / 2)
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), constrained_layout=True, sharex=True, sharey=True)
    fig.suptitle("Parameter sweep: initial ocean temperature × volcanic dimming",
                 x=0.012, ha="left", fontsize=15, fontweight="bold", color=INK)

    ice = sweep["ice_500"]
    vmax = max(float(ice.max()), 1.0)
    reg = sweep["t_region_100"]
    span = max(float(np.abs(reg - params.t_region_present_C).max()), 1.0)
    norm = TwoSlopeNorm(vcenter=params.t_region_present_C, vmin=params.t_region_present_C - span,
                        vmax=params.t_region_present_C + span)
    rows = (
        (ice, dict(cmap=SEQ_BLUE, vmin=0, vmax=vmax), "Continental ice thickness at year 500", "m of ice"),
        (reg, dict(cmap=DIVERGING, norm=norm), "Eastern Anatolia annual-mean temperature at year 100",
         f"°C  (present day = {params.t_region_present_C:g} °C at the midpoint)"),
    )
    for i, (data, kw, title, unit) in enumerate(rows):
        for j, m in enumerate("AB"):
            ax = axes[i, j]
            im = ax.imshow(data[j], origin="lower", aspect="auto", extent=extent, **kw)
            ax.grid(False)
            ax.set_title(f"{MODE_LABEL[m]}\n{title}", fontsize=10.5)
            if default[0] >= extent[2] and default[1] * 100 <= extent[1]:
                ax.plot([default[1] * 100], [default[0]], "o", ms=11, mfc="none", mec=INK, mew=1.6)
                ax.annotate("default", (default[1] * 100, default[0]), xytext=(9, 7), textcoords="offset points",
                            color=INK, fontsize=8.5)
            if i == 1:
                ax.set_xlabel("volcanic dimming of sunlight over land (%)")
            if j == 0:
                ax.set_ylabel("initial ocean temperature (°C)")
        fig.colorbar(im, ax=axes[i, :], label=unit, pad=0.015, aspect=18)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


SEQ_GREEN = LinearSegmentedColormap.from_list(
    "seq_green", ["#f0efec", "#cfe8c9", "#8fcf86", "#3fae3a", "#0f7d14", "#0a4f10"])


def plot_growing_season(tr, path="growing_season.png", *, ararat_latitude=39.7, viable_days=90):
    """Latitude-time maps of growing-season length at sea level and at the Ararat-area elevation."""
    lats, years, ik = tr["latitudes"], tr["year"], tr["i_k"]
    elevs = tr["elevations"]
    rows = (0, tr.get("i_cap", len(elevs) - 1))
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True, sharex=True, sharey=True)
    fig.suptitle("Growing season by latitude: days per year with mean temperature above 5 °C",
                 x=0.012, ha="left", fontsize=15, fontweight="bold", color=INK)
    dlat = lats[1] - lats[0]
    extent = (years[0] - 0.5, years[-1] + 0.5, lats[0] - dlat / 2, lats[-1] + dlat / 2)
    for i, e in enumerate(rows):
        for j, m in enumerate("AB"):
            ax = axes[i, j]
            data = tr["grow_days"][:, ik, j, :, e].T
            im = ax.imshow(data, origin="lower", aspect="auto", extent=extent, cmap=SEQ_GREEN, vmin=0, vmax=365,
                           interpolation="nearest")
            ax.contour(years, lats, data, levels=[viable_days], colors=[INK], linewidths=1.2)
            ax.axhline(ararat_latitude, color=INK2, lw=1.0, ls=(0, (4, 3)))
            ax.annotate("latitude of Ararat", xy=(0.995, ararat_latitude), xycoords=("axes fraction", "data"),
                        xytext=(0, 3), textcoords="offset points", ha="right", va="bottom", color=INK, fontsize=8.5)
            ax.grid(False)
            where = "sea level" if elevs[e] == 0 else f"{elevs[e]:,.0f} m (Ararat-area mean elevation)"
            ax.set_title(f"{MODE_LABEL[m]}\n{where}", fontsize=10.5)
            if i == 1:
                ax.set_xlabel("years after the Flood")
            if j == 0:
                ax.set_ylabel("latitude (°)")
    fig.colorbar(im, ax=axes, label=f"growing-season days per year  (black line: {viable_days} days)",
                 pad=0.015, aspect=30)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
