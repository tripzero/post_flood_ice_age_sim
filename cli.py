#!/usr/bin/env python3
"""Run the post-Flood rapid-ice-age comparison and print a quantitative summary.

    python cli.py                      # default: 30 degC ocean, 25 % dimming, 1,000 years
    python cli.py --t-ocean 25 --dimming 40 --stratified
    python cli.py --no-sweep --no-plot --years 300
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from dataclasses import replace

import numpy as np

import landarea
import oard
import physics as ph
import simulator as sim
import transect

W = 24  # column width


def _row(label, a, b):
    return f"  {label:<46}{a:>{W}}{b:>{W}}"


def _series(table, fmt="{:.1f}"):
    return " / ".join(fmt.format(v) for v in table.values())


def _year(v):
    return "never" if v is None else f"{v:.0f}"


def _span(span, count):
    if not count:
        return "none"
    return f"{count} yr ({span[0]:.0f}-{span[1]:.0f})"


def temperature_table(sa, sb):
    years = list(sa["t_ocean"])
    lines = [f"  {'Temperature (C) at year':<40}" + "".join(f"{y:>8d}" for y in years),
             "  " + "-" * (40 + 8 * len(years))]
    rows = (("Ocean, volume mean", "t_ocean"),
            ("Continent, annual mean", "t_land"),
            ("Continent, warmest 5 days", "t_land_summer"),
            ("Anatolia, annual mean", "t_region"),
            ("Anatolia, warmest 5 days", "t_region_summer"),
            ("Anatolia, coldest 5 days", "t_region_winter"))
    for label, key in rows:
        for mode, s in (("A", sa), ("B", sb)):
            lines.append(f"  {label if mode == 'A' else '':<34}{mode:<6}" + "".join(f"{s[key][y]:>8.1f}" for y in years))
    return "\n".join(lines)


def comparison_table(sa, sb, params):
    target = ph.MODERN_ICE_SHEET_THICKNESS
    to_global = ph.LAND_AREA / ph.EARTH_AREA
    lines = [
        _row("", "Mode A (uncoupled)", "Mode B (coupled)"),
        "  " + "-" * (46 + 2 * W),
        _row("Year the ocean freezes over", _year(sa["ocean_freeze_year"]), _year(sb["ocean_freeze_year"])),
        _row("Continental precipitation, yr 1-500 (m/yr)", f"{sa['precip_mean_500']:.2f}", f"{sb['precip_mean_500']:.2f}"),
        _row("  share falling as snow", f"{sa['snow_fraction_500']:.0%}", f"{sb['snow_fraction_500']:.0%}"),
        _row("First year with perennial ice", _year(sa["ice_onset_year"]), _year(sb["ice_onset_year"])),
        _row("Ice thickness at year 500 (m)", f"{sa['ice_500']:,.0f}", f"{sb['ice_500']:,.0f}"),
        _row("Ice thickness at year 700 (m)", f"{sa['ice_700']:,.0f}", f"{sb['ice_700']:,.0f}"),
        _row(f"  as share of the {target:,.0f} m target", f"{sa['ice_700'] / target:.0%}", f"{sb['ice_700'] / target:.0%}"),
        _row("Peak ice thickness (m) [year]", f"{sa['ice_peak']:,.0f} [{sa['ice_peak_year']:.0f}]",
             f"{sb['ice_peak']:,.0f} [{sb['ice_peak_year']:.0f}]"),
        _row(f"Year {target:,.0f} m is reached", _year(sa["year_3000m"]), _year(sb["year_3000m"])),
        _row("Sea-level drop at year 500 / 700 (m)", f"{sa['sea_level_500']:.0f} / {sa['sea_level_700']:.0f}",
             f"{sb['sea_level_500']:.0f} / {sb['sea_level_700']:.0f}"),
        "",
        _row("Anatolia: years with year-round snow", _span(sa["region_perennial_snow_span"], sa["region_perennial_snow_years"]),
             _span(sb["region_perennial_snow_span"], sb["region_perennial_snow_years"])),
        _row(f"Anatolia: years with summer below {sim.TUNDRA_SUMMER_C:.0f} C", _span(sa["region_tundra_span"], sa["region_tundra_years"]),
             _span(sb["region_tundra_span"], sb["region_tundra_years"])),
        "",
        _row("Heat ignored by land budget, yr 1 (W/m2 land)", f"{sa['leak_land_year_1']:.1f}", f"{sb['leak_land_year_1']:.1f}"),
        _row("  mean over years 1-100", f"{sa['leak_land_mean_100']:.1f}", f"{sb['leak_land_mean_100']:.1f}"),
        _row("Energy-budget error, yr 1-100 (W/m2 global)", f"{-sa['leak_land_mean_100'] * to_global:+.1f}",
             f"{sb['energy_residual']:+.0e}"),
    ]
    return "\n".join(lines)


def divergence_text(res, sa, sb, params, dimming):
    """Explain, with numbers taken from the run, where and why the modes part."""
    a, b = res["A"], res["B"]
    n = min(10, len(a["year"]))
    early = slice(0, n)
    sens_b, lat_b = b["sens_land"][early].mean(), b["latent_land"][early].mean()
    seen_a = a["adv_land_seen"][early].mean()
    real_a = a["sens_land"][early].mean() + a["latent_land"][early].mean()
    dT = b["t_land"][early].mean() - a["t_land"][early].mean()
    rain_share = b["rain"][early].sum() / max(b["rain"][early].sum() + b["snow"][early].sum(), 1e-12)
    out = [
        f"  1. Same moisture, different heat. In years 1-{n} the air that carries the snow to the continent",
        f"     also carries {real_a:.0f} W/m2 of heat in Mode A's own moisture flux (sensible + latent). Mode A's",
        f"     land budget counts only {seen_a:.0f} W/m2 (what present-day marine air would deliver) and drops",
        f"     the rest; the ocean still pays for it, so that energy leaves the model. Mode B delivers",
        f"     all of what its own (smaller) flux carries: {sens_b:.0f} W/m2 sensible plus",
        f"     {lat_b:.0f} W/m2 latent (L_v on condensation, L_f on freezing).",
        f"  2. Consequence at the surface. The continent is {dT:.0f} C warmer in Mode B over those years,",
        f"     its warmest days reach {b['t_land_max'][early].max():.0f} C (Mode A: {a['t_land_max'][1:n].max():.0f} C), and {rain_share:.0%} of",
        "     precipitation falls as rain, so each winter's snow melts.",
    ]
    onset_a, onset_b = sa["ice_onset_year"], sb["ice_onset_year"]
    if onset_b is None:
        out += ["  3. Mode B never keeps snow through a summer in this run: no ice sheet forms.",
                f"     Mode A starts building ice in year {_year(onset_a)}."]
    else:
        i = int(onset_b) - 1
        out += [
            f"  3. Timing. Mode A keeps ice from year {_year(onset_a)}. Mode B stays ice-free until year {onset_b:.0f}, when the",
            f"     ocean has cooled to {b['t_ocean_mean'][i]:.1f} C and its heat export no longer offsets the {b['dimming'][i]:.0%} loss of",
            "     sunlight at that time; after that snow-albedo feedback keeps the continent cold.",
            f"     By year 500 Mode B holds {abs(sa['ice_500'] - sb['ice_500']):.0f} m {'less' if sb['ice_500'] < sa['ice_500'] else 'more'} ice than Mode A"
            f" ({sb['ice_500']:.0f} vs {sa['ice_500']:.0f} m).",
        ]
    target = ph.MODERN_ICE_SHEET_THICKNESS
    out += [
        f"  4. What both modes share. Neither approaches {target:,.0f} m: by year 700 they hold {sa['ice_700']:.0f} m and",
        f"     {sb['ice_700']:.0f} m ({sa['ice_700'] / target:.0%} and {sb['ice_700'] / target:.0%}). Growth is limited by moisture supply, about",
        f"     {sa['precip_mean_500']:.2f} m/yr averaged over 500 years, because the ocean cools to ~{sa['t_ocean'].get(200, list(sa['t_ocean'].values())[-1]):.0f} C within",
        "     two centuries and evaporation falls with it.",
    ]
    return "\n".join(out)


def sweep_table(sweep, key="ice_500", t_show=(20, 25, 30, 35), d_show=(0.0, 0.10, 0.25, 0.40, 0.50)):
    t, d = sweep["t_ocean"], sweep["dimming"]
    ti = [int(np.argmin(abs(t - v))) for v in t_show if t.min() <= v <= t.max()]
    di = [int(np.argmin(abs(d - v))) for v in d_show if d.min() - 1e-9 <= v <= d.max() + 1e-9]
    head = "  ocean T0 |" + "".join(f"{d[j] * 100:>6.0f}%" for j in di)
    lines = []
    for m, name in enumerate(("Mode A (uncoupled)", "Mode B (coupled)")):
        lines += [f"  {name}: ice thickness at year 500 (m), by volcanic dimming", head]
        lines += [f"  {t[i]:>6.0f} C |" + "".join(f"{sweep[key][m, i, j]:>7.0f}" for j in di) for i in ti]
        lines.append("")
    return "\n".join(lines)


def oard_report(res):
    """Oard's Appendix 1 recomputed from his tables, then his published results beside this model."""
    lines = ["  Years to glacial maximum, published / recomputed from his Tables A1.1-A1.3",
             f"  {'heat transport':<16}" + "".join(f"{'-%d%% sunlight' % round(r * 100):>18}" for r in oard.REDUCTIONS)]
    worst = 0.0
    for case, rows in oard.reproduce_table().items():
        lines.append(f"  {case:<16}" + "".join(f"{f'{pub} / {calc:.0f}':>18}" for pub, calc in rows))
        worst = max(worst, max(abs(calc / pub - 1.0) for pub, calc in rows))
    f = oard.implied_fluxes()
    lines += [
        f"  All 16 entries reproduced; largest difference {worst:.1%}.",
        f"  His best case (-25 %, 'best' transport) in W/m2: radiative deficit {f['deficit_W_m2_bands']:.0f} over the bands",
        f"  poleward of 40 N and 60 S, {f['transport_W_m2_bands']:.0f} imported from lower latitudes, ocean losing {f['ocean_loss_W_m2_ocean']:.1f}.",
        "",
        f"  {'His published result vs. this model':<52}{'Oard':>10}{'Mode A':>10}{'Mode B':>10}",
        "  " + "-" * 82,
    ]
    ca, cb = oard.compare_with_model(res["A"]), oard.compare_with_model(res["B"])
    pub = oard.PUBLISHED

    def row(label, o, a, b):
        return f"  {label:<52}{o:>10}{a:>10}{b:>10}"

    n = len(res["A"]["year"])
    left = [f"{res[m]['ice_thickness'][min(700, n) - 1] / max(res[m]['ice_thickness'][min(500, n) - 1], 1e-9):.0%}" for m in "AB"]
    lines += [
        row("Ocean temperature at year 500 (C)", f"{pub['ocean_at_maximum_C']:.0f}", f"{ca['ocean_at_500_C']:.1f}", f"{cb['ocean_at_500_C']:.1f}"),
        row("Ocean heat loss, years 1-500 (W/m2 of ocean)", f"{f['ocean_loss_W_m2_ocean']:.1f}", f"{ca['ocean_loss_W_m2_ocean']:.1f}", f"{cb['ocean_loss_W_m2_ocean']:.1f}"),
        row("Snowfall on his ice-sheet area (m ice/yr)", f"{ca['published_accumulation_m_ice_per_yr']:.2f}", f"{ca['snowfall_on_footprint_m_ice_per_yr']:.2f}", f"{cb['snowfall_on_footprint_m_ice_per_yr']:.2f}"),
        row("Mean ice depth on that area at year 500 (m)", f"{ca['published_depth_on_footprint_m']:.0f}", f"{ca['depth_on_oard_footprint_m']:.0f}", f"{cb['depth_on_oard_footprint_m']:.0f}"),
        row("Ice volume at year 500, share of published", "100%", f"{ca['volume_ratio']:.0%}", f"{cb['volume_ratio']:.0%}"),
        row("Ice left at year 700, share of year 500", "0%", left[0], left[1]),
        "  'His ice-sheet area' = land north of 40 N plus Antarctica (700 m and 1,200 m published depths),",
        "  taken as 48 and 14 million km2; his Appendix 2 was not available, so those areas are estimates.",
    ]
    return "\n".join(lines)


def _limit(value):
    return "none" if np.isnan(value) else f"{value:.0f}"


def growing_season_report(tr, late=(351, 450), early=(26, 75)):
    """Growing-season days by latitude and elevation, capped at the Ararat-area elevation."""
    lats, elevs, ik = tr["latitudes"], tr["elevations"], tr["i_k"]
    cols = sorted({0, int(np.argmin(abs(elevs - tr["cap"] / 2))), tr["i_cap"]})
    n = len(tr["year"])
    late = (min(late[0], n), min(late[1], n))
    early = (min(early[0], n), min(early[1], n))
    g_late, g_early = transect.epoch_mean(tr, "grow_days", *late), transect.epoch_mean(tr, "grow_days", *early)
    groups = (("today", tr["today"]["grow_days"][ik]), (f"A, yr {late[0]}-{late[1]}", g_late[ik, 0]),
              (f"B, yr {early[0]}-{early[1]}", g_early[ik, 1]), (f"B, yr {late[0]}-{late[1]}", g_late[ik, 1]))
    width = 7 * len(cols)
    lines = [f"  {'':>8} " + "".join(f"|{name:^{width}}" for name, _ in groups),
             f"  {'latitude':>8} " + "".join("|" + "".join(f"{elevs[j]:>5.0f} m" for j in cols) for _ in groups)]
    for i in range(0, len(lats), 2):
        lines.append(f"  {lats[i]:>6.0f} N " + "".join("|" + "".join(f"{g[i, j]:>7.0f}" for j in cols) for _, g in groups))
    lines += ["", f"  Highest latitude with at least {transect.VIABLE_DAYS} growing days, years {late[0]}-{late[1]}"
                  f" (range for ventilation x0.7 to x1.4):"]
    for j in cols:
        lim = [transect.poleward_limit(g_late[:, m, :, j].T, lats) for m in (0, 1)]       # (n_k,) per mode
        lines.append(f"    {elevs[j]:>5.0f} m:  Mode A {_limit(lim[0][ik]):>4} N ({_limit(np.nanmin(lim[0]))}-{_limit(np.nanmax(lim[0]))})"
                     f"   Mode B {_limit(lim[1][ik]):>4} N ({_limit(np.nanmin(lim[1]))}-{_limit(np.nanmax(lim[1]))})")
    t_late = transect.epoch_mean(tr, "t_mean", *late)[ik]
    i0 = int(np.argmin(abs(lats - 0.0)))
    lines.append(f"  Equatorial lowlands, annual mean: {tr['today']['t_mean'][ik][i0, 0]:.0f} C today, "
                 f"{t_late[0, i0, 0]:.0f} C in Mode A and {t_late[1, i0, 0]:.0f} C in Mode B.")
    return "\n".join(lines)


def albedo_row(albedo, res, tr, late=(351, 450)):
    n = len(res["A"]["year"])
    lats = tr["latitudes"]
    g = transect.epoch_mean(tr, "grow_days", min(late[0], n), min(late[1], n))[tr["i_k"]]

    def pair(fmt, a, b):
        return f"{fmt.format(a)} / {fmt.format(b)}"

    def at(name, year):
        return [res[m][name][min(year, n) - 1] for m in "AB"]

    snow = [int(np.count_nonzero(res[m]["ice_region_min"] > 0)) for m in "AB"]
    grow = [res[m]["grow_days_region"][min(late[0], n) - 1: min(late[1], n)].mean() for m in "AB"]
    lim0 = [transect.poleward_limit(g[m, :, 0], lats) for m in (0, 1)]
    lim1 = [transect.poleward_limit(g[m, :, tr["i_cap"]], lats) for m in (0, 1)]
    return (f"  {albedo:>6.2f}  {pair('{:.0f}', *at('ice_thickness', 500)):>11}  {pair('{:.0f}', *at('ice_thickness', 700)):>11}"
            f"  {pair('{:.0f}', *at('ice_thickness', 1000)):>11}  {pair('{:d}', *snow):>11}  {pair('{:.0f}', *grow):>11}"
            f"  {_limit(lim0[0]) + ' / ' + _limit(lim0[1]):>11}  {_limit(lim1[0]) + ' / ' + _limit(lim1[1]):>11}")


def sea_level_report(res, tr, cap):
    """Sea level through the run, and what it does to the land that can be farmed."""
    hyp = landarea.load_hypsometry()
    lats, elevs, ik = tr["latitudes"], tr["elevations"], tr["i_k"]
    n = len(res["A"]["year"])
    years = [y for y in (1, 100, 200, 500, 700, 1000) if y <= n]
    lines = [f"  {'Sea level relative to today (m), year':<40}" + "".join(f"{y:>7d}" for y in years)]
    for m in "AB":
        lines.append(f"  {'Mode ' + m:<40}" + "".join(f"{res[m]['sea_level_vs_today'][y - 1]:>+7.0f}" for y in years))
    today = landarea.growable_area(tr["today"]["grow_days"][ik], lats, elevs, hyp, 0.0, cap=cap) / 1e6
    below = landarea.land_area(hyp, 0.0, cap) / 1e6
    lines += ["",
              f"  Land at or below {cap:,.0f} m with at least {transect.VIABLE_DAYS} growing days, million km2 "
              f"(today: {today:.0f} of {below:.0f})",
              f"  {'':<18}{'sea level':>10}{'sea at today':>14}{'sea from ice':>14}{'change':>9}"
              f"{'coastline':>11}{'height':>8}"]
    for m, name, epochs in ((0, "A", ((1, 25), (351, 450), (601, 700))), (1, "B", ((26, 75), (351, 450), (601, 700)))):
        for a, b in epochs:
            if a > n:
                continue
            b = min(b, n)
            days = transect.epoch_mean(tr, "grow_days", a, b)[ik, m]
            level = float(res[name]["sea_level_vs_today"][a - 1: b].mean())
            e = landarea.sea_level_effect(days, lats, elevs, hyp, level, cap=cap)
            lines.append(f"  {f'Mode {name}, yr {a}-{b}':<18}{level:>+8.0f} m{e['today_datum']:>14.1f}{e['shifted']:>14.1f}"
                         f"{e['shifted'] - e['today_datum']:>+9.1f}{e['coastline']:>+11.1f}{e['thermal']:>+8.1f}")
    lines += ["  'coastline' = land flooded or exposed; 'height' = the same land sitting lower or higher above the sea.",
              f"  Reference: {landarea.land_area(hyp, 0.0) / 1e6:.0f} million km2 of land today; "
              f"{(landarea.land_area(hyp, 0.0) - landarea.land_area(hyp, ph.ICE_TODAY_SEA_LEVEL)) / 1e6:.0f} of it lies below +65 m; "
              f"a 120 m fall would expose {(landarea.land_area(hyp, -120.0) - landarea.land_area(hyp, 0.0)) / 1e6:.0f} of shelf."]
    return "\n".join(lines)


HISTORIES = (
    ("fading from year 0, 200-yr e-folding", dict(volcanic_profile="decay", volcanic_decay=200.0)),
    ("fading from year 0, 100-yr e-folding", dict(volcanic_profile="decay", volcanic_decay=100.0)),
    ("fading from year 0, 50-yr e-folding", dict(volcanic_profile="decay", volcanic_decay=50.0)),
    ("fading from year 0, 400-yr e-folding", dict(volcanic_profile="decay", volcanic_decay=400.0)),
    ("held 500 yr, then 50-yr decay", dict(volcanic_profile="sustained", volcanic_duration=500.0, volcanic_decay=50.0)),
    ("held 100 yr, then 50-yr decay", dict(volcanic_profile="sustained", volcanic_duration=100.0, volcanic_decay=50.0)),
    ("eruption every 2 yr, 1-yr clearing", dict(volcanic_profile="periodic", eruption_interval=2.0, aerosol_residence=1.0)),
    ("eruption every 10 yr, 1-yr clearing", dict(volcanic_profile="periodic", eruption_interval=10.0, aerosol_residence=1.0)),
)


def history_report(t_ocean, dimming, params, run_kw):
    """The same peak dimming with different histories of the aerosol layer."""
    lines = [f"  {'aerosol history':<38}{'mean yr 1-500':>14}{'ice starts':>13}{'ocean freezes':>15}"
             f"{'ice yr 500':>13}{'ice yr 700':>13}{'ice yr 1000':>13}",
             f"  {'':<38}{'':>14}{'A / B':>13}{'A / B':>15}{'A / B (m)':>13}{'A / B (m)':>13}{'A / B (m)':>13}"]
    for name, kw in HISTORIES:
        res = sim.run_comparison(t_ocean, dimming, params=replace(params, **kw), **run_kw)
        sa, sb = sim.summarize(res["A"]), sim.summarize(res["B"])
        n = len(res["A"]["year"])
        ice = lambda y: f"{res['A']['ice_thickness'][min(y, n) - 1]:.0f} / {res['B']['ice_thickness'][min(y, n) - 1]:.0f}"
        lines.append(f"  {name:<38}{res['A']['dimming'][:min(500, n)].mean():>13.1%} "
                     f"{_year(sa['ice_onset_year']) + ' / ' + _year(sb['ice_onset_year']):>12}"
                     f"{_year(sa['ocean_freeze_year']) + ' / ' + _year(sb['ocean_freeze_year']):>15}"
                     f"{ice(500):>13}{ice(700):>13}{ice(1000):>13}")
    return "\n".join(lines)


def latent_heat_report(t_ocean, dimming, params, years, steps_per_year, well_mixed):
    """The latent-heat switch on its own: four combinations, then the energy bookkeeping."""
    cases = sim.run_latent_heat_cases(t_ocean, dimming, years=years, params=params,
                                      steps_per_year=steps_per_year, well_mixed=well_mixed)
    lines = [f"  {'':<26}{'continent yr 10':>17}{'warmest days':>14}{'ice starts':>12}{'ice yr 500':>12}"
             f"{'ice yr 700':>12}{'snow share':>12}{'energy error':>14}"]
    for label, x in cases.items():
        s = sim.summarize(x)
        n = len(x["year"])
        lines.append(f"  {label:<26}{x['t_land'][min(10, n) - 1]:>15.1f} C{x['t_land_max'][min(10, n) - 1]:>12.1f} C"
                     f"{_year(s['ice_onset_year']):>12}{s['ice_500']:>10.0f} m{s['ice_700']:>10.0f} m"
                     f"{s['snow_fraction_500']:>12.0%}{abs(x['energy_residual']).max():>10.1f} W/m2")
    b = cases["B: everything delivered"]
    n = len(b["year"])
    k = min(360, n)
    joules = float(b["latent_land"][:k].sum()) * ph.SECONDS_PER_YEAR * ph.LAND_AREA
    ice_kg = float(b["ice_thickness"][k - 1]) * ph.RHO_ICE * ph.LAND_AREA
    lgm_kg = 50e6 * 1e9 * ph.RHO_ICE
    lgm_j = lgm_kg * ph.L_S
    watts = lgm_j / (360 * ph.SECONDS_PER_YEAR)
    footprint = oard.AREA_LAND_NORTH_OF_40N + oard.AREA_ANTARCTICA
    lines += [
        "  'energy error' is the largest gap between heat lost by the planet and heat accounted for.",
        "",
        f"  Latent heat per kg of vapour that condenses and freezes: {ph.L_S / 1e6:.2f} MJ ({ph.L_V / 1e6:.2f} condensing + {ph.L_F / 1e6:.3f} freezing).",
        f"  This run, Mode B, years 1-{k}: {joules:.2e} J released over land, {b['latent_land'][:k].mean():.0f} W/m2 of land on average"
        f" ({b['latent_land'][:min(100, n)].mean():.0f} in the first century), for {ice_kg / ph.RHO_ICE / 1e15:.0f} million km3 of ice kept.",
        f"  For the quoted target, 50 million km3 of ice in 360 years: {lgm_kg:.1e} kg x {ph.L_S / 1e6:.2f} MJ = {lgm_j:.1e} J,",
        f"  which is {watts / ph.EARTH_AREA:.0f} W/m2 averaged over the globe, {watts / ph.LAND_AREA:.0f} over all land, "
        f"or {watts / footprint:.0f} over the ice-sheet area alone.",
    ]
    return "\n".join(lines)


def _spans(pairs):
    return ", ".join(f"{a}-{b}" for a, b in pairs) if pairs else "never"


def site_report(name, latitude, elevation, runs):
    """When a named place is above the sea and has a growing season.  ``runs`` = [(label, res, tr), ...]."""
    lines = [f"  {name}: {abs(latitude):.1f} {'N' if latitude >= 0 else 'S'}, {elevation:.0f} m above today's sea level",
             f"  {'snow albedo':<12}{'mode':<6}{'above the sea':>16}{'growing season':>18}{'both (years)':>18}"
             f"{'when first both: mean / warmest / coldest C, days':>52}"]
    today = None
    for label, res, tr in runs:
        for m, mode in enumerate("AB"):
            t = landarea.site_timeline(res[mode], tr, m, latitude, elevation)
            today = t["today"]
            both = landarea.spans(t["farmable"], t["year"])
            if both:
                i = both[0][0] - 1
                state = f"{t['t_mean'][i]:.0f} / {t['t_max'][i]:.0f} / {t['t_min'][i]:.0f}, {t['grow_days'][i]:.0f} days"
            else:
                state = "-"
            lines.append(f"  {label:<12}{mode:<6}{_spans(landarea.spans(t['dry'], t['year'])):>16}"
                         f"{_spans(landarea.spans(t['grow_days'] >= transect.VIABLE_DAYS, t['year'])):>18}"
                         f"{_spans(both):>18}{state:>52}")
    lines.append(f"  Control run today at this latitude and height: {today['t_mean']:.0f} / {today['t_max']:.0f} / "
                 f"{today['t_min']:.0f} C, {today['grow_days']:.0f} growing days (zonal mean, not the real place).")
    return "\n".join(lines)


def gcm_check_report(params, steps_per_year):
    """Run the stated conditions of Sultan & Gollmer (2023) and list what can be set beside their abstract."""
    elev = np.arange(0.0, 5001.0, 500.0)
    blocks = []
    for label, dim_ocean in (("dimming worldwide", True), ("dimming over land only", False)):
        p = replace(params, volcanic_profile="constant", dim_over_ocean=dim_ocean)
        res = sim.run_comparison(24.0, 0.25, years=360, params=p, steps_per_year=steps_per_year)
        tr = transect.run_transect(res, 24.0, 0.25, params=p, elevations=elev, steps_per_year=steps_per_year)
        b, ik, lats = res["B"], tr["i_k"], tr["latitudes"]

        def snowline(snow, lat):
            idx = np.nonzero(snow[int(np.argmin(abs(lats - lat)))] > 0)[0]
            return ("sea level" if elev[idx[0]] == 0 else f"{elev[idx[0]]:,.0f} m") if idx.size else "none"

        last = tr["snow_min"][-1, ik, 1]
        sea = np.nonzero(last[:, 0] > 0)[0]
        frozen = np.nonzero(b["sea_ice"] > 0.0)[0]
        sst70 = (b["t_sea_surface_effective"][-1] + np.interp(70.0, transect.LAT_KNOTS, transect.SST_TODAY_C)
                 - p.t_ocean_present_C)
        onset = sim.summarize(b)["ice_onset_year"]
        blocks += [
            f"  Mode B, {label}:",
            f"    ocean {b['t_ocean_mean'][0]:.0f} -> {b['t_ocean_mean'][-1]:.0f} C by year 360"
            + (f"; it freezes over in year {frozen[0] + 1}" if frozen.size else ""),
            f"    high-latitude continent: perennial ice from year {_year(onset)}, {b['ice_thickness'][-1]:.0f} m by year 360",
            ("    year-round snow at sea level at every latitude" if sea.size and lats[sea[0]] == 0
             else f"    year-round snow reaches sea level poleward of {lats[sea[0]]:.0f} N" if sea.size
             else "    no year-round snow at sea level"),
            f"    snow line at 0 / 30 N: {snowline(last, 0)} / {snowline(last, 30)}  (control run today: "
            f"{snowline(tr['today']['snow_min'][ik], 0)} / {snowline(tr['today']['snow_min'][ik], 30)})",
            ("    sea at 70 N in year 360: frozen over" if frozen.size
             else f"    implied sea-surface temperature at 70 N in year 360: {sst70:.1f} C (sea water freezes at -1.8 C)"),
        ]
    return "\n".join(blocks)


def write_csv(res, path):
    names = [k for k in res["A"] if k != "year"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["year"] + [f"{k}_{m}" for m in "AB" for k in names])
        for i, y in enumerate(res["A"]["year"]):
            w.writerow([int(y)] + [f"{res[m][k][i]:.6g}" for m in "AB" for k in names])
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--t-ocean", type=float, default=30.0, help="initial uniform ocean temperature, C (default 30)")
    ap.add_argument("--dimming", type=float, default=25.0, help="volcanic reduction of sunlight over land, %% (default 25)")
    ap.add_argument("--tau", type=float, default=None, help="aerosol optical depth; overrides --dimming via 1-exp(-tau)")
    ap.add_argument("--years", type=int, default=1000)
    ap.add_argument("--steps-per-year", type=int, default=73, help="73 = 5-day steps (default)")
    ap.add_argument("--stratified", action="store_true", help="100 m mixed layer over a slowly ventilated deep ocean")
    ap.add_argument("--profile", choices=("decay", "sustained", "periodic", "constant", "core"), default="decay",
                    help="aerosol history: fading from year 0 (default), held then fading, pulsed, constant, "
                         "or year by year from the sulfate in the GISP2 ice core (see core_aerosol.py)")
    ap.add_argument("--core-sulfate", choices=("total", "nss", "volcanic"), default="nss",
                    help="profile=core: which sulfate counts (default nss, non-sea-salt)")
    ap.add_argument("--core-fraction", type=float, default=0.8,
                    help="profile=core: bottom share of the core, by depth, laid down first (default 0.8)")
    ap.add_argument("--core-years", type=float, default=700.0, help="profile=core: years that share took (default 700)")
    ap.add_argument("--core-flood-age", type=float, default=4350.0,
                    help="profile=core: years from the Flood to today, over which the rest of the core formed (default 4,350)")
    ap.add_argument("--core-factor", type=float, default=2.0e9,
                    help="profile=core: deposition-to-loading factor, km2 (default 2e9, Gao et al. 2007)")
    ap.add_argument("--core-large", choices=("linear", "crowley"), default="linear",
                    help="profile=core: 'crowley' damps loadings above 15 Tg by the power 2/3 (default linear)")
    ap.add_argument("--duration", type=float, default=500.0, help="years of sustained volcanism (profile=sustained)")
    ap.add_argument("--decay", type=float, default=None,
                    help="e-folding time of the fade, years (default 200; 50 after a sustained period)")
    ap.add_argument("--original-brief", action="store_true",
                    help="the first specification: dimming over land only, held 500 years, then a 50-year fade")
    ap.add_argument("--land-only", action="store_true",
                    help="apply the dimming over land only (the original brief); default is worldwide")
    ap.add_argument("--latent-heat", choices=("on", "off"), default="on",
                    help="whether Mode B's land air receives the latent heat of the extra precipitation (default on)")
    ap.add_argument("--no-histories", action="store_true", help="skip the aerosol-history comparison")
    ap.add_argument("--ararat-elevation", type=float, default=transect.ARARAT_ELEVATION_M,
                    help="mean elevation of the Ararat area, m; the growing-season grid stops here (default 1700)")
    ap.add_argument("--no-transect", action="store_true", help="skip the growing-season transect")
    ap.add_argument("--no-sensitivity", action="store_true", help="skip the snow-albedo sensitivity runs")
    ap.add_argument("--site", action="append", metavar="NAME,LAT,ELEV",
                    help="named place to track: latitude in degrees, elevation in m above today's sea level "
                         "(repeatable; default Babylon,32.5,32)")
    ap.add_argument("--no-gcm-check", action="store_true", help="skip the run under Sultan & Gollmer's conditions")
    ap.add_argument("--no-sweep", action="store_true")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args(argv)

    if args.original_brief:
        args.land_only, args.profile, args.duration = True, "sustained", 500.0
        args.decay = 50.0 if args.decay is None else args.decay
    if args.decay is None:
        args.decay = 50.0 if args.profile == "sustained" else 200.0
    dimming = float(ph.dimming_from_tau(args.tau)) if args.tau is not None else args.dimming / 100.0
    if not 0.0 <= dimming < 1.0:
        ap.error("dimming must be in [0, 100) percent")
    params = replace(ph.Params(), volcanic_profile=args.profile, volcanic_duration=args.duration,
                     volcanic_decay=args.decay, dim_over_ocean=not args.land_only,
                     core_sulfate=args.core_sulfate, core_fraction=args.core_fraction, core_years=args.core_years,
                     core_flood_age=args.core_flood_age, core_factor_km2=args.core_factor, core_large=args.core_large)
    if args.profile == "core":
        # the core sets the cut year by year: there is no peak dimming to scale, so the sweep over
        # dimming levels and the comparison of time courses for one peak do not apply
        dimming, args.no_sweep, args.no_histories = 1.0, True, True
    latent_on = args.latent_heat == "on"
    os.makedirs(args.outdir, exist_ok=True)
    run = dict(years=args.years, params=params, steps_per_year=args.steps_per_year, latent_heat=latent_on)
    t0 = time.time()

    def note(msg):
        print(f"[{time.time() - t0:5.1f}s] {msg}", file=sys.stderr, flush=True)

    note("calibrating to a present-day control climate")
    cal = sim.calibrate(params)
    control = sim.run_control(years=60, params=params)["B"]
    note("running Mode A and Mode B")
    res = sim.run_comparison(args.t_ocean, dimming, well_mixed=not args.stratified, **run)
    sa, sb = sim.summarize(res["A"]), sim.summarize(res["B"])
    note("running the other ocean-mixing option")
    alt = sim.run_comparison(args.t_ocean, dimming, well_mixed=args.stratified, **run)
    alt_a, alt_b = sim.summarize(alt["A"]), sim.summarize(alt["B"])
    sites = []
    for spec in args.site or ["Babylon,32.5,32"]:
        try:
            site_name, site_lat, site_elev = spec.rsplit(",", 2)
            sites.append((site_name, float(site_lat), float(site_elev)))
        except ValueError:
            ap.error(f"--site expects NAME,LAT,ELEV, got {spec!r}")
    tr, albedo_rows, site_runs = None, [], []
    tx_args = dict(ararat_elevation=args.ararat_elevation, steps_per_year=args.steps_per_year,
                   latent_heat=latent_on)
    if not args.no_transect:
        note("running the latitude x elevation growing-season transect")
        tr = transect.run_transect(res, args.t_ocean, dimming, params=params, **tx_args)
        albedo_rows.append(albedo_row(params.albedo_snow, res, tr))
        site_runs.append((f"{params.albedo_snow:.2f}", res, tr))
        if not args.no_sensitivity:
            for albedo in (0.55, 0.45):
                note(f"re-running everything with snow albedo {albedo:.2f}")
                p2 = replace(params, albedo_snow=albedo)
                r2 = sim.run_comparison(args.t_ocean, dimming, well_mixed=not args.stratified, years=args.years,
                                        params=p2, steps_per_year=args.steps_per_year, latent_heat=latent_on)
                tr2 = transect.run_transect(r2, args.t_ocean, dimming, params=p2, **tx_args)
                albedo_rows.append(albedo_row(albedo, r2, tr2))
                site_runs.append((f"{albedo:.2f}", r2, tr2))
    sweep = None
    if not args.no_sweep:
        note("running the parameter sweep (16 ocean temperatures x 11 dimming levels x 2 modes)")
        sweep = sim.run_sweep(well_mixed=not args.stratified, years=args.years, params=params,
                              steps_per_year=args.steps_per_year)

    mixing = "stratified (100 m mixed layer)" if args.stratified else f"well mixed to {params.ocean_depth:,.0f} m"
    shape = {"sustained": f"held {args.duration:.0f} yr, then {args.decay:.0f}-yr e-folding decay",
             "decay": f"{args.decay:.0f}-yr e-folding decay from year 0",
             "periodic": f"eruption every {params.eruption_interval:.0f} yr, {params.aerosol_residence:.0f}-yr residence",
             "constant": "held for the whole run",
             "core": ""}[args.profile]
    where = "over land only" if args.land_only else "worldwide"
    if args.profile == "core":
        cut = res["B"]["dimming"]
        span = int(min(args.core_years, args.years))
        aerosol = (f"aerosol {where} from GISP2 {args.core_sulfate} sulfate, the bottom {args.core_fraction:.0%} of the "
                   f"core laid down in {args.core_years:,.0f} years ({args.core_large} loading): cut in sunlight "
                   f"{cut[:span].mean():.0%} on average over years 1-{span}, {cut[:span].max():.0%} at most")
    else:
        aerosol = (f"volcanic dimming {dimming:.0%} {where} "
                   f"(τ = {float(ph.tau_from_dimming(dimming)):.2f}), {shape}")
    scenario = (f"Ocean starts at {args.t_ocean:g} °C, {mixing}; {aerosol}; {args.years:,} years"
                + ("" if latent_on else "; Mode B latent heat OFF"))

    bar = "=" * 96
    print(bar)
    print("POST-FLOOD RAPID ICE AGE  |  box-model test of the Oard / Vardiman heat-balance hypothesis")
    print(bar)
    print(scenario.replace("°", "").replace("τ", "tau"))
    print(f"\nControl check (today's {params.t_ocean_present_C:g} C ocean, no dimming, coupled model, year 60):")
    print(f"  ocean {control['t_ocean_mean'][-1]:.1f} C | continent {control['t_land'][-1]:.1f} C "
          f"(range {control['t_land_min'][-1]:.0f} to {control['t_land_max'][-1]:.0f}) | Anatolia "
          f"{control['t_region'][-1]:.1f} C (range {control['t_region_min'][-1]:.0f} to {control['t_region_max'][-1]:.0f}), "
          f"{control['precip_region'][-1]:.2f} m/yr | perennial ice {control['ice_thickness'][-1]:.0f} m")
    print(f"  calibrated: air exchange {cal.exchange:.3g} kg/s, ocean-box albedo {cal.ocean_albedo:.3f}")
    print("\nCOMPARISON")
    print(temperature_table(sa, sb))
    print()
    print(comparison_table(sa, sb, params))
    print("\nWHERE AND WHY THE MODES DIVERGE")
    print(divergence_text(res, sa, sb, params, dimming))

    print("\nSENSITIVITY: OCEAN MIXING")
    here, other = ("stratified", "well mixed") if args.stratified else ("well mixed", "stratified")
    print(f"  {'':<14}{'ice yr 500 A / B (m)':>24}{'ice yr 700 A / B (m)':>24}{'onset yr A / B':>18}{'surface T yr 100, B':>22}")
    for name, x, y in ((here, sa, sb), (other, alt_a, alt_b)):
        print(f"  {name:<14}{x['ice_500']:>14.0f} / {y['ice_500']:<7.0f}{x['ice_700']:>14.0f} / {y['ice_700']:<7.0f}"
              f"{_year(x['ice_onset_year']):>10} / {_year(y['ice_onset_year']):<5}"
              f"{y['t_ocean_surface'].get(100, float('nan')):>18.1f} C")

    print("\nREPRODUCING OARD (1990), APPENDIX 1")
    print(oard_report(res))

    if tr is not None:
        print(f"\nGROWING SEASON: days per year above {transect.GROWING_THRESHOLD_C:.0f} C, land at or below "
              f"{args.ararat_elevation:,.0f} m (Ararat-area mean)")
        print(growing_season_report(tr))
        print(f"  Anatolia box (main model): {control['grow_days_region'][-1]:.0f} days today; "
              f"Mode A {_series(sa['region_grow_days'], '{:.0f}')}; Mode B {_series(sb['region_grow_days'], '{:.0f}')}"
              f"  (years {'/'.join(str(y) for y in sa['region_grow_days'])})")
        err = tr["calibration_error"]
        print(f"  Ventilation fitted to today's seasons: {tr['k_fit']:.1f} W/m2/K. Control run matches today's annual mean within "
              f"1 C at {np.mean(err[tr['i_k']] < 1.0):.0%} of sites (worst {err[tr['i_k']].max():.1f} C).")
        print("\nSENSITIVITY: SNOW ALBEDO (every entry is Mode A / Mode B)")
        print(f"  {'albedo':>6}  {'ice yr 500':>11}  {'ice yr 700':>11}  {'ice yr 1000':>11}  {'Anat. snow':>11}  {'Anat. grow':>11}"
              f"  {'limit 0 m':>11}  {f'lim {args.ararat_elevation:.0f} m':>11}")
        print("\n".join(albedo_rows))
        print("  ice in m; 'Anat. snow' = years of year-round snow in the Anatolia box; 'Anat. grow' = its growing days,")
        print(f"  years 351-450; 'limit' = highest latitude (N) with at least {transect.VIABLE_DAYS} growing days, years 351-450.")

    if tr is not None:
        print("\nSEA LEVEL AND GROWABLE LAND")
        print(sea_level_report(res, tr, args.ararat_elevation))

        print("\nNAMED PLACES: years above the sea, with a growing season, and both")
        for site_name, site_lat, site_elev in sites:
            print(site_report(site_name, site_lat, site_elev, site_runs))

    note("running the latent-heat switch (four combinations)")
    print("\nLATENT HEAT SWITCH: what the land air is allowed to receive")
    print(latent_heat_report(args.t_ocean, dimming, params, args.years, args.steps_per_year, not args.stratified))

    if not args.no_histories:
        note("running the aerosol histories")
        print(f"\nAEROSOL HISTORY: {dimming:.0%} peak dimming {where}, different time courses")
        print(history_report(args.t_ocean, dimming, params,
                             dict(years=args.years, steps_per_year=args.steps_per_year,
                                  well_mixed=not args.stratified, latent_heat=latent_on)))

    if not args.no_gcm_check:
        note("running Sultan & Gollmer's conditions")
        print("\nSULTAN & GOLLMER (2023) CONDITIONS: 24 C ocean, constant aerosol taken as 25 % dimming, 360 years")
        print(gcm_check_report(params, args.steps_per_year))

    if sweep is not None:
        print("\nPARAMETER SWEEP")
        print(sweep_table(sweep))

    csv_path = write_csv(res, os.path.join(args.outdir, "simulation_results.csv"))
    print(f"Wrote {csv_path}")
    if not args.no_plot:
        import visualize
        print("Wrote", visualize.plot_comparison(res, os.path.join(args.outdir, "simulation_results.png"),
                                                scenario=scenario, params=params))
        if tr is not None:
            print("Wrote", visualize.plot_growing_season(tr, os.path.join(args.outdir, "growing_season.png")))
        if sweep is not None:
            print("Wrote", visualize.plot_sweep(sweep, os.path.join(args.outdir, "sweep_results.png"),
                                                default=(args.t_ocean, dimming), params=params))
    note("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
