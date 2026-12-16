"""Time-stepping solver for the coupled ocean / high-latitude-continent box model.

State (per ensemble member):
    T_s     ocean surface-layer temperature (the whole column when well mixed)
    T_d     deep-ocean temperature (stratified option only)
    T_L     high-latitude continental air temperature
    m_L     ice mass per unit area on the continent            [kg m-2]
    T_R     air temperature of the regional diagnostic box (eastern Anatolia)
    m_R     snow/ice mass per unit area in that region         [kg m-2]

Two modes share every equation except the heat the continental air "sees":

    Mode A (uncoupled, ``coupled=False``)
        Snowfall is computed from the real, warm ocean, but the land energy
        equation is fed present-day marine air (temperature and humidity).  The
        extra sensible and latent heat carried by the extra moisture is dropped.
    Mode B (coupled, ``coupled=True``)
        The same air that delivers the moisture delivers its heat: sensible
        advection, L_v on condensation, L_f on freezing, and the extra water
        vapour adds greenhouse trapping.  Energy is conserved to round-off.

All members are integrated simultaneously as NumPy vectors, which is what makes
the parameter sweep cheap.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

import physics as ph
from physics import Params

MEAN_FIELDS = (
    "t_ocean_surface", "t_ocean_mean", "t_land", "t_region",
    "snow", "rain", "precip_region", "snow_region",
    "toa", "leak_land", "leak_region",
    "sw_land", "olr_land", "sens_land", "latent_land", "melt_land", "adv_land_seen",
    "sw_ocean", "olr_ocean", "export_ocean",
    "evap", "lh_bulk", "sh_bulk", "dimming", "grow_days_region", "sea_ice", "sea_ice_cover",
    "t_sea_surface_effective",
)
GROWING_THRESHOLD_C = 5.0      # thermal growing season: days with mean temperature above 5 degC


@dataclass(frozen=True)
class Calibration:
    """Transport coefficients fixed by requiring a present-day control climate."""

    exchange: float                 # ocean <-> continent air-mass exchange M [kg s-1]
    ocean_albedo: float             # planetary albedo of the ocean box
    region_exchange_marine: float   # region <-> marine air       [kg m-2 s-1]
    region_exchange_north: float    # region <-> continental air  [kg m-2 s-1]
    t_marine_present: float         # present-day marine air temperature [K]
    q_marine_present: float         # present-day marine specific humidity


def _qsat(t):
    return ph.saturation_specific_humidity(t, phase="auto")


def _melt_step(t_old, flux, mass, heat_capacity, k_melt, dt):
    """Advance an air temperature one step with implicit degree-day melt.

    Without ice the step is forward Euler.  With ice and T > 0 degC the melt
    sink Q_m = k_melt (T - T_f) is treated implicitly (it is stiff), and capped
    by the ice actually available.  Returns (T_new, Q_melt [W m-2]).
    """
    t_trial = t_old + dt * flux / heat_capacity
    melting = (mass > 0.0) & (t_trial > ph.T_FREEZE)
    c_dt = heat_capacity / dt
    t_impl = (c_dt * t_old + flux + k_melt * ph.T_FREEZE) / (c_dt + k_melt)
    q_melt = np.where(melting, k_melt * (t_impl - ph.T_FREEZE), 0.0)
    q_cap = mass * ph.L_F / dt
    capped = q_melt > q_cap
    q_melt = np.minimum(q_melt, q_cap)
    t_new = np.where(melting, np.where(capped, t_old + dt * (flux - q_melt) / heat_capacity, t_impl), t_trial)
    return t_new, q_melt


def integrate(t_ocean0_C, dimming, coupled, *, params: Params = Params(), cal: Calibration | None = None,
              years: int = 1000, steps_per_year: int = 73, well_mixed=True, hold_ocean: bool = False,
              latent_heat=None):
    """Integrate an ensemble.  Scalar or array inputs are broadcast together.

    Parameters
    ----------
    t_ocean0_C : initial (uniform) ocean temperature [degC]
    dimming    : peak fractional reduction of short-wave by volcanic aerosol
    coupled    : False -> Mode A, True -> Mode B
    latent_heat: whether the land air receives the latent heat (L_v on condensation, L_f on
                 freezing) of the precipitation that actually falls.  Default: same as ``coupled``.
                 False keeps only today's latent heating.  ``coupled`` alone then governs the
                 warm-air advection and the water-vapour greenhouse.
    well_mixed : True -> full-depth slab ocean; False -> mixed layer over a deep layer
    hold_ocean : keep the ocean at its initial temperature (used for calibration)

    Returns a dict of annual series with shape (years, n_members); temperatures
    in degC, water fluxes in m w.e. per year, energy fluxes in W m-2.
    """
    p = params
    if cal is None:
        cal = calibrate(p)

    args = np.broadcast_arrays(
        np.asarray(t_ocean0_C, float), np.asarray(dimming, float), np.asarray(coupled, bool),
        np.asarray(well_mixed, bool), np.asarray(cal.exchange, float),
        np.asarray(cal.region_exchange_marine, float), np.asarray(cal.region_exchange_north, float),
        np.asarray(coupled if latent_heat is None else latent_heat, bool),
    )
    t0_C, dim0, coupled, well_mixed, exchange, m_marine, m_north, latent = (np.atleast_1d(a).copy() for a in args)
    n = t0_C.size

    spy = int(steps_per_year)
    dt = ph.SECONDS_PER_YEAR / spy
    a_o, a_l, a_e = ph.OCEAN_AREA, ph.LAND_AREA, ph.EARTH_AREA

    # heat capacities
    c_full = ph.ocean_heat_capacity(p.ocean_depth)
    c_mix = ph.ocean_heat_capacity(p.mixed_layer_depth)
    c_deep = c_full - c_mix
    c_surf = np.where(well_mixed, c_full, c_mix)
    gamma = np.where(well_mixed, 0.0, p.deep_exchange)
    c_land, c_reg = p.heat_capacity_land, p.heat_capacity_region
    k_melt = ph.melt_energy_coefficient(p.degree_day_factor)
    emis = dict(eps_ref=p.eps_ref, k_wv=p.k_wv)

    # forcing time series
    phase = (np.arange(spy) + 0.5) / spy                    # year fraction, 0 = mid-winter
    cosw = np.cos(2.0 * np.pi * phase)
    s_land = p.insolation_land_mean - p.insolation_land_amp * cosw
    s_reg = p.insolation_region_mean - p.insolation_region_amp * cosw
    t_axis = (np.arange(years * spy) + 0.5) / spy
    prof = ph.aerosol_shape(t_axis, p)
    if p.volcanic_profile == "core":                        # the core gives the cut itself; 0 still means none
        dim0 = np.where(dim0 > 0.0, 1.0, 0.0)
    dim_ocean_on = 1.0 if p.dim_over_ocean else 0.0

    # state
    t_s = ph.c_to_k(t0_C)
    t_d = t_s.copy()
    t_l = np.full(n, ph.c_to_k(p.t_land_present_C))
    t_r = np.full(n, ph.c_to_k(p.t_region_present_C))
    m_l = np.zeros(n)
    m_r = np.zeros(n)
    m_si = np.zeros(n)                                       # sea ice, kg per m2 of ocean
    t_i = np.full(n, ph.T_FREEZE_SEA)                        # temperature of the sea-ice surface

    def enthalpy():
        """Global heat content [J], with ice carrying -L_f per kg relative to liquid."""
        return (a_o * (c_surf * t_s + np.where(well_mixed, 0.0, c_deep * t_d) - ph.L_F * m_si)
                + a_l * (c_land * t_l - ph.L_F * m_l))

    h0 = enthalpy()
    toa_cum = np.zeros(n)

    nf = len(MEAN_FIELDS)
    means = np.zeros((years, nf, n))
    acc = np.zeros((nf, n))
    out = {k: np.empty((years, n)) for k in (
        "t_land_max", "t_land_min", "t_region_max", "t_region_min",
        "ice_min", "ice_region_min", "ice_region_max", "energy_residual")}
    big = np.full(n, np.inf)
    tl_hi, tl_lo, tr_hi, tr_lo = -big, big.copy(), -big, big.copy()
    il_lo, ir_lo, ir_hi = big.copy(), big.copy(), -big
    to_m_per_yr = ph.SECONDS_PER_YEAR / ph.RHO_WATER
    melt_slot = MEAN_FIELDS.index("melt_land")

    for i in range(years * spy):
        k = i % spy
        dim = dim0 * prof[i]

        # ---- marine air and gross surface fluxes ------------------------------
        # the air above the sea follows open water where there is any and the ice surface elsewhere
        ice_cover = np.clip(m_si / (ph.RHO_ICE * p.sea_ice_cover_depth), 0.0, 1.0)
        t_surf = (1.0 - ice_cover) * t_s + ice_cover * t_i
        t_ma = t_surf - p.sea_air_dT
        q_ma = p.rh_marine * ph.saturation_specific_humidity(t_ma, phase="water")
        evap = (1.0 - ice_cover) * ph.RHO_AIR * p.c_exchange * p.wind * np.maximum(   # ice caps the sea
            ph.saturation_specific_humidity(t_s, phase="water") - q_ma, 0.0)
        sh_bulk = ph.RHO_AIR * ph.CP_AIR * p.c_exchange * p.wind * (t_surf - t_ma)
        # what the land energy equation is allowed to see
        t_ma_seen = np.where(coupled, t_ma, cal.t_marine_present)
        q_ma_seen = np.where(coupled, q_ma, cal.q_marine_present)

        # ---- high-latitude continent ------------------------------------------
        q_l = p.rh_land * _qsat(t_l)
        moist = np.minimum(exchange * np.maximum(q_ma - q_l, 0.0), evap * a_o)   # kg s-1, real
        precip_l = moist / a_l
        snow_l = t_l <= ph.T_FREEZE
        l_eff_l = ph.L_V + ph.L_F * snow_l
        sens_real = exchange * ph.CP_AIR * (t_ma - t_l) / a_l
        lat_real = precip_l * l_eff_l
        sens_seen = np.where(coupled, sens_real, (exchange / a_l) * ph.CP_AIR * (cal.t_marine_present - t_l))
        lat_seen = np.where(latent, lat_real,
                            (exchange / a_l) * np.maximum(cal.q_marine_present - q_l, 0.0) * l_eff_l)
        adv_seen = sens_seen + lat_seen
        q_gh = (1.0 - p.adv_vapor_fraction) * q_l + p.adv_vapor_fraction * q_ma_seen
        olr_l = ph.effective_emissivity(q_gh, **emis) * ph.SIGMA * t_l ** 4
        cover = np.clip(m_l / (ph.RHO_ICE * p.snow_cover_depth), 0.0, 1.0)
        sw_l = s_land[k] * (1.0 - (p.albedo_bare + (p.albedo_snow - p.albedo_bare) * cover)) * (1.0 - dim)
        flux_l = sw_l - olr_l + adv_seen

        # ---- regional diagnostic box (no feedback on the global budget) -------
        q_r = p.rh_land * _qsat(t_r)
        precip_r = m_marine * np.maximum(q_ma - q_r, 0.0)
        snow_r = t_r <= ph.T_FREEZE
        l_eff_r = ph.L_V + ph.L_F * snow_r
        north_r = m_north * ph.CP_AIR * (t_l - t_r)
        adv_r_real = m_marine * ph.CP_AIR * (t_ma - t_r) + precip_r * l_eff_r + north_r
        lat_r_seen = np.where(latent, precip_r * l_eff_r,
                              m_marine * np.maximum(cal.q_marine_present - q_r, 0.0) * l_eff_r)
        adv_r_seen = m_marine * ph.CP_AIR * (t_ma_seen - t_r) + lat_r_seen + north_r
        q_gh_r = (1.0 - p.adv_vapor_fraction) * q_r + p.adv_vapor_fraction * q_ma_seen
        olr_r = ph.effective_emissivity(q_gh_r, **emis) * ph.SIGMA * t_r ** 4
        cover_r = np.clip(m_r / (ph.RHO_ICE * p.snow_cover_depth), 0.0, 1.0)
        sw_r = s_reg[k] * (1.0 - (p.albedo_bare_region + (p.albedo_snow - p.albedo_bare_region) * cover_r)) * (1.0 - dim)
        flux_r = sw_r - olr_r + adv_r_seen

        # ---- ocean column (TOA radiation minus export to the continent) -------
        export = (exchange * ph.CP_AIR * (t_ma - t_l) + moist * ph.L_V) / a_o       # W per m2 ocean
        sun_o = p.insolation_ocean * (1.0 - dim * dim_ocean_on)
        eps_o = ph.effective_emissivity(q_ma, **emis)
        # sea-ice surface temperature: sunlight - infrared - export + conduction from the water = 0
        # (Newton steps from the last value; it cannot exceed the melting point)
        sw_ice = sun_o * (1.0 - p.albedo_snow)
        h_ice = np.maximum(m_si / ph.RHO_ICE, 1e-3) / np.maximum(ice_cover, 1e-3)
        k_h = p.sea_ice_conductivity / h_ice
        for _ in range(3):
            resid = sw_ice - eps_o * ph.SIGMA * t_i ** 4 - export + k_h * (ph.T_FREEZE_SEA - t_i)
            t_i = t_i + resid / (4.0 * eps_o * ph.SIGMA * t_i ** 3 + k_h)
        t_i = np.where(ice_cover > 0.0, np.clip(t_i, 150.0, ph.T_FREEZE_SEA), ph.T_FREEZE_SEA)
        sw_o = (1.0 - ice_cover) * sun_o * (1.0 - cal.ocean_albedo) + ice_cover * sw_ice
        olr_o = eps_o * ph.SIGMA * ((1.0 - ice_cover) * t_s ** 4 + ice_cover * t_i ** 4)
        flux_o = sw_o - olr_o - export
        toa = (a_o * (sw_o - olr_o) + a_l * (sw_l - olr_l)) / a_e

        # ---- diagnostics (pre-step values, consistent with the fluxes) --------
        t_mean = np.where(well_mixed, t_s, (c_mix * t_s + c_deep * t_d) / c_full)
        acc += np.stack((
            t_s - ph.T_FREEZE, t_mean - ph.T_FREEZE, t_l - ph.T_FREEZE, t_r - ph.T_FREEZE,
            precip_l * snow_l * to_m_per_yr, precip_l * ~snow_l * to_m_per_yr,
            precip_r * to_m_per_yr, precip_r * snow_r * to_m_per_yr,
            toa, sens_real + lat_real - adv_seen, adv_r_real - adv_r_seen,
            sw_l, olr_l, sens_real, lat_real, np.zeros(n), adv_seen,
            sw_o, olr_o, export,
            evap * to_m_per_yr, ph.L_V * evap, sh_bulk, dim,
            (t_r > ph.T_FREEZE + GROWING_THRESHOLD_C) * 365.25,
            m_si / ph.RHO_ICE, ice_cover, t_surf - ph.T_FREEZE,
        ))
        np.maximum(tl_hi, t_l, out=tl_hi); np.minimum(tl_lo, t_l, out=tl_lo)
        np.maximum(tr_hi, t_r, out=tr_hi); np.minimum(tr_lo, t_r, out=tr_lo)

        # ---- advance state ----------------------------------------------------
        m_l = m_l + precip_l * snow_l * dt
        t_l, q_melt_l = _melt_step(t_l, flux_l, m_l, c_land, k_melt, dt)
        m_l = np.maximum(m_l - q_melt_l * dt / ph.L_F, 0.0)
        acc[melt_slot] += q_melt_l

        m_r = m_r + precip_r * snow_r * dt
        t_r, q_melt_r = _melt_step(t_r, flux_r, m_r, c_reg, k_melt, dt)
        m_r = np.maximum(m_r - q_melt_r * dt / ph.L_F, 0.0)

        if not hold_ocean:
            deep_flux = gamma * (t_s - t_d)
            t_s = t_s + dt * (flux_o - deep_flux) / c_surf
            # sea ice: the surface cannot cool below freezing; the heat it would have lost freezes
            # water instead, and any later surplus melts that ice before the water warms
            froze = np.maximum(c_surf * (ph.T_FREEZE_SEA - t_s), 0.0) / ph.L_F
            t_s = np.maximum(t_s, ph.T_FREEZE_SEA)
            melted = np.minimum(m_si, c_surf * (t_s - ph.T_FREEZE_SEA) / ph.L_F)
            m_si = m_si + froze - melted
            t_s = t_s - melted * ph.L_F / c_surf
            t_d = np.where(well_mixed, t_s, t_d + dt * deep_flux / c_deep)
        toa_cum += toa * a_e * dt

        np.minimum(il_lo, m_l, out=il_lo)
        np.minimum(ir_lo, m_r, out=ir_lo); np.maximum(ir_hi, m_r, out=ir_hi)

        if k == spy - 1:                                     # close the year
            y = i // spy
            means[y] = acc / spy
            acc[:] = 0.0
            out["t_land_max"][y] = tl_hi - ph.T_FREEZE; out["t_land_min"][y] = tl_lo - ph.T_FREEZE
            out["t_region_max"][y] = tr_hi - ph.T_FREEZE; out["t_region_min"][y] = tr_lo - ph.T_FREEZE
            out["ice_min"][y] = il_lo / ph.RHO_ICE
            out["ice_region_min"][y] = ir_lo / ph.RHO_ICE
            out["ice_region_max"][y] = ir_hi / ph.RHO_ICE
            out["energy_residual"][y] = (enthalpy() - h0 - toa_cum) / (a_e * (i + 1) * dt)
            for arr, val in ((tl_hi, -np.inf), (tl_lo, np.inf), (tr_hi, -np.inf), (tr_lo, np.inf),
                             (il_lo, np.inf), (ir_lo, np.inf), (ir_hi, -np.inf)):
                arr[:] = val

    for j, name in enumerate(MEAN_FIELDS):
        out[name] = means[:, j, :]
    out["year"] = np.arange(1, years + 1, dtype=float)
    out["ice_thickness"] = out["ice_min"]                    # perennial (late-summer) ice [m]
    out["sea_level_drop"] = ph.sea_level_drop(out["ice_min"] * ph.RHO_ICE)
    # Year 0 has no ice at all, so with today's total water the sea starts ICE_TODAY_SEA_LEVEL above
    # today's shoreline and falls as ice builds.  (The energy budget keeps today's ocean area and depth.)
    out["sea_level_vs_today"] = ph.ICE_TODAY_SEA_LEVEL - out["sea_level_drop"]
    return out


# --------------------------------------------------------------------------- #
# Calibration against a present-day control climate
# --------------------------------------------------------------------------- #
@lru_cache(maxsize=16)
def calibrate(params: Params = Params()) -> Calibration:
    """Fix the transport coefficients so the coupled model reproduces today.

    1. The ocean<->continent exchange M is chosen so the high-latitude continent
       has the target annual-mean temperature when the ocean is at today's SST.
    2. The regional box's two exchange coefficients are chosen so eastern
       Anatolia has today's annual-mean temperature and precipitation.
    3. The ocean-box albedo is chosen so today's SST is the ocean's equilibrium.
    """
    p = params
    t_o = p.t_ocean_present_C
    t_ma = float(ph.c_to_k(t_o) - p.sea_air_dT)
    q_ma = float(p.rh_marine * ph.saturation_specific_humidity(t_ma, phase="water"))
    base = Calibration(2.0e11, 0.30, 3.0e-3, 3.0e-3, t_ma, q_ma)
    spin = dict(params=p, years=30, hold_ocean=True)

    grid = np.linspace(0.2e11, 8.0e11, 300)
    t_land = integrate(t_o, 0.0, True, cal=replace(base, exchange=grid), **spin)["t_land"][-1]
    # weak exchange can leave the box on a cold, permanently snow-covered branch, so the curve
    # is not monotonic; take the crossing on the warm (seasonally snow-free) branch
    below = np.nonzero(t_land < p.t_land_present_C)[0]
    if below.size == 0 or below[-1] == grid.size - 1:
        raise RuntimeError("cannot calibrate ocean-continent exchange for these parameters")
    j = below[-1]
    exchange = float(np.interp(p.t_land_present_C, t_land[j:j + 2], grid[j:j + 2]))

    m_marine = 3.0e-3
    grid_n = np.linspace(0.0, 3.0e-2, 300)
    for _ in range(6):
        res = integrate(t_o, 0.0, True, cal=replace(base, exchange=exchange, region_exchange_marine=m_marine,
                                                    region_exchange_north=grid_n), **spin)
        t_reg, p_reg = res["t_region"][-1], res["precip_region"][-1]
        if not (t_reg[-1] < p.t_region_present_C < t_reg[0]):
            raise RuntimeError("cannot calibrate the regional box for these parameters")
        m_north = float(np.interp(p.t_region_present_C, t_reg[::-1], grid_n[::-1]))
        m_marine *= p.precip_region_present / float(np.interp(m_north, grid_n, p_reg))

    cal = replace(base, exchange=exchange, region_exchange_marine=m_marine, region_exchange_north=m_north)
    res = integrate(t_o, 0.0, True, cal=cal, **spin)
    needed = float(res["olr_ocean"][-1, 0] + res["export_ocean"][-1, 0])
    return replace(cal, ocean_albedo=1.0 - needed / p.insolation_ocean)


# --------------------------------------------------------------------------- #
# Convenience runners
# --------------------------------------------------------------------------- #
def _member(out, j):
    return {k: (v if v.ndim == 1 else v[:, j]) for k, v in out.items()}


def run_comparison(t_ocean0_C=30.0, dimming=0.25, *, years=1000, well_mixed=True,
                   params: Params = Params(), steps_per_year=73, latent_heat=True):
    """Run Mode A and Mode B for one scenario.  Returns {'A': series, 'B': series}.

    ``latent_heat=False`` switches off Mode B's accounting of the latent heat of the
    extra precipitation (Mode A never has it).
    """
    out = integrate(t_ocean0_C, dimming, np.array([False, True]), params=params, years=years,
                    well_mixed=well_mixed, steps_per_year=steps_per_year,
                    latent_heat=np.array([False, bool(latent_heat)]))
    return {"A": _member(out, 0), "B": _member(out, 1)}


LATENT_CASES = (                      # label, coupled, latent heat
    ("A: nothing delivered", False, False),
    ("A + latent heat", False, True),
    ("B without latent heat", True, False),
    ("B: everything delivered", True, True),
)


def run_latent_heat_cases(t_ocean0_C=30.0, dimming=0.25, *, years=1000, well_mixed=True,
                          params: Params = Params(), steps_per_year=73):
    """The four combinations of the two switches, to isolate what latent heat does."""
    out = integrate(t_ocean0_C, dimming, np.array([c for _, c, _ in LATENT_CASES]), params=params, years=years,
                    well_mixed=well_mixed, steps_per_year=steps_per_year,
                    latent_heat=np.array([h for _, _, h in LATENT_CASES]))
    return {label: _member(out, j) for j, (label, _, _) in enumerate(LATENT_CASES)}


def run_control(*, years=200, params: Params = Params(), steps_per_year=73):
    """Present-day control: today's SST, no volcanic dimming, both modes."""
    return run_comparison(params.t_ocean_present_C, 0.0, years=years, params=params,
                          steps_per_year=steps_per_year)


SAMPLE_YEARS = (10, 50, 100, 200, 500, 700, 1000)
TUNDRA_SUMMER_C = 10.0     # Koeppen: warmest month below 10 degC = tundra, no trees or cereals


def summarize(series):
    """Headline numbers for one run (a dict of annual series)."""
    yr = series["year"]
    n = len(yr)
    ice = series["ice_thickness"]
    years = tuple(y for y in SAMPLE_YEARS if y <= n)

    def at(name, year):
        return float(series[name][min(int(year), n) - 1])

    def table(name):
        return {y: at(name, y) for y in years}

    def first_last(mask):
        idx = np.nonzero(mask)[0]
        return (float(yr[idx[0]]), float(yr[idx[-1]])) if idx.size else (None, None)

    i_peak = int(np.argmax(ice))
    reached = np.nonzero(ice >= ph.MODERN_ICE_SHEET_THICKNESS)[0]
    n500 = min(500, n)
    snow, rain = series["snow"][:n500].sum(), series["rain"][:n500].sum()
    reg_snow = series["ice_region_min"] > 0.0
    reg_tundra = series["t_region_max"][1:] < TUNDRA_SUMMER_C      # skip the start-up year
    return {
        "ice_500": at("ice_thickness", 500), "ice_700": at("ice_thickness", 700),
        "ice_peak": float(ice[i_peak]), "ice_peak_year": float(yr[i_peak]),
        "ice_onset_year": first_last(ice > 0.0)[0],
        "year_3000m": float(yr[reached[0]]) if reached.size else None,
        "sea_level_500": at("sea_level_drop", 500), "sea_level_700": at("sea_level_drop", 700),
        "sea_level_drop_peak": float(series["sea_level_drop"][i_peak]),
        "snow_fraction_500": float(snow / max(snow + rain, 1e-12)),
        "precip_mean_500": float((snow + rain) / n500),
        "t_ocean": table("t_ocean_mean"), "t_ocean_surface": table("t_ocean_surface"),
        "t_land": table("t_land"), "t_land_summer": table("t_land_max"), "t_land_winter": table("t_land_min"),
        "t_region": table("t_region"), "t_region_summer": table("t_region_max"),
        "t_region_winter": table("t_region_min"),
        "region_perennial_snow_years": int(np.count_nonzero(reg_snow)),
        "region_perennial_snow_span": first_last(reg_snow),
        "region_tundra_years": int(np.count_nonzero(reg_tundra)),
        "region_tundra_span": first_last(np.concatenate(([False], reg_tundra))),
        "region_grow_days": table("grow_days_region"),
        "leak_land_mean_100": float(series["leak_land"][: min(100, n)].mean()),
        "leak_land_year_1": float(series["leak_land"][0]),
        "ocean_freeze_year": first_last(series["sea_ice"] > 0.0)[0],
        "sea_ice": table("sea_ice"),
        "energy_residual": float(series["energy_residual"][-1]),
    }


def run_sweep(t_ocean_values=None, dimming_values=None, *, years=1000, well_mixed=True,
              params: Params = Params(), steps_per_year=73):
    """Sweep initial ocean temperature x volcanic dimming for both modes at once.

    Returns arrays of shape (2, n_T, n_dimming); axis 0 is (Mode A, Mode B).
    """
    t_vals = np.arange(20.0, 35.01, 1.0) if t_ocean_values is None else np.asarray(t_ocean_values, float)
    d_vals = np.arange(0.0, 0.501, 0.05) if dimming_values is None else np.asarray(dimming_values, float)
    mode, tt, dd = np.meshgrid([False, True], t_vals, d_vals, indexing="ij")
    out = integrate(tt.ravel(), dd.ravel(), mode.ravel(), params=params, years=years,
                    well_mixed=well_mixed, steps_per_year=steps_per_year)
    ice = out["ice_thickness"]

    def grid(a):
        return np.asarray(a).reshape(mode.shape)

    i500, i700 = min(500, years) - 1, min(700, years) - 1
    snow, rain = out["snow"][: i500 + 1].sum(0), out["rain"][: i500 + 1].sum(0)
    return {
        "t_ocean": t_vals, "dimming": d_vals,
        "ice_500": grid(ice[i500]), "ice_700": grid(ice[i700]), "ice_peak": grid(ice.max(0)),
        "snow_fraction_500": grid(snow / np.maximum(snow + rain, 1e-12)),
        "t_land_100": grid(out["t_land"][min(100, years) - 1]),
        "t_land_summer_100": grid(out["t_land_max"][min(100, years) - 1]),
        "t_region_100": grid(out["t_region"][min(100, years) - 1]),
        "t_region_summer_100": grid(out["t_region_max"][min(100, years) - 1]),
    }
