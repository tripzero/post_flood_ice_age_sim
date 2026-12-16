"""Growing-season diagnostic on a latitude x elevation grid of land sites.

A post-processor: it takes the ocean temperature history of a finished run and
integrates one small land energy balance per site.  Sites do not feed back on
the ocean or on each other.

    C dT/dt = S(lat, t) (1 - albedo) (1 - d(t))  -  eps(q) sigma T^4
              + k (T_marine,seen - Gamma z - T)  +  (L_v + L_f [snow]) P_seen
              + R(lat, z)  -  Q_melt

    S        daily-mean top-of-atmosphere insolation from orbital geometry
    k        ventilation by marine air; one value, fitted so the control run
             reproduces today's seasonal temperature range over mid-latitude land
             (the seasons are a measured response of land to changing sunlight)
    R        constant residual holding every unresolved present-day heat
             transport; solved so each site has today's annual-mean temperature.
             Where R is negative (the tropics export heat) a loss of latent
             heating below today's reduces that export before it cools the site
    Gamma    lapse rate, 6.5 K per km: elevation enters through today's climate
             and through the air that reaches the site

Mode A sites see today's local marine air and today's latent heating; Mode B
sites see the actual sea.  The model has one ocean box, so local sea-surface
temperature needs a closure: the ocean starts uniform (the hypothesis) and
regains today's latitudinal gradient in proportion to how far the mean has
cooled back toward today's.

Today's climate by latitude (round numbers, Northern Hemisphere zonal means)
is the calibration target; the Southern Hemisphere is assumed symmetric.
"""
from __future__ import annotations

import numpy as np

import physics as ph
import simulator as sim
from physics import Params

LAT_KNOTS = np.arange(0.0, 71.0, 10.0)
T_SEA_LEVEL_TODAY_C = np.array([26.2, 26.7, 25.3, 20.4, 14.1, 5.8, -1.1, -10.7])   # annual-mean air temperature
SST_TODAY_C = np.array([27.5, 28.0, 26.5, 22.5, 16.0, 9.0, 6.0, 2.0])
PRECIP_TODAY_M_YR = np.array([2.0, 1.4, 0.7, 0.6, 0.6, 0.6, 0.5, 0.3])             # over land
# half the July-minus-January range of zonal-mean land air temperature, used to fit k
SEASONAL_AMPLITUDE_TODAY = {30.0: 9.0, 40.0: 12.5, 50.0: 15.0, 60.0: 17.5}

SOLAR_CONSTANT = 1361.0
OBLIQUITY_DEG = 23.44
LAPSE_RATE = 6.5e-3            # K per m
ARARAT_ELEVATION_M = 1700.0    # mean of the plateau around Ararat (Lake Van 1,640 m, Kars 1,750 m, Erzurum 1,900 m)
GROWING_THRESHOLD_C = 5.0      # thermal growing season: days with mean temperature above 5 degC
VIABLE_DAYS = 90               # rule of thumb: the shortest-season cereals (barley) need about three months
K_SCALES = (0.7, 1.0, 1.4)     # sensitivity: multiples of the fitted k (about +/-20 % in seasonal range)


def daily_insolation(lat_deg, year_fraction):
    """Daily-mean top-of-atmosphere insolation [W m-2]; year_fraction 0 = December solstice.

    Circular orbit.  Returns shape (len(year_fraction), len(lat_deg)).
    """
    phi = np.radians(np.atleast_1d(np.asarray(lat_deg, float)))[None, :]
    delta = np.radians(-OBLIQUITY_DEG * np.cos(2.0 * np.pi * np.atleast_1d(np.asarray(year_fraction, float))))[:, None]
    h0 = np.arccos(np.clip(-np.tan(phi) * np.tan(delta), -1.0, 1.0))
    return SOLAR_CONSTANT / np.pi * (h0 * np.sin(phi) * np.sin(delta) + np.cos(phi) * np.cos(delta) * np.sin(h0))


def _integrate(lat, elev, t_surface_C, t0_C, dimming, coupled, residual, k_values, params, years, spy,
               profile=True, latent=None):
    """Integrate all sites.  ``k_values`` in W m-2 K-1; state shape is (len(k_values), n_runs, n_sites)."""
    p = params
    lat, elev = np.asarray(lat, float), np.asarray(elev, float)
    t_surface = ph.c_to_k(np.asarray(t_surface_C, float)).reshape(years, -1)          # (years, runs)
    runs, n_sites = t_surface.shape[1], lat.size
    latent = np.broadcast_to(np.asarray(coupled if latent is None else latent, bool), (runs,))[None, :, None]
    coupled = np.broadcast_to(np.asarray(coupled, bool), (runs,))[None, :, None]
    k_values = np.atleast_1d(np.asarray(k_values, float))
    shape = (k_values.size, runs, n_sites)
    k_vent = k_values[:, None, None]
    dt = ph.SECONDS_PER_YEAR / spy
    days_per_step = 365.25 / spy

    t_today = ph.c_to_k(np.interp(lat, LAT_KNOTS, T_SEA_LEVEL_TODAY_C)) - LAPSE_RATE * elev
    offset = np.interp(lat, LAT_KNOTS, SST_TODAY_C) - p.t_ocean_present_C               # local SST minus global mean
    precip_today = np.interp(lat, LAT_KNOTS, PRECIP_TODAY_M_YR) * ph.RHO_WATER / ph.SECONDS_PER_YEAR
    t_pd = ph.c_to_k(p.t_ocean_present_C)
    t_ma_today = t_pd - p.sea_air_dT + offset
    q_ma_today = p.rh_marine * ph.saturation_specific_humidity(t_ma_today, phase="water")

    insolation = daily_insolation(lat, (np.arange(spy) + 0.5) / spy)                    # (spy, sites)
    t_axis = (np.arange(years * spy) + 0.5) / spy
    shape_t = ph.aerosol_shape(t_axis, p) if profile else np.ones_like(t_axis)
    if profile and p.volcanic_profile == "core" and dimming > 0.0:   # the core gives the cut itself
        dimming = 1.0
    k_melt = ph.melt_energy_coefficient(p.degree_day_factor)
    c_heat = p.heat_capacity_region
    t0 = float(ph.c_to_k(t0_C))
    grow_k = ph.T_FREEZE + GROWING_THRESHOLD_C

    temp = np.broadcast_to(t_today, shape).copy()
    mass = np.zeros(shape)
    out = {k: np.empty((years,) + shape) for k in ("t_mean", "t_max", "t_min", "grow_days", "gdd", "snow_min")}
    acc_t, acc_days, acc_gdd = np.zeros(shape), np.zeros(shape), np.zeros(shape)
    hi, lo, m_lo = np.full(shape, -np.inf), np.full(shape, np.inf), np.full(shape, np.inf)

    for i in range(years * spy):
        y, k = divmod(i, spy)
        t_s = t_surface[y][None, :, None]
        # ocean starts uniform and regains today's gradient as its mean returns to today's
        weight = np.clip((t0 - t_s) / (t0 - t_pd), 0.0, 1.0) if t0 > t_pd else 1.0
        t_ma = t_s - p.sea_air_dT + weight * offset
        q_ma = p.rh_marine * ph.saturation_specific_humidity(t_ma, phase="water")
        precip = precip_today * q_ma / q_ma_today                                       # moisture from the real sea
        t_seen = np.where(coupled, t_ma, t_ma_today)
        q_seen = np.where(coupled, q_ma, q_ma_today)
        p_seen = np.where(latent, precip, precip_today)

        snow = temp <= ph.T_FREEZE
        q_site = p.rh_land * ph.saturation_specific_humidity(temp)
        q_gh = (1.0 - p.adv_vapor_fraction) * q_site + p.adv_vapor_fraction * q_seen
        olr = ph.effective_emissivity(q_gh, eps_ref=p.eps_ref, k_wv=p.k_wv) * ph.SIGMA * temp ** 4
        cover = np.clip(mass / (ph.RHO_ICE * p.snow_cover_depth), 0.0, 1.0)
        albedo = p.albedo_bare_region + (p.albedo_snow - p.albedo_bare_region) * cover
        sw = insolation[k] * (1.0 - albedo) * (1.0 - dimming * shape_t[i])
        # R was calibrated together with today's latent heating.  Where R is negative the site
        # exports heat, and it cannot export more than it is supplied: a shortfall of latent
        # heating below today's first reduces that export, and only the remainder cools the site.
        shortfall = ph.L_V * np.maximum(precip_today - p_seen, 0.0)
        relief = np.minimum(shortfall, np.maximum(-residual, 0.0))
        flux = (sw - olr + k_vent * (t_seen - LAPSE_RATE * elev - temp)
                + p_seen * (ph.L_V + ph.L_F * snow) + relief + residual)

        acc_t += temp
        warm = temp > grow_k
        acc_days += warm * days_per_step
        acc_gdd += np.where(warm, temp - grow_k, 0.0) * days_per_step
        np.maximum(hi, temp, out=hi); np.minimum(lo, temp, out=lo)

        mass = mass + precip * snow * dt
        temp, q_melt = sim._melt_step(temp, flux, mass, c_heat, k_melt, dt)
        mass = np.maximum(mass - q_melt * dt / ph.L_F, 0.0)
        np.minimum(m_lo, mass, out=m_lo)

        if k == spy - 1:
            out["t_mean"][y] = acc_t / spy - ph.T_FREEZE
            out["t_max"][y], out["t_min"][y] = hi - ph.T_FREEZE, lo - ph.T_FREEZE
            out["grow_days"][y], out["gdd"][y] = acc_days, acc_gdd
            out["snow_min"][y] = m_lo / ph.RHO_ICE
            for arr, val in ((acc_t, 0.0), (acc_days, 0.0), (acc_gdd, 0.0), (hi, -np.inf), (lo, np.inf), (m_lo, np.inf)):
                arr[:] = val
    return out, ph.k_to_c(t_today)


def calibrate_residual(lat, elev, k_values, params, spy=73, spin_years=10, iterations=15):
    """Solve R(lat, z) for each k so the control run has today's annual-mean temperature.

    Bisection, each trial spun up from today's temperature with no snow, so the
    answer is a monotonic function of R even where snow cover makes it jump.
    Returns (R, control fields, remaining temperature error in K per k and site).  A site
    whose error stays large has no stable snow-free solution at today's temperature.
    """
    k_values = np.atleast_1d(np.asarray(k_values, float))
    shape = (k_values.size, 1, np.size(lat))
    low, high = np.full(shape, -500.0), np.full(shape, 500.0)
    t_ocean = np.full((spin_years, 1), params.t_ocean_present_C)

    def control(residual):
        return _integrate(lat, elev, t_ocean, params.t_ocean_present_C, 0.0, True, residual, k_values,
                          params, spin_years, spy, profile=False)

    for _ in range(iterations):
        mid = 0.5 * (low + high)
        out, target = control(mid)
        cold = out["t_mean"][-1] < target
        low, high = np.where(cold, mid, low), np.where(cold, high, mid)
    residual = 0.5 * (low + high)
    out, target = control(residual)
    return residual, {k: v[-1][:, 0, :] for k, v in out.items()}, np.abs(out["t_mean"][-1] - target)[:, 0, :]


def calibrate_ventilation(params: Params = Params(), spy=73):
    """Fit the single ventilation coefficient k [W m-2 K-1] to today's seasons.

    For a range of k the control run is calibrated at sea level at 30-60 N, and
    the k whose seasonal half-range best matches the observed one is returned.
    """
    lats = np.array(sorted(SEASONAL_AMPLITUDE_TODAY))
    observed = np.array([SEASONAL_AMPLITUDE_TODAY[x] for x in lats])
    k_grid = np.linspace(2.0, 16.0, 29)
    _, today, _ = calibrate_residual(lats, np.zeros_like(lats), k_grid, params, spy)
    amplitude = 0.5 * (today["t_max"] - today["t_min"])                 # (n_k, n_lat)
    misfit = ((amplitude - observed) ** 2).mean(axis=1)
    j = int(np.argmin(misfit))
    if 0 < j < len(k_grid) - 1:                                          # parabolic refinement
        a, b, c = misfit[j - 1: j + 2]
        return float(k_grid[j] + 0.5 * (a - c) / (a - 2 * b + c) * (k_grid[1] - k_grid[0]))
    return float(k_grid[j])


def run_transect(results, t_ocean0_C, dimming, *, params: Params = Params(), latitudes=None,
                 elevations=None, ararat_elevation=ARARAT_ELEVATION_M, k_scales=K_SCALES, steps_per_year=73,
                 latent_heat=True):
    """Growing season on a latitude x elevation grid for a Mode A / Mode B comparison.

    ``results`` is the output of ``simulator.run_comparison``.  Elevations stop
    at the Ararat-area mean: higher ground is colder than a region the main
    model already shows without a growing season.

    Elevation here means height above the sea of the time, not above today's.

    Returned arrays have shape (years, n_k, 2, n_lat, n_elev); axis 2 is (A, B).
    ``today`` holds the control values with shape (n_k, n_lat, n_elev).
    """
    lats = np.arange(0.0, 71.0, 5.0) if latitudes is None else np.asarray(latitudes, float)
    # eleven levels up to the cap plus one above it, so land that a lower sea leaves higher still has a value
    elevs = (ararat_elevation / 10.0 * np.arange(12) if elevations is None else np.asarray(elevations, float))
    grid_lat, grid_elev = (a.ravel() for a in np.meshgrid(lats, elevs, indexing="ij"))
    k_fit = calibrate_ventilation(params, steps_per_year)
    k_values = k_fit * np.asarray(k_scales, float)
    residual, today, error = calibrate_residual(grid_lat, grid_elev, k_values, params, steps_per_year)
    years = len(results["A"]["year"])
    # what the air over the sea sees: open water, or the ice surface once the ocean has frozen over
    t_surface = np.stack([results[m]["t_sea_surface_effective"] for m in "AB"], axis=1)
    out, _ = _integrate(grid_lat, grid_elev, t_surface, t_ocean0_C, dimming, np.array([False, True]), residual,
                        k_values, params, years, steps_per_year, latent=np.array([False, bool(latent_heat)]))
    grid = (lats.size, elevs.size)
    tr = {k: v.reshape(v.shape[:3] + grid) for k, v in out.items()}
    tr["today"] = {k: v.reshape(v.shape[:1] + grid) for k, v in today.items()}
    tr.update(latitudes=lats, elevations=elevs, k_scales=np.asarray(k_scales, float), k_fit=k_fit,
              year=results["A"]["year"], calibration_error=error.reshape(error.shape[:1] + grid),
              i_k=int(np.argmin(np.abs(np.asarray(k_scales) - 1.0))), cap=float(ararat_elevation),
              i_cap=int(np.argmin(np.abs(elevs - ararat_elevation))))
    return tr


def epoch_mean(tr, name, start, stop):
    """Mean of a field over years start..stop (inclusive, 1-based); shape (n_k, 2, n_lat, n_elev)."""
    stop = min(stop, len(tr["year"]))
    return tr[name][max(start, 1) - 1: stop].mean(axis=0)


def poleward_limit(days, latitudes, viable=VIABLE_DAYS):
    """Highest latitude that still has a viable growing season (None if no latitude does).

    ``days`` has latitude on its first axis.
    """
    days = np.asarray(days)
    ok = days >= viable
    limit = np.where(ok.any(axis=0), np.max(np.where(ok, latitudes.reshape((-1,) + (1,) * (days.ndim - 1)), -np.inf),
                                             axis=0), np.nan)
    return limit
