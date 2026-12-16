"""Core thermodynamics for the post-Flood rapid-ice-age box model.

Everything here is a pure function of its arguments (NumPy-vectorised, SI units,
temperatures in kelvin unless a name ends in ``_C``).  The time stepping lives in
``simulator.py``; the equations are documented in ``README.md``.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# --------------------------------------------------------------------------- #
# Physical constants
# --------------------------------------------------------------------------- #
SIGMA = 5.670374419e-8        # Stefan-Boltzmann constant            [W m-2 K-4]
L_V = 2.5e6                   # latent heat of vaporisation          [J kg-1]
L_F = 3.34e5                  # latent heat of fusion                [J kg-1]
L_S = L_V + L_F               # latent heat of deposition (vapour->ice)
CP_AIR = 1004.0               # specific heat of dry air             [J kg-1 K-1]
CP_SEAWATER = 3990.0          # specific heat of sea water           [J kg-1 K-1]
RHO_SEAWATER = 1025.0         # [kg m-3]
RHO_WATER = 1000.0            # fresh water                          [kg m-3]
RHO_ICE = 917.0               # glacier ice                          [kg m-3]
RHO_AIR = 1.2                 # near-surface air                     [kg m-3]
R_V = 461.5                   # gas constant of water vapour         [J kg-1 K-1]
EPSILON = 0.622               # M_water / M_dry_air
P_SURFACE = 101325.0          # [Pa]
T_FREEZE = 273.15             # [K]
T_FREEZE_SEA = 271.35         # sea water freezes at about -1.8 degC [K]
SECONDS_PER_DAY = 86400.0
SECONDS_PER_YEAR = 365.25 * SECONDS_PER_DAY

EARTH_AREA = 5.10e14          # [m2]
OCEAN_AREA = 3.61e14          # [m2]  (70.8 % of the globe)
LAND_AREA = EARTH_AREA - OCEAN_AREA   # 1.49e14 m2 (29.2 %)
OCEAN_DEPTH = 3700.0          # [m]   -> volume 1.336e18 m3

MODERN_ICE_SHEET_THICKNESS = 3000.0   # Greenland / Antarctic summit scale [m]
ICE_TODAY_SEA_LEVEL = 65.0            # sea level held in today's ice: Antarctica ~58 m + Greenland ~7 m [m]


def c_to_k(t_c):
    return np.asarray(t_c, dtype=float) + T_FREEZE


def k_to_c(t_k):
    return np.asarray(t_k, dtype=float) - T_FREEZE


# --------------------------------------------------------------------------- #
# Moist thermodynamics
# --------------------------------------------------------------------------- #
def saturation_vapor_pressure(t_k, phase="auto"):
    """Saturation vapour pressure e_s(T) [Pa] (integrated Clausius-Clapeyron).

    Magnus-form fits: Bolton (1980) over liquid water, Alduchov & Eskridge (1996)
    over ice.  ``phase='auto'`` uses ice below 0 degC and water above; both
    branches equal 611.2 Pa at 0 degC so the function is continuous.
    """
    tc = np.asarray(t_k, dtype=float) - T_FREEZE
    water = 611.2 * np.exp(17.67 * tc / (tc + 243.5))
    if phase == "water":
        return water
    ice = 611.2 * np.exp(22.46 * tc / (tc + 272.62))
    if phase == "ice":
        return ice
    if phase != "auto":
        raise ValueError(f"unknown phase {phase!r}")
    return np.where(tc < 0.0, ice, water)


def specific_humidity(e, p=P_SURFACE):
    """Specific humidity q [kg/kg] from vapour pressure e [Pa]."""
    e = np.asarray(e, dtype=float)
    return EPSILON * e / (p - (1.0 - EPSILON) * e)


def saturation_specific_humidity(t_k, p=P_SURFACE, phase="auto"):
    return specific_humidity(saturation_vapor_pressure(t_k, phase), p)


# --------------------------------------------------------------------------- #
# Surface (bulk aerodynamic) fluxes
# --------------------------------------------------------------------------- #
def bulk_evaporation(t_sst, t_air, rh_air, wind=7.0, c_e=1.2e-3):
    """Evaporation E = rho_a C_E U (q_s(SST) - RH q_s(T_air))  [kg m-2 s-1], >= 0."""
    dq = saturation_specific_humidity(t_sst, phase="water") - rh_air * saturation_specific_humidity(
        t_air, phase="water"
    )
    return RHO_AIR * c_e * wind * np.maximum(dq, 0.0)


def bulk_latent_heat_flux(t_sst, t_air, rh_air, wind=7.0, c_e=1.2e-3):
    """Latent heat flux L_v E leaving the sea surface [W m-2]."""
    return L_V * bulk_evaporation(t_sst, t_air, rh_air, wind, c_e)


def bulk_sensible_heat_flux(t_sst, t_air, wind=7.0, c_h=1.2e-3):
    """Sensible heat flux rho_a c_p C_H U (SST - T_air) [W m-2], positive upward."""
    return RHO_AIR * CP_AIR * c_h * wind * (np.asarray(t_sst, float) - np.asarray(t_air, float))


# --------------------------------------------------------------------------- #
# Radiation
# --------------------------------------------------------------------------- #
T_REF = 288.15
RH_REF = 0.80
Q_REF = float(RH_REF * saturation_specific_humidity(T_REF, phase="water"))


def effective_emissivity(q, eps_ref=0.61, k_wv=0.07, q_ref=Q_REF, eps_min=0.35, eps_max=0.95):
    """Effective planetary long-wave emissivity with water-vapour feedback.

    eps = eps_ref - k_wv * ln(q / q_ref), clipped to [eps_min, eps_max].

    eps_ref = 0.61 reproduces today's global OLR (~239 W m-2 at 288 K) and
    includes the CO2 and mean cloud greenhouse.  The logarithmic dependence on
    column water vapour is the standard grey-atmosphere scaling; k_wv = 0.07
    gives a water-vapour feedback of ~1.8 W m-2 K-1 at 288 K.
    """
    q = np.maximum(np.asarray(q, dtype=float), 1e-9)
    return np.clip(eps_ref - k_wv * np.log(q / q_ref), eps_min, eps_max)


def outgoing_longwave(t_k, q, **kw):
    """OLR = eps(q) sigma T^4  [W m-2]."""
    return effective_emissivity(q, **kw) * SIGMA * np.asarray(t_k, dtype=float) ** 4


def absorbed_shortwave(insolation, albedo, dimming=0.0):
    """Absorbed solar = S (1 - albedo) (1 - dimming)  [W m-2]."""
    return np.asarray(insolation, float) * (1.0 - np.asarray(albedo, float)) * (1.0 - np.asarray(dimming, float))


def dimming_from_tau(tau):
    """Fractional short-wave reduction for an effective aerosol optical depth."""
    return 1.0 - np.exp(-np.asarray(tau, dtype=float))


def tau_from_dimming(dimming):
    """Effective optical depth tau = -ln(1 - dimming)."""
    return -np.log1p(-np.asarray(dimming, dtype=float))


def volcanic_profile(t_years, profile="sustained", duration=500.0, decay=50.0,
                     interval=10.0, residence=1.0):
    """Time shape f(t) in [0, 1] multiplying the peak volcanic dimming.

    sustained : 1 until ``duration`` years, then exp(-(t - duration)/decay)
    decay     : exp(-t/decay) from year 0
    periodic  : an eruption every ``interval`` years, each loading decaying with
                the stratospheric ``residence`` time
    constant  : 1 for the whole run
    """
    t = np.asarray(t_years, dtype=float)
    if profile == "constant":
        return np.ones_like(t)
    if profile == "sustained":
        return np.where(t < duration, 1.0, np.exp(-np.maximum(t - duration, 0.0) / decay))
    if profile == "decay":
        return np.exp(-t / decay)
    if profile == "periodic":
        return np.exp(-np.mod(t, interval) / residence)
    raise ValueError(f"unknown volcanic profile {profile!r}")


def aerosol_shape(t_years, p):
    """What multiplies the run's dimming at times t: ``volcanic_profile`` for the shaped profiles, or,
    for profile 'core', the cut in sunlight itself from the GISP2 sulfate (the run's dimming is then
    replaced by 1; see core_aerosol.py)."""
    if p.volcanic_profile == "core":
        import core_aerosol
        return core_aerosol.cut_at(t_years, sulfate=p.core_sulfate, fraction=p.core_fraction, years=p.core_years,
                                   flood_age=p.core_flood_age, factor_km2=p.core_factor_km2, large=p.core_large)
    return volcanic_profile(t_years, p.volcanic_profile, p.volcanic_duration, p.volcanic_decay,
                            p.eruption_interval, p.aerosol_residence)


# --------------------------------------------------------------------------- #
# Precipitation phase, latent heating, ice
# --------------------------------------------------------------------------- #
def is_snow(t_air_k):
    """Precipitation falls as snow when T_air <= 0 degC, otherwise as rain."""
    return np.asarray(t_air_k, dtype=float) <= T_FREEZE


def latent_heating(precip, t_air_k):
    """Heat released into the air column by precipitation [W m-2].

    Condensation always releases L_v per kg; if the precipitation is frozen the
    column additionally receives L_f (vapour -> ice releases L_s = L_v + L_f).
    ``precip`` is in kg m-2 s-1.
    """
    return np.asarray(precip, float) * (L_V + L_F * is_snow(t_air_k))


def melt_energy_coefficient(ddf_m_per_day_per_k):
    """Convert a degree-day factor [m w.e. day-1 K-1] to W m-2 K-1 of melt heat."""
    return RHO_WATER * L_F * ddf_m_per_day_per_k / SECONDS_PER_DAY


def ice_thickness(ice_mass):
    """Ice thickness [m] from ice mass per unit area [kg m-2]."""
    return np.asarray(ice_mass, float) / RHO_ICE


def sea_level_drop(ice_mass, ice_area=LAND_AREA, ocean_area=OCEAN_AREA):
    """Global-mean sea-level fall [m] from storing ``ice_mass`` kg m-2 on ``ice_area``."""
    return np.asarray(ice_mass, float) * ice_area / (RHO_SEAWATER * ocean_area)


def ocean_heat_capacity(depth):
    """Areal heat capacity of a sea-water layer [J m-2 K-1]."""
    return RHO_SEAWATER * CP_SEAWATER * depth


# --------------------------------------------------------------------------- #
# Model parameters
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Params:
    """All tunable parameters.  Defaults are documented in README.md."""

    # --- ocean ----------------------------------------------------------------
    ocean_depth: float = OCEAN_DEPTH
    mixed_layer_depth: float = 100.0       # surface layer when stratified [m]
    deep_exchange: float = 0.7             # surface<->deep coupling [W m-2 K-1]
    sea_air_dT: float = 1.0                # SST minus marine air temperature [K]
    rh_marine: float = 0.80
    wind: float = 7.0                      # [m s-1]
    c_exchange: float = 1.2e-3             # bulk transfer coefficient C_E = C_H
    insolation_ocean: float = 378.6        # box-mean TOA insolation [W m-2]

    # --- high-latitude continental box -----------------------------------------
    insolation_land_mean: float = 250.0    # [W m-2]; with the ocean box gives 341 global
    insolation_land_amp: float = 230.0     # seasonal half-range [W m-2]
    heat_capacity_land: float = 1.5e7      # air column + active surface [J m-2 K-1]
    albedo_bare: float = 0.35              # planetary albedo, snow-free
    albedo_snow: float = 0.65              # planetary albedo, snow/ice covered
    snow_cover_depth: float = 0.05         # ice-equivalent depth for full cover [m]
    rh_land: float = 0.80
    adv_vapor_fraction: float = 0.30       # share of land column vapour that is marine
    degree_day_factor: float = 5.0e-3      # melt [m w.e. day-1 K-1]

    # --- regional diagnostic box (eastern Anatolia / Ararat) --------------------
    region_name: str = "Eastern Anatolia (Ararat region)"
    insolation_region_mean: float = 305.0  # ~39 N annual mean [W m-2]
    insolation_region_amp: float = 165.0
    heat_capacity_region: float = 1.5e7
    albedo_bare_region: float = 0.30

    # --- radiation --------------------------------------------------------------
    eps_ref: float = 0.61
    k_wv: float = 0.07

    # --- present-day calibration targets ---------------------------------------
    t_ocean_present_C: float = 18.0        # mean SST
    t_land_present_C: float = -5.0         # high-latitude continents, annual mean
    t_region_present_C: float = 8.0        # eastern Anatolian plateau, annual mean
    precip_region_present: float = 0.45    # [m yr-1]

    # --- volcanic aerosol -------------------------------------------------------
    volcanic_profile: str = "decay"        # fading from year 0; "sustained" holds it for volcanic_duration first
    volcanic_duration: float = 500.0       # [yr]  (profile='sustained')
    volcanic_decay: float = 200.0          # e-folding time [yr]
    eruption_interval: float = 10.0        # [yr]  (profile='periodic')
    aerosol_residence: float = 1.0         # [yr]  (profile='periodic')
    # profile='core': the cut in sunlight comes year by year from GISP2 sulfate (core_aerosol.py)
    core_sulfate: str = "nss"              # 'total', 'nss' (non-sea-salt) or 'volcanic' (spikes only)
    core_fraction: float = 0.8             # bottom share of the core, by depth, laid down first
    core_years: float = 700.0              # years that share took
    core_flood_age: float = 4350.0         # years from the Flood to today (the rest of the core)
    core_factor_km2: float = 2.0e9         # ice-sheet deposition to global loading (Gao et al. 2007)
    core_large: str = "linear"             # 'crowley' damps loadings above 15 Tg by the power 2/3
    dim_over_ocean: bool = True            # an aerosol layer shades land and sea alike (False = land only)
    sea_ice_cover_depth: float = 1.0       # mean sea-ice thickness at which the ocean box is fully covered [m]
    sea_ice_conductivity: float = 2.2      # [W m-1 K-1]
