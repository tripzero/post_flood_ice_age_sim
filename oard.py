"""Oard's published heat-balance calculation, reproduced from his own tables.

Source: M. J. Oard, *An Ice Age Caused by the Genesis Flood* (ICR, 1990),
Appendix 1 "Derivation of Time for Maximum Glaciation" (Tables A1.1-A1.4) and
chapter 5.  The numbers below are transcribed from that appendix.

Oard's calculation is a static budget, not a simulation.  The ocean must lose
Q = 3.0e25 cal to cool from 30 to 10 degC.  That heat is assumed to leave
through the top of the atmosphere poleward of 40 N and 60 S, where absorbed
sunlight (cut by volcanic dust) is less than outgoing infrared:

    T = Q / ( |F_RE| - (F_A + F_O) )

    F_RE       = sum over latitude bands of (absorbed solar - outgoing IR) * area
    F_A + F_O  = heat carried into those bands from lower latitudes by the
                 atmosphere and ocean (it offsets the deficit)
"""
from __future__ import annotations

import numpy as np

import physics as ph

CAL = 4.184                                        # J per calorie
BANDS = ("40-50N", "50-60N", "60-70N", "70-80N", "80-90N", "60-70S", "70-80S", "80-90S")
SOLAR_TODAY = np.array([140.4, 111.6, 79.8, 52.2, 47.4, 54.6, 27.6, 20.4])        # kcal cm-2 yr-1 (A1.1)
IR_TODAY = np.array([160.2, 150.6, 142.2, 134.4, 129.0, 137.4, 125.4, 114.6])     # kcal cm-2 yr-1 (A1.2)
IR_POST_FLOOD = np.array([160.2, 150.6, 170.2, 161.3, 154.8, 164.9, 150.5, 137.5])  # +20 % poleward of 60 deg
AREA = np.array([31.50, 25.61, 18.91, 11.59, 3.91, 18.91, 11.59, 3.91]) * 1e16    # cm2 (A1.3)
OCEAN_HEAT_LOSS = 3.0e25                           # cal, 30 -> 10 degC
TRANSPORT_PRESENT = 6.4e22                         # cal yr-1
TRANSPORT_MAXIMUM = 8.4e22                         # cal yr-1
REDUCTIONS = (0.10, 0.25, 0.50, 0.75)
CASES = ("zero", "best", "present", "maximum")
PUBLISHED_YEARS = {                                # Table A1.4
    "zero": (297, 256, 207, 174),
    "best": (746, 492, 309, 227),
    "present": (811, 566, 370, 278),
    "maximum": (1765, 909, 492, 341),
}
# Published results (chapter 5): the model is compared against these.
PUBLISHED = {
    "time_to_maximum_yr": 492, "ocean_start_C": 30.0, "ocean_at_maximum_C": 10.0,
    "ice_depth_nh_m": 700.0, "ice_depth_antarctica_m": 1200.0,
    "accumulation_nh_m_per_yr": 1.4, "accumulation_antarctica_m_per_yr": 2.4,
    "deglaciation_yr": 200, "total_duration_yr": 700, "summer_cooling_C": (10.0, 12.0),
}
# Areas the published depths apply to.  Appendix 2 could not be retrieved, so
# these are this project's own estimates: land poleward of 40 N, and Antarctica.
AREA_LAND_NORTH_OF_40N = 4.8e13                    # m2
AREA_ANTARCTICA = 1.4e13                           # m2


def radiative_deficit(reduction, infrared=IR_POST_FLOOD):
    """|F_RE| in cal per year for a fractional reduction of absorbed sunlight."""
    return float(-np.sum((SOLAR_TODAY * (1.0 - reduction) - infrared) * AREA) * 1e3)


def transport(case, reduction):
    """Heat imported from lower latitudes, F_A + F_O, in cal per year."""
    if case == "zero":
        return 0.0
    if case == "best":                             # cut by half the solar reduction
        return TRANSPORT_PRESENT * (1.0 - reduction / 2.0)
    if case == "present":
        return TRANSPORT_PRESENT
    if case == "maximum":
        return TRANSPORT_MAXIMUM
    raise ValueError(f"unknown transport case {case!r}")


def time_to_glacial_maximum(reduction=0.25, case="best", *, heat=OCEAN_HEAT_LOSS, infrared=IR_POST_FLOOD):
    """Years for the ocean to lose ``heat`` calories under Oard's budget."""
    return heat / (radiative_deficit(reduction, infrared) - transport(case, reduction))


def reproduce_table():
    """Recompute Table A1.4.  Returns {case: [(published, recomputed), ...]}."""
    return {c: [(PUBLISHED_YEARS[c][j], time_to_glacial_maximum(r, c)) for j, r in enumerate(REDUCTIONS)]
            for c in CASES}


def implied_fluxes(reduction=0.25, case="best"):
    """Oard's best case expressed in this model's units (W m-2)."""
    to_watts = CAL / ph.SECONDS_PER_YEAR
    band_area = AREA.sum() * 1e-4                                   # m2
    years = time_to_glacial_maximum(reduction, case)
    return {
        "years": years,
        "deficit_W_m2_bands": radiative_deficit(reduction) * to_watts / band_area,
        "transport_W_m2_bands": transport(case, reduction) * to_watts / band_area,
        "ocean_loss_W_m2_ocean": OCEAN_HEAT_LOSS / years * to_watts / ph.OCEAN_AREA,
    }


def published_ice_volume():
    """Ice volume implied by the published mean depths on the assumed areas [m3]."""
    return (PUBLISHED["ice_depth_nh_m"] * AREA_LAND_NORTH_OF_40N
            + PUBLISHED["ice_depth_antarctica_m"] * AREA_ANTARCTICA)


def compare_with_model(series):
    """Put one model run on Oard's terms.  ``series`` is a run from the simulator."""
    n = len(series["year"])
    i500 = min(500, n) - 1
    footprint = AREA_LAND_NORTH_OF_40N + AREA_ANTARCTICA
    volume = float(series["ice_thickness"][i500]) * ph.LAND_AREA
    below = np.nonzero(series["t_ocean_mean"] <= PUBLISHED["ocean_at_maximum_C"])[0]
    cooling = float(series["t_ocean_mean"][0] - series["t_ocean_mean"][i500])
    snow_ice = float(series["snow"][: i500 + 1].mean()) * ph.RHO_WATER / ph.RHO_ICE
    return {
        "ocean_at_500_C": float(series["t_ocean_mean"][i500]),
        "ocean_min_C": float(series["t_ocean_mean"].min()),
        "year_ocean_reaches_10C": float(series["year"][below[0]]) if below.size else None,
        "ocean_loss_W_m2_ocean": cooling * ph.ocean_heat_capacity(ph.OCEAN_DEPTH) / ((i500 + 1) * ph.SECONDS_PER_YEAR),
        "ice_volume_500_m3": volume,
        "depth_on_oard_footprint_m": volume / footprint,
        "published_depth_on_footprint_m": published_ice_volume() / footprint,
        "volume_ratio": volume / published_ice_volume(),
        "snowfall_on_footprint_m_ice_per_yr": snow_ice * ph.LAND_AREA / footprint,
        "published_accumulation_m_ice_per_yr": (
            PUBLISHED["accumulation_nh_m_per_yr"] * AREA_LAND_NORTH_OF_40N
            + PUBLISHED["accumulation_antarctica_m_per_yr"] * AREA_ANTARCTICA) / footprint,
    }
