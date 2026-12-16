import numpy as np
import pytest

import physics as ph
from simulator import _melt_step


# ---------------------------------------------------------------- moist physics
def test_saturation_vapor_pressure_reference_values():
    assert ph.saturation_vapor_pressure(273.15) == pytest.approx(611.2)
    assert ph.saturation_vapor_pressure(293.15) == pytest.approx(2339.0, rel=0.01)
    assert ph.saturation_vapor_pressure(303.15) == pytest.approx(4246.0, rel=0.01)
    assert ph.saturation_vapor_pressure(308.15) == pytest.approx(5628.0, rel=0.01)   # fit valid -35..35 degC


def test_clausius_clapeyron_slope():
    """d ln(e_s)/dT must match L_v / (R_v T^2) -- about 6.5 %/K at 288 K."""
    t, dt = 288.15, 0.01
    slope = (np.log(ph.saturation_vapor_pressure(t + dt)) - np.log(ph.saturation_vapor_pressure(t - dt))) / (2 * dt)
    assert slope == pytest.approx(ph.L_V / (ph.R_V * t ** 2), rel=0.05)
    assert 0.06 < slope < 0.07


def test_ice_saturation_below_water_and_continuous_at_freezing():
    t = np.array([233.15, 253.15, 268.15])
    assert np.all(ph.saturation_vapor_pressure(t, "ice") < ph.saturation_vapor_pressure(t, "water"))
    assert np.allclose(ph.saturation_vapor_pressure(t), ph.saturation_vapor_pressure(t, "ice"))
    lo, hi = ph.saturation_vapor_pressure(np.array([273.15 - 1e-6, 273.15 + 1e-6]))
    assert lo == pytest.approx(hi, rel=1e-5)
    with pytest.raises(ValueError):
        ph.saturation_vapor_pressure(280.0, phase="steam")


def test_specific_humidity_values():
    assert ph.saturation_specific_humidity(303.15) == pytest.approx(0.0265, rel=0.02)
    assert ph.saturation_specific_humidity(288.15) == pytest.approx(0.0106, rel=0.02)
    assert ph.specific_humidity(0.0) == 0.0


# ---------------------------------------------------------------- surface fluxes
def test_bulk_evaporation_magnitude_and_monotonicity():
    to_m_yr = ph.SECONDS_PER_YEAR / ph.RHO_WATER
    e18 = ph.bulk_evaporation(291.15, 290.15, 0.8) * to_m_yr
    e30 = ph.bulk_evaporation(303.15, 302.15, 0.8) * to_m_yr
    assert 0.8 < e18 < 1.3            # observed global ocean evaporation ~1.2 m/yr
    assert 1.8 < e30 < 2.6            # Clausius-Clapeyron roughly doubles it
    assert ph.bulk_latent_heat_flux(303.15, 302.15, 0.8) == pytest.approx(ph.L_V * e30 / to_m_yr)


def test_bulk_evaporation_never_negative():
    assert ph.bulk_evaporation(280.0, 300.0, 1.0) == 0.0


def test_sensible_heat_sign_and_scale():
    assert ph.bulk_sensible_heat_flux(291.15, 290.15) == pytest.approx(1.2 * 1004 * 1.2e-3 * 7.0)
    assert ph.bulk_sensible_heat_flux(290.0, 295.0) < 0


# ---------------------------------------------------------------- radiation
def test_emissivity_reference_feedback_and_clipping():
    assert ph.effective_emissivity(ph.Q_REF) == pytest.approx(0.61)
    q = ph.Q_REF * np.array([0.25, 0.5, 1.0, 2.0, 4.0])
    assert np.all(np.diff(ph.effective_emissivity(q)) < 0)      # more vapour -> more trapping
    assert ph.effective_emissivity(1e3) == 0.35
    assert ph.effective_emissivity(1e-12) == 0.95


def test_olr_matches_present_day_earth():
    assert ph.outgoing_longwave(288.15, ph.Q_REF) == pytest.approx(239.0, abs=4.0)


def test_water_vapour_feedback_strength():
    """Net dOLR/dT at fixed relative humidity should be ~1.5-2.5 W m-2 K-1 near 288 K."""
    def olr(t):
        return ph.outgoing_longwave(t, 0.8 * ph.saturation_specific_humidity(t, phase="water"))
    lam = (olr(289.15) - olr(287.15)) / 2.0
    planck = 4 * 0.61 * ph.SIGMA * 288.15 ** 3
    assert 1.0 < lam < planck


def test_olr_stays_stable_for_a_hot_ocean():
    """No runaway greenhouse inside the swept range (20-35 degC)."""
    t = ph.c_to_k(np.linspace(20, 36, 33))
    olr = ph.outgoing_longwave(t, 0.8 * ph.saturation_specific_humidity(t - 1.0, phase="water"))
    assert np.all(np.diff(olr) > 0)


def test_absorbed_shortwave_and_optical_depth():
    assert ph.absorbed_shortwave(340.0, 0.3) == pytest.approx(238.0)
    assert ph.absorbed_shortwave(340.0, 0.3, 0.25) == pytest.approx(178.5)
    assert ph.tau_from_dimming(0.25) == pytest.approx(0.2877, abs=1e-4)
    d = np.array([0.0, 0.1, 0.25, 0.5])
    assert np.allclose(ph.dimming_from_tau(ph.tau_from_dimming(d)), d)


def test_volcanic_profiles():
    t = np.array([0.0, 100.0, 499.0, 550.0, 1000.0])
    sustained = ph.volcanic_profile(t, "sustained", duration=500, decay=50)
    assert np.allclose(sustained[:3], 1.0)
    assert sustained[3] == pytest.approx(np.exp(-1.0))
    assert sustained[4] < 1e-4
    assert ph.volcanic_profile(50.0, "decay", decay=50) == pytest.approx(np.exp(-1.0))
    periodic = ph.volcanic_profile(np.array([0.0, 1.0, 10.0]), "periodic", interval=10, residence=1)
    assert np.allclose(periodic, [1.0, np.exp(-1.0), 1.0])
    assert np.all(ph.volcanic_profile(t, "constant") == 1.0)
    with pytest.raises(ValueError):
        ph.volcanic_profile(t, "sometimes")


# ---------------------------------------------------------------- phase, latent heat, ice
def test_snow_rain_threshold():
    assert np.array_equal(ph.is_snow(ph.c_to_k([-10.0, 0.0, 0.01, 15.0])), [True, True, False, False])


def test_latent_heating_includes_fusion_only_for_snow():
    one_m_per_year = ph.RHO_WATER / ph.SECONDS_PER_YEAR
    rain = ph.latent_heating(one_m_per_year, 278.15)
    snow = ph.latent_heating(one_m_per_year, 268.15)
    assert rain == pytest.approx(79.2, abs=0.3)          # 1 m/yr of rain releases ~79 W m-2
    assert snow / rain == pytest.approx((ph.L_V + ph.L_F) / ph.L_V)
    assert ph.L_S == pytest.approx(2.834e6)


def test_geometry_and_heat_capacity():
    assert ph.OCEAN_AREA * ph.OCEAN_DEPTH == pytest.approx(1.335e18, rel=0.01)
    assert ph.LAND_AREA / ph.EARTH_AREA == pytest.approx(0.30, abs=0.01)
    # cooling the whole ocean by 1 K releases ~5.5e24 J
    assert ph.ocean_heat_capacity(ph.OCEAN_DEPTH) * ph.OCEAN_AREA == pytest.approx(5.46e24, rel=0.01)


def test_sea_level_drop_conserves_water_mass():
    mass = 3000.0 * ph.RHO_ICE
    drop = ph.sea_level_drop(mass)
    assert drop * ph.RHO_SEAWATER * ph.OCEAN_AREA == pytest.approx(mass * ph.LAND_AREA)
    assert ph.ice_thickness(mass) == pytest.approx(3000.0)


def test_melt_coefficient():
    # 5 mm w.e. per day per kelvin needs ~19 W m-2 K-1
    assert ph.melt_energy_coefficient(5e-3) == pytest.approx(19.33, abs=0.05)


def test_melt_step_without_ice_is_forward_euler():
    t_new, q = _melt_step(np.array([280.0]), np.array([30.0]), np.array([0.0]), 1.5e7, 19.3, 4.3e5)
    assert q[0] == 0.0
    assert t_new[0] == pytest.approx(280.0 + 4.3e5 * 30.0 / 1.5e7)


def test_melt_step_conserves_energy_and_respects_available_ice():
    c, k, dt = 1.5e7, 19.3, 4.3e5
    t0, flux = np.array([274.0, 274.0]), np.array([60.0, 60.0])
    mass = np.array([1e4, 1.0])                    # plenty of ice / almost none
    t_new, q = _melt_step(t0, flux, mass, c, k, dt)
    assert np.allclose(c * (t_new - t0) / dt, flux - q)          # first law
    assert q[0] == pytest.approx(k * (t_new[0] - ph.T_FREEZE))   # degree-day law
    assert q[1] == pytest.approx(mass[1] * ph.L_F / dt)          # capped by the ice present
    assert t_new[0] < t_new[1]
