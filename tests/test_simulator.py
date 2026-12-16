import numpy as np
import pytest

from dataclasses import replace

import physics as ph
import simulator as sim

LAND_ONLY = replace(ph.Params(), dim_over_ocean=False, volcanic_profile="sustained",
                    volcanic_duration=500.0, volcanic_decay=50.0)   # the original brief


@pytest.fixture(scope="module")
def control():
    return sim.run_control(years=60)


@pytest.fixture(scope="module")
def post_flood():
    return sim.run_comparison(30.0, 0.25, years=60, params=LAND_ONLY)


# ---------------------------------------------------------------- calibration / control
def test_control_reproduces_present_day(control):
    p = ph.Params()
    b = control["B"]
    assert b["t_ocean_mean"][-1] == pytest.approx(p.t_ocean_present_C, abs=0.2)
    assert b["t_land"][-1] == pytest.approx(p.t_land_present_C, abs=0.5)
    assert b["t_region"][-1] == pytest.approx(p.t_region_present_C, abs=0.5)
    assert b["precip_region"][-1] == pytest.approx(p.precip_region_present, rel=0.05)
    assert abs(b["toa"][-1]) < 0.2


def test_control_has_seasons_but_no_ice_sheet(control):
    b = control["B"]
    assert b["t_land_max"][-1] > 5.0 and b["t_land_min"][-1] < -15.0
    assert b["t_region_max"][-1] > 18.0 and b["t_region_min"][-1] < 0.0
    assert np.all(b["ice_thickness"] == 0.0)
    assert np.all(b["ice_region_min"] == 0.0)


def test_modes_agree_under_present_day_conditions(control):
    """With today's ocean there is no 'extra' heat to ignore, so A == B."""
    for name in ("t_land", "t_region", "snow", "rain"):
        assert np.allclose(control["A"][name][-10:], control["B"][name][-10:], atol=0.05)
    assert abs(control["A"]["leak_land"][-1]) < 0.5


def test_calibration_is_physically_sensible():
    cal = sim.calibrate()
    assert 0.2 < cal.ocean_albedo < 0.35
    assert cal.exchange > 0 and cal.region_exchange_marine > 0 and cal.region_exchange_north > 0


# ---------------------------------------------------------------- conservation of energy
def test_mode_b_conserves_energy(post_flood):
    assert abs(post_flood["B"]["energy_residual"]).max() < 1e-6


def test_mode_b_conserves_energy_with_stratified_ocean():
    out = sim.run_comparison(30.0, 0.25, years=20, well_mixed=False)
    assert abs(out["B"]["energy_residual"]).max() < 1e-6


def test_mode_a_violates_energy_conservation(post_flood):
    a = post_flood["A"]
    assert a["leak_land"][:20].mean() > 30.0          # W per m2 of continent
    assert a["energy_residual"][19] < -5.0            # W per m2 of Earth simply vanish
    assert np.all(post_flood["B"]["leak_land"] == 0.0)


# ---------------------------------------------------------------- mode behaviour
def test_coupling_warms_the_continent_and_makes_rain(post_flood):
    a, b = post_flood["A"], post_flood["B"]
    assert b["t_land"][4] - a["t_land"][4] > 10.0
    assert b["t_region"][4] - a["t_region"][4] > 10.0
    assert a["rain"][:20].sum() == 0.0
    assert b["rain"][:20].sum() > 0.3 * (b["rain"][:20].sum() + b["snow"][:20].sum())
    assert a["ice_thickness"][-1] > 10.0 and b["ice_thickness"][-1] == 0.0


def test_mode_a_land_is_blind_to_the_ocean():
    out = sim.integrate(np.array([20.0, 35.0]), 0.25, False, years=20)
    assert np.allclose(out["t_land"][-1, 0], out["t_land"][-1, 1])
    assert out["snow"][-1, 1] > 1.5 * out["snow"][-1, 0]      # but it still takes the moisture


def test_warm_ocean_cools_monotonically(post_flood):
    for mode in "AB":
        assert np.all(np.diff(post_flood[mode]["t_ocean_mean"]) < 0)


def test_no_dimming_no_ice_when_coupled():
    out = sim.integrate(30.0, 0.0, True, years=100)
    assert out["ice_thickness"].max() == 0.0


def test_stratified_surface_cools_faster_but_keeps_deep_heat():
    mixed = sim.integrate(30.0, 0.25, True, years=30, well_mixed=True)
    strat = sim.integrate(30.0, 0.25, True, years=30, well_mixed=False)
    assert strat["t_ocean_surface"][-1, 0] < mixed["t_ocean_surface"][-1, 0] - 2.0
    assert strat["t_ocean_mean"][-1, 0] > mixed["t_ocean_mean"][-1, 0]


# ---------------------------------------------------------------- bookkeeping / numerics
def test_ice_and_sea_level_are_consistent(post_flood):
    a = post_flood["A"]
    assert np.all(a["ice_thickness"] >= 0.0)
    assert np.allclose(a["sea_level_drop"], ph.sea_level_drop(a["ice_thickness"] * ph.RHO_ICE))
    # accumulated snowfall bounds the ice (m w.e. -> m ice)
    assert a["ice_thickness"][-1] <= a["snow"].sum() * ph.RHO_WATER / ph.RHO_ICE + 1e-9


def test_timestep_convergence():
    coarse = sim.integrate(30.0, 0.25, np.array([False, True]), years=30, steps_per_year=73, params=LAND_ONLY)
    fine = sim.integrate(30.0, 0.25, np.array([False, True]), years=30, steps_per_year=146, params=LAND_ONLY)
    assert np.allclose(coarse["ice_thickness"][-1], fine["ice_thickness"][-1], rtol=0.03, atol=0.5)
    assert np.allclose(coarse["t_land"][-1], fine["t_land"][-1], atol=0.5)
    assert np.allclose(coarse["t_ocean_mean"][-1], fine["t_ocean_mean"][-1], atol=0.05)


def test_sweep_shapes_and_summary():
    sw = sim.run_sweep([20.0, 30.0], [0.0, 0.25, 0.5], years=20)
    assert sw["ice_500"].shape == (2, 2, 3)
    assert np.all(sw["ice_peak"] >= sw["ice_500"] - 1e-9)
    s = sim.summarize(sim.run_comparison(30.0, 0.25, years=20)["A"])
    assert s["year_3000m"] is None and s["ice_onset_year"] is not None
    assert set(s["t_region"]) == {10}


# ---------------------------------------------------------------- worldwide aerosol and sea ice
def test_aerosol_is_worldwide_by_default_and_cools_the_ocean_faster():
    assert ph.Params().dim_over_ocean is True
    assert ph.Params().volcanic_profile == "decay" and ph.Params().volcanic_decay == 200.0
    world = sim.integrate(30.0, 0.25, True, years=40)
    land = sim.integrate(30.0, 0.25, True, years=40, params=replace(ph.Params(), dim_over_ocean=False))
    assert world["t_ocean_mean"][-1, 0] < land["t_ocean_mean"][-1, 0] - 2.0
    assert world["sw_ocean"][0, 0] == pytest.approx((1.0 - world["dimming"][0, 0]) * land["sw_ocean"][0, 0], rel=1e-6)
    assert world["dimming"][0, 0] > world["dimming"][-1, 0] > 0.19          # the layer fades from year 0
    assert np.all(land["sea_ice"] == 0.0)


def test_ocean_freezes_at_minus_1p8_and_grows_sea_ice():
    out = sim.integrate(2.0, 0.5, True, years=40)
    t, ice = out["t_ocean_surface"][:, 0], out["sea_ice"][:, 0]
    assert t.min() == pytest.approx(ph.T_FREEZE_SEA - ph.T_FREEZE, abs=1e-6)     # never colder than -1.8 degC
    assert ice[0] == 0.0 and ice[-1] > 5.0                                        # metres of sea ice
    assert np.all(np.diff(ice[ice > 0]) > 0)
    assert out["sea_ice_cover"][-1, 0] == pytest.approx(1.0)
    assert out["t_sea_surface_effective"][-1, 0] < -30.0                          # the ice surface is far colder
    assert out["evap"][-1, 0] == 0.0 and out["snow"][-1, 0] == 0.0                # a capped sea feeds no snow
    assert abs(out["energy_residual"][:, 0]).max() < 1e-6                         # still conserves energy
    assert sim.summarize(sim._member(out, 0))["ocean_freeze_year"] is not None


def test_sea_ice_thickens_more_slowly_as_it_insulates():
    ice = sim.integrate(2.0, 0.5, True, years=60)["sea_ice"][:, 0]
    growth = np.diff(ice[ice > 1.0])
    assert growth[-1] < 0.6 * growth[0]


# ---------------------------------------------------------------- latent-heat switch
@pytest.fixture(scope="module")
def latent_cases():
    return sim.run_latent_heat_cases(30.0, 0.25, years=40, params=LAND_ONLY)


def test_latent_heat_switch_warms_the_continent(latent_cases):
    a, a_lat, b_no, b = (latent_cases[label] for label, _, _ in sim.LATENT_CASES)
    assert a_lat["t_land"][9] - a["t_land"][9] > 5.0          # latent heat alone
    assert b["t_land"][9] - b_no["t_land"][9] > 5.0           # latent heat on top of warm-air advection
    assert b_no["t_land"][9] > a["t_land"][9]                 # advection and greenhouse alone
    assert b["rain"][:20].sum() > b_no["rain"][:20].sum()


def test_only_the_fully_coupled_case_conserves_energy(latent_cases):
    resid = {label: abs(latent_cases[label]["energy_residual"]).max() for label, _, _ in sim.LATENT_CASES}
    assert resid["B: everything delivered"] < 1e-6
    for label in ("A: nothing delivered", "A + latent heat", "B without latent heat"):
        assert resid[label] > 1.0
    assert np.all(latent_cases["B: everything delivered"]["leak_land"] == 0.0)
    assert latent_cases["B without latent heat"]["leak_land"][:20].mean() > 10.0


def test_latent_heat_defaults_follow_the_mode(latent_cases):
    default = sim.run_comparison(30.0, 0.25, years=40, params=LAND_ONLY)
    assert np.allclose(default["A"]["t_land"], latent_cases["A: nothing delivered"]["t_land"])
    assert np.allclose(default["B"]["t_land"], latent_cases["B: everything delivered"]["t_land"])
    off = sim.run_comparison(30.0, 0.25, years=40, params=LAND_ONLY, latent_heat=False)
    assert np.allclose(off["B"]["t_land"], latent_cases["B without latent heat"]["t_land"])
