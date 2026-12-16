import numpy as np
import pytest

import physics as ph
import simulator as sim
import transect as tx


@pytest.fixture(scope="module")
def tr():
    from dataclasses import replace
    land_only = replace(ph.Params(), dim_over_ocean=False, volcanic_profile="sustained",
                        volcanic_duration=500.0, volcanic_decay=50.0)
    res = sim.run_comparison(30.0, 0.25, years=40, params=land_only)
    return tx.run_transect(res, 30.0, 0.25, params=land_only, latitudes=np.arange(0.0, 61.0, 10.0),
                           elevations=np.array([0.0, 850.0, 1700.0]))


# ---------------------------------------------------------------- insolation
def test_insolation_reference_values():
    t = (np.arange(730) + 0.5) / 730
    q = tx.daily_insolation(np.array([0.0, 40.0, 90.0]), t)
    assert q[:, 0].mean() == pytest.approx(417.0, abs=6.0)           # equator, annual mean
    assert q[:, 2].max() == pytest.approx(tx.SOLAR_CONSTANT * np.sin(np.radians(tx.OBLIQUITY_DEG)), rel=0.01)
    assert q[:, 2].min() == 0.0                                       # polar night
    assert q[:, 1].argmax() == pytest.approx(365, abs=3)              # mid-year = June solstice
    assert np.all(q >= 0.0)


def test_insolation_global_mean_is_a_quarter_of_the_solar_constant():
    lat = np.linspace(-89.5, 89.5, 180)
    q = tx.daily_insolation(lat, (np.arange(146) + 0.5) / 146).mean(axis=0)
    w = np.cos(np.radians(lat))
    assert (q * w).sum() / w.sum() == pytest.approx(tx.SOLAR_CONSTANT / 4.0, rel=0.01)


# ---------------------------------------------------------------- calibration / control
def test_ventilation_fit_reproduces_todays_seasons():
    k = tx.calibrate_ventilation()
    assert 4.0 < k < 11.0
    lats = np.array([30.0, 40.0, 50.0, 60.0])
    _, today, err = tx.calibrate_residual(lats, np.zeros(4), [k], ph.Params())
    assert err.max() < 1.0
    amplitude = 0.5 * (today["t_max"] - today["t_min"])[0]
    observed = np.array([tx.SEASONAL_AMPLITUDE_TODAY[x] for x in lats])
    assert np.allclose(amplitude, observed, rtol=0.2)


def test_control_growing_season_is_sensible(tr):
    today = tr["today"]["grow_days"][tr["i_k"]]                      # (lat, elev)
    assert np.all(today[:3] > 360)                                    # tropics: all year at every elevation
    assert np.all(np.diff(today[:, 0]) <= 0)                          # shorter toward the pole
    assert np.all(np.diff(today, axis=1) <= 0)                        # shorter with elevation
    assert 100 < today[5, 0] < 220                                    # 50 N lowlands: about five months
    assert np.mean(tr["calibration_error"][tr["i_k"]] < 1.0) > 0.9


# ---------------------------------------------------------------- response
def test_shapes_and_bounds(tr):
    assert tr["grow_days"].shape == (40, 3, 2, 7, 3)
    assert tr["grow_days"].min() >= 0.0 and tr["grow_days"].max() <= 365.25 + 1e-9
    assert np.all(tr["t_max"] >= tr["t_min"])


def test_dimming_shortens_the_season_in_mode_a(tr):
    ik = tr["i_k"]
    late = tx.epoch_mean(tr, "grow_days", 21, 40)[ik, 0]
    assert np.all(late <= tr["today"]["grow_days"][ik] + 1e-9)
    assert late[4, 0] < tr["today"]["grow_days"][ik][4, 0] - 60       # 40 N lowlands lose months
    cooling = tr["today"]["t_mean"][ik][0, 0] - tx.epoch_mean(tr, "t_mean", 21, 40)[ik, 0, 0, 0]
    assert 4.0 < cooling < 14.0                                       # equatorial lowlands stay well above 5 degC
    assert late[0, 0] > 360


def test_warm_sea_keeps_high_latitudes_growing_in_mode_b(tr):
    ik = tr["i_k"]
    early = tx.epoch_mean(tr, "grow_days", 5, 40)[ik]
    assert early[1, 6, 0] > 300 and early[0, 6, 0] == 0.0             # 60 N lowlands: B yes, A no
    t = tx.epoch_mean(tr, "t_mean", 5, 40)[ik]
    assert t[1, 5, 0] - t[0, 5, 0] > 10.0


def test_stronger_ventilation_means_less_cooling(tr):
    t = tx.epoch_mean(tr, "t_mean", 21, 40)[:, 0, 2, 0]               # Mode A, 20 N, sea level, by k
    assert np.all(np.diff(t) > 0)


def test_poleward_limit():
    lats = np.array([0.0, 10.0, 20.0, 30.0])
    assert tx.poleward_limit(np.array([365.0, 200.0, 95.0, 10.0]), lats) == 20.0
    assert np.isnan(tx.poleward_limit(np.array([10.0, 0.0, 0.0, 0.0]), lats))
    both = tx.poleward_limit(np.array([[365.0, 365.0], [100.0, 20.0], [0.0, 0.0], [0.0, 0.0]]), lats)
    assert np.array_equal(both, [10.0, 0.0])


def test_transect_latent_heat_switch():
    from dataclasses import replace
    land_only = replace(ph.Params(), dim_over_ocean=False, volcanic_profile="sustained",
                        volcanic_duration=500.0, volcanic_decay=50.0)
    res = sim.run_comparison(30.0, 0.25, years=20, params=land_only)
    kw = dict(params=land_only, latitudes=np.array([40.0, 50.0]), elevations=np.array([0.0, 850.0]), k_scales=(1.0,))
    on = tx.run_transect(res, 30.0, 0.25, **kw)
    off = tx.run_transect(res, 30.0, 0.25, latent_heat=False, **kw)
    assert np.allclose(on["t_mean"][:, 0, 0], off["t_mean"][:, 0, 0])            # Mode A never has it
    assert np.all(on["t_mean"][5:, 0, 1] > off["t_mean"][5:, 0, 1] + 1.0)        # Mode B is warmer with it
