import numpy as np
import pytest

import landarea as la
import physics as ph
import simulator as sim


@pytest.fixture(scope="module")
def hyp():
    return la.load_hypsometry()


def test_hypsometry_matches_the_real_earth(hyp):
    assert la.land_area(hyp) == pytest.approx(149e6, rel=0.02)              # land above today's sea level
    assert la.land_area(hyp, 0.0, 1700.0) == pytest.approx(129e6, rel=0.03)
    shelf = la.land_area(hyp, -200.0) - la.land_area(hyp, 0.0)              # continental shelves, ~25-28 million km2
    assert 20e6 < shelf < 30e6
    assert np.all(hyp["area"] >= 0.0)


def test_higher_sea_means_less_land(hyp):
    levels = [-120.0, -60.0, 0.0, 30.0, 65.0]
    areas = [la.land_area(hyp, s) for s in levels]
    assert areas == sorted(areas, reverse=True)
    assert 10e6 < areas[2] - areas[4] < 20e6                                 # land lost to a 65 m rise


def test_growable_area_extremes(hyp):
    lats, elevs = np.arange(0.0, 71.0, 10.0), np.array([0.0, 1000.0, 2000.0])
    always = np.full((lats.size, elevs.size), 365.0)
    never = np.zeros_like(always)
    assert la.growable_area(never, lats, elevs, hyp) == 0.0
    full = la.growable_area(always, lats, elevs, hyp, cap=1700.0)
    assert full < la.land_area(hyp, 0.0, 1700.0)                             # land poleward of 70 deg is not counted
    assert full == pytest.approx(la.land_area(hyp, 0.0, 1700.0), rel=0.08)
    assert la.growable_area(always, lats, elevs, hyp, sea_level=65.0) < full


def test_cap_and_latitude_limits(hyp):
    lats, elevs = np.arange(0.0, 71.0, 10.0), np.array([0.0, 1000.0, 2000.0])
    tropics_only = np.where(lats[:, None] <= 20.0, 365.0, 0.0) * np.ones((1, 3))
    area = la.growable_area(tropics_only, lats, elevs, hyp)
    assert 0.0 < area < 0.5 * la.land_area(hyp, 0.0, 1700.0)
    assert la.growable_area(tropics_only, lats, elevs, hyp, cap=500.0) < area


def test_sea_level_effect_adds_up(hyp):
    lats, elevs = np.arange(0.0, 71.0, 10.0), np.array([0.0, 500.0, 1000.0, 2000.0])
    days = np.clip(400.0 - 5.0 * lats[:, None] - 0.15 * elevs[None, :], 0.0, 365.0)   # colder poleward and uphill
    for level in (65.0, -60.0):
        e = la.sea_level_effect(days, lats, elevs, hyp, level)
        assert e["shifted"] - e["today_datum"] == pytest.approx(e["coastline"] + e["thermal"])
        assert np.sign(e["coastline"]) == -np.sign(level)                    # high sea floods land, low sea exposes it
        assert np.sign(e["thermal"]) in (0.0, np.sign(level))                # lower above the sea = warmer
        assert abs(e["thermal"]) < abs(e["coastline"])


def test_sea_level_bookkeeping_in_the_simulator():
    res = sim.run_comparison(30.0, 0.25, years=40)
    for m in "AB":
        s = res[m]["sea_level_vs_today"]
        assert s[0] == pytest.approx(ph.ICE_TODAY_SEA_LEVEL, abs=1.0)        # ice-free start: 65 m above today
        assert np.allclose(s, ph.ICE_TODAY_SEA_LEVEL - res[m]["sea_level_drop"])
    assert res["A"]["sea_level_vs_today"][-1] < res["B"]["sea_level_vs_today"][-1]


def test_spans():
    years = np.arange(1, 9)
    assert la.spans([0, 1, 1, 0, 0, 1, 1, 1], years) == [(2, 3), (6, 8)]
    assert la.spans([0] * 8, years) == []
    assert la.spans([1] * 8, years) == [(1, 8)]


def test_site_timeline_for_a_low_coastal_place():
    import transect as tx
    from dataclasses import replace
    land_only = replace(ph.Params(), dim_over_ocean=False, volcanic_profile="sustained",
                        volcanic_duration=500.0, volcanic_decay=50.0)
    res = sim.run_comparison(30.0, 0.25, years=120, params=land_only)
    tr = tx.run_transect(res, 30.0, 0.25, params=land_only, latitudes=np.arange(0.0, 61.0, 10.0),
                         elevations=np.array([0.0, 850.0, 1700.0]))
    a = la.site_timeline(res["A"], tr, 0, 32.5, 32.0)
    b = la.site_timeline(res["B"], tr, 1, 32.5, 32.0)
    assert not a["dry"][0] and not b["dry"][0]                 # year 1: the sea stands 65 m above today's
    assert a["dry"][-1] and not b["dry"][-1]                   # Mode A's ice lowers the sea first
    first = la.spans(a["dry"], a["year"])[0][0]
    assert 60 < first < 120
    assert np.array_equal(a["farmable"], a["dry"] & (a["grow_days"] >= tx.VIABLE_DAYS))
    high = la.site_timeline(res["A"], tr, 0, 39.7, 1700.0)     # the Ararat plateau is never under water
    assert high["dry"].all()
    assert 300 < a["today"]["grow_days"] <= 365.25
