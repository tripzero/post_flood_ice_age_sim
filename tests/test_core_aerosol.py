from dataclasses import replace

import numpy as np
import pytest

import core_aerosol as ca
import physics as ph
import simulator as sim


def test_the_gisp2_ion_file_reads_whole():
    top, bot, na, so4 = ca.read_ions()
    assert top.size == 12188
    assert top.min() == pytest.approx(2.59) and bot.max() == pytest.approx(3040.32)
    assert np.all(bot > top) and np.all(so4 > 0)
    age = ca.read_ages()
    dated = np.isfinite(age)
    assert top[dated].max() == pytest.approx(2808.0, abs=0.5)          # folded ice below has no age


def test_year_slices_tile_the_core():
    shallow, deep = ca.year_slices(1000, fraction=0.8, years=700, flood_age=4350)
    assert deep[0] == pytest.approx(ca.BEDROCK_M)                       # year 1 starts at bedrock
    assert shallow[699] == pytest.approx(0.2 * ca.BEDROCK_M)             # year 700 ends at 80 %
    assert np.allclose(shallow[:-1], deep[1:])                          # no gaps, no overlaps
    assert np.allclose(deep[:700] - shallow[:700], 0.8 * ca.BEDROCK_M / 700)
    assert np.allclose(deep[700:] - shallow[700:], 0.2 * ca.BEDROCK_M / 3650)


def test_the_conversion_chain():
    s = ca.yearly(800)
    per_ppb = (s["bottom_m"] - s["top_m"]) * ca.RHO_ICE * 1e-9 * 1e6     # kg/km2 per ppb
    assert np.allclose(s["deposition"], s["sulfate_ppb"] * per_ppb)
    assert per_ppb[0] == pytest.approx(3.20, abs=0.01)                  # 3.49 m of ice a year
    assert np.allclose(s["loading_tg"], 2.0 * s["deposition"])          # 2e9 km2: 1 kg/km2 -> 2 Tg
    assert np.allclose(s["tau"], s["loading_tg"] / 150.0)
    assert np.allclose(s["cut"], np.clip(20.0 * s["tau"] / 240.0, 0, 0.95))


def test_options_order_as_expected():
    total, nss, volc = (ca.yearly(700, sulfate=k)["cut"] for k in ca.SULFATE_KINDS)
    assert np.all(nss <= total + 1e-12) and np.all(volc <= nss + 1e-12)
    crowley = ca.yearly(700, large="crowley")["cut"]
    assert np.all(crowley <= nss + 1e-12) and crowley.mean() < 0.5 * nss.mean()
    with pytest.raises(ValueError):
        ca.yearly(10, sulfate="dust")


def test_core_profile_drives_the_box_model():
    p = replace(ph.Params(), volcanic_profile="core")
    cut = ca.yearly(30)["cut"]
    assert np.allclose(ph.aerosol_shape(np.arange(30) + 0.5, p), cut)
    res = sim.run_comparison(30.0, 0.25, years=30, params=p)           # any nonzero dimming means "core on"
    assert np.allclose(res["B"]["dimming"], cut, atol=1e-9)
