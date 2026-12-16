import numpy as np
import pytest

import greenland_summit as gs


@pytest.fixture(scope="module")
def tr():
    return gs.run(years=60)[1]


def _fake(snow_min):
    ice = np.asarray(snow_min, float)[:, None, None, None, None] * np.ones((1, 1, 2, 1, 1))
    return {"i_k": 0, "elevations": np.array([0.0]), "snow_min": ice, "t_max": ice * 0.0, "t_mean": ice * 0.0}


def test_kept_from_is_the_year_after_the_last_bare_summer():
    assert gs.site_rows(_fake([1, 1, 1]))[0]["kept_from"] == 1
    assert gs.site_rows(_fake([0, 0, 1, 2]))[0]["kept_from"] == 3
    assert gs.site_rows(_fake([0, 1, 0, 1]))[0]["kept_from"] == 4
    assert gs.site_rows(_fake([1, 0, 0]))[0]["kept_from"] is None


def test_mode_b_snow_starts_high_and_late_at_sea_level(tr):
    sea, mid, top = gs.site_rows(tr, "B")
    assert sea["ice"][:10].max() == 0.0                  # the warm sea keeps the coast bare at first
    assert top["kept_from"] is not None and top["kept_from"] < 30
    assert mid["kept_from"] is not None and top["kept_from"] < mid["kept_from"] < 60
    assert np.all(np.diff(top["ice"][top["kept_from"] - 1:]) >= -1e-9)   # no summer melt once it has started


def test_mode_a_keeps_snow_from_the_first_year(tr):
    for row in gs.site_rows(tr, "A"):
        assert row["kept_from"] == 1


def test_table_has_a_row_per_height(tr):
    text = gs.table(gs.site_rows(tr, "B"), 60)
    assert text.count("\n") == 1 + len(gs.ELEVATIONS)
    assert "Ice at year 100" not in text                  # only years inside the run are shown
