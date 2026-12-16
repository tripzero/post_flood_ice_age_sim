import numpy as np
import pytest

import oard
import physics as ph
import simulator as sim


def test_table_a1_4_is_reproduced_from_oards_own_inputs():
    for case, rows in oard.reproduce_table().items():
        for published, recomputed in rows:
            assert recomputed == pytest.approx(published, rel=0.015), case


def test_best_estimate_and_cooler_starts():
    assert oard.time_to_glacial_maximum() == pytest.approx(492, rel=0.01)
    # 25 and 20 degC starts scale the ocean heat by 15/20 and 10/20 (book: about 370 and 245 years)
    assert oard.time_to_glacial_maximum(heat=0.75 * oard.OCEAN_HEAT_LOSS) == pytest.approx(370, rel=0.02)
    assert oard.time_to_glacial_maximum(heat=0.50 * oard.OCEAN_HEAT_LOSS) == pytest.approx(245, rel=0.02)


def test_more_dimming_is_faster_and_more_transport_is_slower():
    times = [oard.time_to_glacial_maximum(r, "best") for r in oard.REDUCTIONS]
    assert times == sorted(times, reverse=True)
    by_case = [oard.time_to_glacial_maximum(0.25, c) for c in ("zero", "best", "present", "maximum")]
    assert by_case == sorted(by_case)
    with pytest.raises(ValueError):
        oard.transport("lots", 0.25)


def test_oards_ocean_heat_matches_this_models_ocean():
    """3.0e25 cal for 20 K agrees with our ocean heat capacity to within ~15 %."""
    ours = 20.0 * ph.ocean_heat_capacity(ph.OCEAN_DEPTH) * ph.OCEAN_AREA
    assert oard.OCEAN_HEAT_LOSS * oard.CAL == pytest.approx(ours, rel=0.15)
    assert oard.implied_fluxes()["ocean_loss_W_m2_ocean"] == pytest.approx(22.5, abs=0.5)


def test_comparison_with_a_model_run():
    res = sim.run_comparison(30.0, 0.25, years=40)
    a, b = oard.compare_with_model(res["A"]), oard.compare_with_model(res["B"])
    assert a["published_depth_on_footprint_m"] == pytest.approx(813, abs=2)
    assert a["volume_ratio"] > b["volume_ratio"] >= 0.0
    assert a["year_ocean_reaches_10C"] is None
    assert a["depth_on_oard_footprint_m"] == pytest.approx(
        res["A"]["ice_thickness"][-1] * ph.LAND_AREA / (oard.AREA_LAND_NORTH_OF_40N + oard.AREA_ANTARCTICA))
