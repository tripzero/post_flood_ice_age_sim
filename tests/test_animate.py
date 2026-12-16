import numpy as np

import animate


def test_classify_sea_land_flooding_and_cap():
    lats = np.array([0.0, 35.0, 70.0])
    elevs = np.array([0.0, 500.0, 1000.0, 1500.0, 2000.0])
    days = np.array([[365.0] * 5, [200.0, 100.0, 50.0, 0.0, 0.0], [0.0] * 5])     # (lat, elev)
    lat = np.array([-80.0, 0.0, 35.0, 60.0])
    z = np.array([[-50.0, 10.0, 40.0, 900.0, 1800.0]] * 4, dtype=np.float32)

    cls = animate.classify(z, lat, days, lats, elevs, sea_level=20.0, cap=1700.0)
    assert np.all(cls[:, 0] == animate.SEA)                    # below the sea today and then
    assert np.all(cls[:, 1] == animate.FLOODED)                # land today, 10 m, sea at +20 m
    assert np.all(cls[:, 4] == animate.UNASSESSED)             # above the elevation cap
    assert np.all(cls[0, 2:] == animate.UNASSESSED)            # poleward of the last transect latitude
    assert cls[1, 2] == animate.NONE + 4                       # equator lowland: 270-365 days
    assert cls[2, 2] == animate.NONE + 3                       # 35 N, 20 m above the sea: ~196 days
    assert cls[2, 3] == animate.NONE + 1                       # 35 N, 880 m above the sea: ~62 days
    assert cls[3, 2] == animate.NONE + 1                       # 60 N: interpolated toward the 70 N row, ~56 days

    low = animate.classify(z, lat, days, lats, elevs, sea_level=-60.0, cap=1700.0)
    assert low[1, 0] == animate.NONE + 4                       # exposed shelf becomes land
    assert low[1, 1] != animate.FLOODED


def test_coastline_marks_land_cells_beside_sea():
    z = np.array([[-5.0, -5.0, 3.0, 8.0], [-5.0, 2.0, 3.0, 8.0]])
    edge = animate.coastline(z)
    assert edge[0, 2] and edge[1, 1]
    assert not edge[0, 0] and not edge[0, 3]


def test_relief_grid_is_the_native_10_arc_minute_grid():
    lat, lon, z = animate.load_relief()
    assert z.shape == (1080, 2160) == (lat.size, lon.size)
    assert np.allclose(np.diff(lat), 1 / 6, atol=1e-4) and np.allclose(np.diff(lon), 1 / 6, atol=1e-4)
    assert 0.25 < (z > 0).mean() < 0.40                         # share of nodes on land (unweighted)
    assert (animate.WIDTH - 2160) % 2 == 0 and animate.HEIGHT > 1080
