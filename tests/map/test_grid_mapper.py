"""Unit Tests for Py-ART's map/grid_mapper.py module."""

import numpy as np
import pytest
from numpy.testing import assert_almost_equal

import pyart

EXPECTED_CENTER_SLICE = [40, 30, 20, 10, 0, 0, 10, 20, 30, 40]

COMMON_MAP_TO_GRID_ARGS = {
    "grid_shape": (3, 9, 10),
    "grid_limits": ((-400.0, 400.0), (-900.0, 900.0), (-900, 900)),
    "fields": None,
    "gridding_algo": "map_to_grid",
    "roi_func": lambda z, y, x: 30,
}


def test_map_to_grid_filter():
    # simulate a radar with bad gates which reports huge reflectivities
    radar = pyart.testing.make_target_radar()
    radar.fields["reflectivity"]["data"][0:100, 25] = 99999.0

    # without filtering bad gates leaks through
    gatefilter = pyart.filters.GateFilter(radar)
    grids = pyart.map.map_to_grid(
        (radar,), gatefilters=(gatefilter,), **COMMON_MAP_TO_GRID_ARGS
    )
    assert grids["reflectivity"].max() > 41.0

    # with filtering bad gates is supressed
    gatefilter = pyart.filters.GateFilter(radar)
    gatefilter.exclude_above("reflectivity", 41.0)
    grids = pyart.map.map_to_grid(
        (radar,), gatefilters=(gatefilter,), **COMMON_MAP_TO_GRID_ARGS
    )
    assert grids["reflectivity"].max() < 41.0


def test_map_to_grid_non_tuple():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(radar, **COMMON_MAP_TO_GRID_ARGS)
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_default():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid((radar,), **COMMON_MAP_TO_GRID_ARGS)
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_cressman():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar,),
        (3, 9, 10),
        ((-400.0, 400.0), (-900.0, 900.0), (-900, 900)),
        roi_func="constant",
        constant_roi=30.0,
        weighting_function="CRESSMAN",
    )
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_constant_roi():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar,),
        (3, 9, 10),
        ((-400.0, 400.0), (-900.0, 900.0), (-900, 900)),
        roi_func="constant",
        constant_roi=30.0,
    )
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_dist_roi():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar,),
        (3, 9, 10),
        ((-400.0, 400.0), (-900.0, 900.0), (-900, 900)),
        roi_func="dist",
        z_factor=0,
        xy_factor=0,
        min_radius=30.0,
    )
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_dist_beam_roi():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar,),
        grid_shape=(3, 9, 10),
        grid_limits=((-400.0, 400.0), (-900.0, 900.0), (-900, 900)),
        fields=["reflectivity"],
        min_radius=30,
        bsp=0.0,
        h_factor=(0.0, 1.0, 1.0),
    )
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_default_two_radars():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid((radar, radar), **COMMON_MAP_TO_GRID_ARGS)
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_masked_refl_field():
    radar = pyart.testing.make_target_radar()

    # mask the last gate of the first ray
    fdata = radar.fields["reflectivity"]["data"]
    fdata = np.ma.masked_invalid(fdata)
    fdata.mask = False
    fdata.mask[0, -1] = [True]
    radar.fields["reflectivity"]["data"] = fdata

    grids = pyart.map.map_to_grid((radar,), **COMMON_MAP_TO_GRID_ARGS)
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_barnes_filter_masked():
    radar = pyart.testing.make_target_radar()

    # mask and replace with non-sense values a region of radar volume
    fdata = radar.fields["reflectivity"]["data"]
    fdata = np.ma.array(fdata)
    fdata[100:120, 20:40] = -9999.0
    fdata[100:120, 20:40] = np.ma.masked
    radar.fields["reflectivity"]["data"] = fdata

    # check that non-sense values are masked
    assert radar.fields["reflectivity"]["data"].min() > -1.0

    grids = pyart.map.map_to_grid(
        (radar,), weighting_function="Barnes", **COMMON_MAP_TO_GRID_ARGS
    )

    # check that no masked values were included in the interpolation
    assert grids["reflectivity"].min() > -1.0


def test_map_to_grid_no_copy():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar,), copy_field_data=False, **COMMON_MAP_TO_GRID_ARGS
    )
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_no_copy_two_radars():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar, radar), copy_field_data=False, **COMMON_MAP_TO_GRID_ARGS
    )
    center_slice = grids["reflectivity"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)


def test_map_to_grid_tiny_grid():
    radar = pyart.testing.make_target_radar()
    grids = pyart.map.map_to_grid(
        (radar,),
        grid_shape=(1, 1, 1),
        grid_limits=((0.0, 300.0), (-800.0, 800.0), (-800, 800)),
        fields=["reflectivity"],
    )
    assert grids["reflectivity"].shape == (1, 1, 1)
    assert abs(np.round(grids["reflectivity"][0]) - 40.0) < 5.0


def test_map_to_grid_errors():
    pytest.raises(
        ValueError,
        pyart.map.map_to_grid,
        (None,),
        (1, 1, 1),
        ((-1, 1), (-1, 1), (-1, 1)),
        weighting_function="foo",
    )
    pytest.raises(
        ValueError,
        pyart.map.map_to_grid,
        (None,),
        (1, 1, 1),
        ((-1, 1), (-1, 1), (-1, 1)),
        algorithm="foo",
    )
    radar = pyart.testing.make_target_radar()
    pytest.raises(
        ValueError,
        pyart.map.map_to_grid,
        (radar,),
        (1, 1, 1),
        ((-1, 1), (-1, 1), (-1, 1)),
        roi_func="foo",
    )


def test_grid_from_radars_dims():
    radar = pyart.testing.make_target_radar()
    radar.latitude["data"] = np.append(radar.latitude["data"], 0)
    grids = pyart.map.grid_from_radars(radar, **COMMON_MAP_TO_GRID_ARGS)
    origin_latitude = grids.origin_latitude["data"]
    assert_almost_equal(origin_latitude, radar.latitude["data"][:1])


def test_grid_from_radars_errors():
    pytest.raises(
        ValueError,
        pyart.map.grid_from_radars,
        (None,),
        (1, 1, 1),
        ((-1, 1), (-1, 1), (-1, 1)),
        gridding_algo="foo",
    )


def test_grid_from_radars():
    radar = pyart.testing.make_target_radar()
    grid = pyart.map.grid_from_radars((radar,), **COMMON_MAP_TO_GRID_ARGS)

    # check field data
    center_slice = grid.fields["reflectivity"]["data"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)

    # check other Grid object attributes
    assert "ROI" in grid.fields
    assert np.all(grid.fields["ROI"]["data"] == 30.0)
    assert_almost_equal(grid.x["data"], np.linspace(-900, 900, 10))
    assert_almost_equal(grid.y["data"], np.linspace(-900, 900, 9))
    assert_almost_equal(grid.z["data"], np.linspace(-400, 400, 3))

    # check that grid.radar_ attributes set correctly
    assert isinstance(grid.radar_latitude, dict)
    assert_almost_equal(grid.radar_latitude["data"][0], 36.5)

    assert isinstance(grid.radar_longitude, dict)
    assert_almost_equal(grid.radar_longitude["data"][0], -97.5)

    assert isinstance(grid.radar_altitude, dict)
    assert_almost_equal(grid.radar_altitude["data"][0], 200)

    assert isinstance(grid.radar_time, dict)
    assert_almost_equal(grid.radar_time["data"][0], 0.0)
    assert grid.radar_time["units"] == radar.time["units"]

    assert isinstance(grid.radar_name, dict)
    assert grid.radar_name["data"][0] == "fake_radar"

    assert grid.nradar == 1


def test_unify_times_for_radars():
    radar1 = pyart.testing.make_target_radar()
    radar2 = pyart.testing.make_target_radar()
    radar2.time["units"] = "seconds since 1989-01-01T00:00:02Z"
    radars = (radar1, radar2)
    times, units = pyart.map.grid_mapper._unify_times_for_radars(radars)
    assert_almost_equal(times[0], 0)
    assert_almost_equal(times[1], 1)
    assert units == "seconds since 1989-01-01T00:00:01Z"


def test_grid_from_radars_non_tuple():
    radar = pyart.testing.make_target_radar()
    grid = pyart.map.grid_from_radars(radar, **COMMON_MAP_TO_GRID_ARGS)

    # check field data
    center_slice = grid.fields["reflectivity"]["data"][1, 4, :]
    assert_almost_equal(center_slice, EXPECTED_CENTER_SLICE)

    # check other Grid object attributes
    assert "ROI" in grid.fields
    assert np.all(grid.fields["ROI"]["data"] == 30.0)
    assert_almost_equal(grid.x["data"], np.linspace(-900, 900, 10))
    assert_almost_equal(grid.y["data"], np.linspace(-900, 900, 9))
    assert_almost_equal(grid.z["data"], np.linspace(-400, 400, 3))


def test_grid_from_radars_grid_origin():
    radar = pyart.testing.make_target_radar()
    radar.metadata.pop("instrument_name")
    grid = pyart.map.grid_from_radars(
        (radar,),
        grid_origin=(36.4, -97.6),
        grid_origin_alt=200,
        **COMMON_MAP_TO_GRID_ARGS,
    )
    assert_almost_equal(grid.origin_latitude["data"][0], 36.4, 1)
    assert_almost_equal(grid.origin_longitude["data"], -97.6, 1)


def test_example_roi_funcs():
    assert pyart.map.example_roi_func_constant(0, 0, 0) == 500.0
    assert pyart.map.example_roi_func_dist(0, 0, 0) == 500.0
    assert pyart.map.example_roi_func_dist_beam(0, 0, 0) == 500.0


def test_grid_ppi_sweeps():
    radar1 = pyart.testing.make_target_radar()
    radar = pyart.util.join_radar(radar1, radar1)  # 2 sweeps in total
    radar_ds = pyart.map.grid_ppi_sweeps(radar)

    # Check elevation dim has size of 2 reflecting number of sweeps
    assert radar_ds["elevation"].size == 2

    # Check gridded values at max range close to 40 dBZ
    assert (
        np.abs(radar_ds["reflectivity"].isel({"elevation": 0, "y": -1}).sel(x=0) - 40.0)
        < 5.0
    )


def test_grid_rhi_sweeps():
    radar1 = pyart.testing.make_target_rhi_radar()
    radar = pyart.util.join_radar(radar1, radar1)
    radar = pyart.util.join_radar(radar, radar)  # 4 sweeps in total
    radar_ds = pyart.map.grid_rhi_sweeps(radar)

    # Check azimuth dim has size of 4 reflecting number of sweeps
    assert radar_ds["azimuth"].size == 4

    # Check gridded values at max range close to 40 dBZ
    assert (
        np.abs(radar_ds["reflectivity"].isel({"azimuth": 0, "y": -1, "z": 0}) - 40.0)
        < 5.0
    )


# latitude, longitude, altitude sizes where a chained "== 1 & len(...) == 1"
# check is True but the radar does not have a single location
@pytest.mark.parametrize(
    "sizes, grid_origin",
    [
        ((1, 3, 1), None),  # grid origin check
        ((1, 1, 3), None),  # offset check, altitude
        ((1, 3, 1), (36.5, -97.5)),  # offset check, longitude
    ],
)
def test_map_to_grid_mismatched_location_sizes(sizes, grid_origin):
    reference = pyart.testing.make_target_radar()
    radar = pyart.testing.make_target_radar()
    for attr, size in zip(("latitude", "longitude", "altitude"), sizes):
        location = getattr(radar, attr)
        location["data"] = np.full(size, location["data"][0])

    expected = pyart.map.map_to_grid(
        (reference,), grid_origin=grid_origin, **COMMON_MAP_TO_GRID_ARGS
    )
    grids = pyart.map.map_to_grid(
        (radar,), grid_origin=grid_origin, **COMMON_MAP_TO_GRID_ARGS
    )
    assert_almost_equal(grids["reflectivity"], expected["reflectivity"])
    assert np.array_equal(
        np.ma.getmaskarray(grids["reflectivity"]),
        np.ma.getmaskarray(expected["reflectivity"]),
    )


def test_map_to_grid_extracted_sweep_per_ray_longitude():
    # scalar latitude and altitude, per-ray longitude, odd ray count
    def sweep_radar(per_ray):
        radar = pyart.testing.make_empty_ppi_radar(20, 45, 3)
        radar.range["data"] = np.linspace(0, 1000, 20)
        radar.azimuth["data"] = np.tile(np.arange(45) * 8.0, 3)
        radar.add_field(
            "reflectivity", {"data": np.full((radar.nrays, radar.ngates), 10.0)}
        )
        if per_ray:
            radar.longitude["data"] = np.full(radar.nrays, -97.5)
        return radar.extract_sweeps([1])

    expected = pyart.map.map_to_grid((sweep_radar(False),), **COMMON_MAP_TO_GRID_ARGS)
    radar = sweep_radar(True)
    assert radar.longitude["data"].shape == (45,)
    grids = pyart.map.map_to_grid((radar,), **COMMON_MAP_TO_GRID_ARGS)
    assert_almost_equal(grids["reflectivity"], expected["reflectivity"])
