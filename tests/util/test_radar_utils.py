"""Unit Tests for Py-ART's util/radar_utils.py module."""

import numpy as np
import pytest

import pyart


def test_is_vpt():
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    assert not pyart.util.is_vpt(radar)
    pyart.util.to_vpt(radar)
    assert pyart.util.is_vpt(radar)


def test_join_radar():
    radar1 = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    radar1.instrument_parameters = {"nyquist_velocity": {"data": np.array([6] * 3)}}
    field = {"data": np.ones((36 * 3, 10))}
    radar1.add_field("f1", field)
    radar1.add_field("f2", field)
    radar2 = pyart.testing.make_empty_ppi_radar(10, 36, 4)
    radar2.instrument_parameters = {"nyquist_velocity": {"data": np.array([8] * 4)}}
    field = {"data": np.ones((36 * 4, 10))}
    radar2.add_field("f1", field)

    radar3 = pyart.util.join_radar(radar1, radar2)
    assert "f1" in radar3.fields
    assert len(radar3.instrument_parameters["nyquist_velocity"]["data"]) == 7


def test_join_radar_different_locations():
    radar1 = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    radar1.add_field("f1", {"data": np.ones((36 * 3, 10))})
    radar2 = pyart.testing.make_empty_ppi_radar(10, 36, 4)
    radar2.add_field("f1", {"data": np.ones((36 * 4, 10))})
    radar2.latitude["data"] = np.array([37.0])
    radar2.longitude["data"] = np.array([-98.0])
    radar2.altitude["data"] = np.array([500.0])
    radar1.altitude_agl = {"data": np.array([10.0])}
    radar2.altitude_agl = {"data": np.array([20.0])}

    radar3 = pyart.util.join_radar(radar1, radar2)
    # stationary radars at different locations give one location per ray
    nrays1 = radar1.nrays
    assert radar3.latitude["data"].shape == (radar3.nrays,)
    assert radar3.longitude["data"].shape == (radar3.nrays,)
    assert radar3.altitude["data"].shape == (radar3.nrays,)
    assert np.allclose(radar3.latitude["data"][:nrays1], 36.5)
    assert np.allclose(radar3.latitude["data"][nrays1:], 37.0)
    assert np.allclose(radar3.longitude["data"][:nrays1], -97.5)
    assert np.allclose(radar3.longitude["data"][nrays1:], -98.0)
    assert np.allclose(radar3.altitude["data"][:nrays1], 200.0)
    assert np.allclose(radar3.altitude["data"][nrays1:], 500.0)
    assert np.allclose(radar3.altitude_agl["data"][:nrays1], 10.0)
    assert np.allclose(radar3.altitude_agl["data"][nrays1:], 20.0)
    gate_altitude = radar3.gate_altitude["data"]
    gate_z = radar3.gate_z["data"]
    assert np.allclose(gate_altitude[:nrays1], 200.0 + gate_z[:nrays1])
    assert np.allclose(gate_altitude[nrays1:], 500.0 + gate_z[nrays1:])
    # extracting a sweep still works with per-ray altitude_agl
    radar3.extract_sweeps([1])

    assert not np.ma.isMaskedArray(radar3.altitude_agl["data"])

    # a missing (masked) altitude_agl stays masked for that radar's rays
    radar1.altitude_agl = {"data": np.ma.masked_array([10.0], mask=[True])}
    agl = pyart.util.join_radar(radar1, radar2).altitude_agl["data"]
    assert np.ma.getmaskarray(agl)[:nrays1].all()
    assert not np.ma.getmaskarray(agl)[nrays1:].any()
    assert np.allclose(agl[nrays1:], 20.0)

    # masked array inputs with nothing masked give a plain float32 array
    radar1.altitude_agl = {"data": np.ma.masked_array([10.0])}
    radar2.altitude_agl = {"data": np.ma.masked_array([20.0], mask=[False])}
    agl = pyart.util.join_radar(radar1, radar2).altitude_agl["data"]
    assert not np.ma.isMaskedArray(agl)
    assert agl.dtype == np.float32
    assert np.allclose(agl[:nrays1], 10.0)
    assert np.allclose(agl[nrays1:], 20.0)

    # a masked value masks only the rays of its own site
    radar2.altitude_agl = {"data": np.ma.masked_array([20.0], mask=[True])}
    agl = pyart.util.join_radar(radar1, radar2).altitude_agl["data"]
    assert not np.ma.getmaskarray(agl)[:nrays1].any()
    assert np.ma.getmaskarray(agl)[nrays1:].all()
    assert np.allclose(agl[:nrays1], 10.0)

    # per-ray altitude_agl is not joined for two stationary radars
    radar2.altitude_agl = {"data": np.full(radar2.nrays, 20.0)}
    assert pyart.util.join_radar(radar1, radar2).altitude_agl is None

    # altitude_agl on only one radar can not be joined, so it is dropped
    radar2.altitude_agl = None
    assert pyart.util.join_radar(radar1, radar2).altitude_agl is None


def _make_join_radar(rays_per_sweep, nsweeps, moving=False, agl=None):
    radar = pyart.testing.make_empty_ppi_radar(10, rays_per_sweep, nsweeps)
    radar.add_field("f1", {"data": np.ones((rays_per_sweep * nsweeps, 10))})
    if moving:
        # one location per ray, as on a moving platform
        nrays = radar.nrays
        radar.latitude["data"] = np.linspace(30.0, 31.0, nrays)
        radar.longitude["data"] = np.linspace(-90.0, -89.0, nrays)
        radar.altitude["data"] = np.linspace(1000.0, 2000.0, nrays)
    if agl is not None:
        radar.altitude_agl = {"data": agl}
    return radar


def _check_per_ray_locations(joined, radars):
    for attr in ("latitude", "longitude", "altitude"):
        data = getattr(joined, attr)["data"]
        assert data.shape == (joined.nrays,)
        assert data.dtype == np.result_type(
            *[getattr(radar, attr)["data"] for radar in radars]
        )
        start = 0
        for radar in radars:
            expected = getattr(radar, attr)["data"]
            assert np.allclose(data[start : start + radar.nrays], expected)
            start += radar.nrays
        assert start == joined.nrays


@pytest.mark.parametrize("rays_per_sweep", [35, 36])
@pytest.mark.parametrize("moving_first", [False, True])
def test_join_radar_stationary_and_moving(rays_per_sweep, moving_first):
    # 35 rays per sweep gives an odd ray count, 36 an even one
    stationary = _make_join_radar(36, 2)
    moving = _make_join_radar(rays_per_sweep, 3, moving=True)
    radars = [moving, stationary] if moving_first else [stationary, moving]

    joined = pyart.util.join_radar(*radars)
    assert joined.nrays == stationary.nrays + moving.nrays
    _check_per_ray_locations(joined, radars)
    assert joined.altitude_agl is None

    # the first ray belongs to the first radar, the last ray to the second
    gate_altitude = joined.gate_altitude["data"]
    gate_z = joined.gate_z["data"]
    first_alt = np.ravel(radars[0].altitude["data"])[0]
    last_alt = np.ravel(radars[1].altitude["data"])[-1]
    assert np.allclose(gate_altitude[0], first_alt + gate_z[0])
    assert np.allclose(gate_altitude[-1], last_alt + gate_z[-1])


def test_join_radar_moving_and_moving():
    agl1 = np.ma.masked_array(np.arange(105, dtype="float64"), mask=False)
    agl1[4] = np.ma.masked
    radar1 = _make_join_radar(35, 3, moving=True, agl=agl1)
    radar1.latitude["data"] = np.ma.masked_array(radar1.latitude["data"])
    radar1.latitude["data"][7] = np.ma.masked
    radar2 = _make_join_radar(36, 2, moving=True, agl=np.full(72, 50.0))
    radar2.altitude["data"] = np.ma.masked_array(radar2.altitude["data"])

    joined = pyart.util.join_radar(radar1, radar2)
    assert joined.nrays == 177
    _check_per_ray_locations(joined, [radar1, radar2])
    # a missing (masked) location stays masked
    assert np.flatnonzero(np.ma.getmaskarray(joined.latitude["data"])).tolist() == [7]
    # a masked array input gives a masked array, plain inputs a plain array
    assert np.ma.isMaskedArray(joined.altitude["data"])
    assert not np.ma.is_masked(joined.altitude["data"])
    assert not np.ma.isMaskedArray(joined.longitude["data"])

    agl = joined.altitude_agl["data"]
    assert agl.shape == (177,)
    assert agl.dtype == np.float64
    assert np.flatnonzero(np.ma.getmaskarray(agl)).tolist() == [4]
    assert np.allclose(agl[:4], np.arange(4))
    assert np.allclose(agl[105:], 50.0)


@pytest.mark.parametrize("third_first", [False, True])
def test_join_radar_chained(third_first):
    radar1 = _make_join_radar(36, 2, agl=np.array([10.0]))
    radar2 = _make_join_radar(36, 1, agl=np.array([20.0]))
    radar2.latitude["data"] = np.array([37.0])
    radar3 = _make_join_radar(35, 1, agl=np.array([30.0]))
    radar3.longitude["data"] = np.array([-99.0])

    # a two-site join has one location per ray, then joins a third radar
    joined12 = pyart.util.join_radar(radar1, radar2)
    radars = [radar3, joined12] if third_first else [joined12, radar3]
    joined = pyart.util.join_radar(*radars)
    assert joined.nrays == 72 + 36 + 35
    _check_per_ray_locations(joined, radars)

    agl12 = np.repeat([10.0, 20.0], [72, 36])
    agl3 = np.full(35, 30.0)
    expected = np.append(agl3, agl12) if third_first else np.append(agl12, agl3)
    agl = joined.altitude_agl["data"]
    assert agl.shape == (joined.nrays,)
    assert agl.dtype == np.float64
    assert np.allclose(agl, expected)


def test_join_radar_per_ray_altitude_agl():
    stationary = _make_join_radar(36, 2, agl=np.array([10.0]))
    moving_agl = np.ma.masked_array(np.linspace(0.0, 100.0, 105), mask=False)
    moving_agl[3] = np.ma.masked
    moving = _make_join_radar(35, 3, moving=True, agl=moving_agl)

    joined = pyart.util.join_radar(stationary, moving)
    agl = joined.altitude_agl["data"]
    assert agl.shape == (joined.nrays,)
    assert agl.dtype == np.float64
    assert np.allclose(agl[:72], 10.0)
    assert np.allclose(agl[72:], np.ma.getdata(moving_agl))
    assert np.flatnonzero(np.ma.getmaskarray(agl)).tolist() == [72 + 3]

    # a missing (masked) single altitude_agl is masked for all its rays
    stationary.altitude_agl = {"data": np.ma.masked_array([10.0], mask=[True])}
    agl = pyart.util.join_radar(stationary, moving).altitude_agl["data"]
    assert np.ma.getmaskarray(agl)[:72].all()
    assert np.flatnonzero(np.ma.getmaskarray(agl)[72:]).tolist() == [3]

    # plain inputs give a plain array
    moving.altitude_agl = {"data": np.linspace(0.0, 100.0, 105)}
    stationary.altitude_agl = {"data": np.array([10.0])}
    agl = pyart.util.join_radar(stationary, moving).altitude_agl["data"]
    assert not np.ma.isMaskedArray(agl)
    assert agl.dtype == np.float64

    # altitude_agl that does not fit the rays, or on one radar only, is dropped
    moving.altitude_agl = {"data": np.zeros(3)}
    assert pyart.util.join_radar(stationary, moving).altitude_agl is None
    moving.altitude_agl = None
    assert pyart.util.join_radar(stationary, moving).altitude_agl is None


def test_join_radar_location_size_mismatch():
    # a size that is neither one value nor one per ray is appended as before
    stationary = _make_join_radar(36, 2, agl=np.array([10.0]))
    moving = _make_join_radar(36, 3, moving=True, agl=np.zeros(3))
    moving.latitude["data"] = np.array([30.0, 30.5, 31.0])

    joined = pyart.util.join_radar(stationary, moving)
    expected = np.append(stationary.latitude["data"], [30.0, 30.5, 31.0])
    assert joined.latitude["data"].shape == (4,)
    assert np.allclose(joined.latitude["data"], expected)
    # the locations that fit are joined per ray
    assert joined.longitude["data"].shape == (joined.nrays,)
    assert joined.altitude["data"].shape == (joined.nrays,)
    # altitude_agl that does not fit is set to None, not appended
    assert joined.altitude_agl is None


@pytest.mark.parametrize("rays_per_sweep", [35, 36])
def test_join_radar_mixed_extract_sweeps(rays_per_sweep):
    # sweep 1 is the last sweep of the first (stationary) radar. Sweeps of
    # the second radar also need extract_sweeps to select location per ray.
    stationary = _make_join_radar(36, 2, agl=np.array([10.0]))
    moving = _make_join_radar(
        rays_per_sweep, 3, moving=True, agl=np.zeros(rays_per_sweep * 3)
    )
    joined = pyart.util.join_radar(stationary, moving)
    radar = joined.extract_sweeps([1])
    assert radar.nsweeps == 1
    assert radar.nrays == 36


def _make_ray_radar(transition, scan_rate):
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.add_field("f1", {"data": np.ones((8, 5))})
    radar.antenna_transition = {"data": transition}
    radar.scan_rate = {"data": np.full(8, scan_rate, dtype="float32")}
    return radar


def test_join_radar_per_ray_attributes():
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    transition2 = np.ma.masked_array(np.ones(8, dtype="int32"), mask=False)
    transition2[5] = np.ma.masked
    radar2 = _make_ray_radar(transition2, 2.0)
    radar1.heading = {"data": np.full(8, 10.0)}
    radar2.heading = {"data": np.full(8, 20.0)}

    radar3 = pyart.util.join_radar(radar1, radar2)
    assert radar3.nrays == 16
    transition = radar3.antenna_transition["data"]
    scan_rate = radar3.scan_rate["data"]
    assert transition.shape == (16,)
    assert scan_rate.shape == (16,)
    assert np.all(transition[:8] == 0)
    assert np.all(transition[8:] == 1)
    assert np.allclose(scan_rate[:8], 1.0)
    assert np.allclose(scan_rate[8:], 2.0)
    assert np.allclose(radar3.heading["data"][:8], 10.0)
    assert np.allclose(radar3.heading["data"][8:], 20.0)
    # a masked value stays masked
    assert np.array_equal(np.nonzero(np.ma.getmaskarray(transition))[0], [13])
    # the input radars are not changed
    assert radar1.antenna_transition["data"].shape == (8,)
    assert radar2.scan_rate["data"].shape == (8,)


def test_join_radar_extract_sweeps():
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    radar2 = _make_ray_radar(np.ones(8, dtype="int32"), 2.0)
    radar3 = pyart.util.join_radar(radar1, radar2)

    # every sweep can be extracted, including the sweeps of radar2
    for sweep in range(radar3.nsweeps):
        radar = radar3.extract_sweeps([sweep])
        assert radar.antenna_transition["data"].shape == (4,)
        assert radar.scan_rate["data"].shape == (4,)
        assert np.all(radar.antenna_transition["data"] == int(sweep >= 2))
        assert np.allclose(radar.scan_rate["data"], 1.0 + (sweep >= 2))


def test_join_radar_filter_transitions():
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    radar2 = _make_ray_radar(np.ones(8, dtype="int32"), 2.0)
    radar3 = pyart.util.join_radar(radar1, radar2)

    # transition filtering uses the rays of both radars
    gatefilter = pyart.filters.GateFilter(radar3)
    gatefilter.exclude_transition()
    assert not gatefilter.gate_excluded[:8].any()
    assert gatefilter.gate_excluded[8:].all()
    lat, lon, alt = radar3.get_gate_lat_lon_alt(3, filter_transitions=True)
    assert lat.shape == (0, 5)
    lat, lon, alt = radar3.get_gate_lat_lon_alt(1, filter_transitions=True)
    assert lat.shape == (4, 5)


def test_join_radar_per_ray_attributes_missing():
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    radar2 = _make_ray_radar(np.ones(8, dtype="int32"), 2.0)
    radar2.antenna_transition = None
    radar1.scan_rate = None

    radar3 = pyart.util.join_radar(radar1, radar2)
    assert radar3.antenna_transition is None
    assert radar3.scan_rate is None
    for sweep in range(radar3.nsweeps):
        radar3.extract_sweeps([sweep])


def test_join_radar_non_dict_attribute():
    # some readers (rxm25) set heading to a single number
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    radar2 = _make_ray_radar(np.ones(8, dtype="int32"), 2.0)
    radar1.heading = 45.0
    radar2.heading = 45.0

    radar3 = pyart.util.join_radar(radar1, radar2)
    assert radar3.heading == 45.0
    assert radar3.antenna_transition["data"].shape == (16,)

    # a number on radar1 is kept
    radar2.heading = {"data": np.full(8, 20.0)}
    assert pyart.util.join_radar(radar1, radar2).heading == 45.0

    # a dictionary on radar1 and a number on radar2 can not be joined
    radar1.heading = {"data": np.full(8, 10.0)}
    radar2.heading = 45.0
    assert pyart.util.join_radar(radar1, radar2).heading is None


def test_join_radar_per_ray_length_mismatch():
    # data whose first dimension is not nrays can not be joined
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    radar2 = _make_ray_radar(np.ones(8, dtype="int32"), 2.0)
    radar2.scan_rate = {"data": np.full(7, 2.0, dtype="float32")}

    radar3 = pyart.util.join_radar(radar1, radar2)
    assert radar3.scan_rate is None
    assert radar3.antenna_transition["data"].shape == (16,)


def test_join_radar_sweep_metadata():
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    radar2 = _make_ray_radar(np.ones(8, dtype="int32"), 2.0)
    radar1.sweep_metadata = {"nexrad_scan_index": {"data": np.array([0, 1])}}
    radar2.sweep_metadata = {"nexrad_scan_index": {"data": np.array([2, 3])}}

    radar3 = pyart.util.join_radar(radar1, radar2)
    index = radar3.sweep_metadata["nexrad_scan_index"]["data"]
    assert np.array_equal(index, [0, 1, 2, 3])
    for sweep in range(radar3.nsweeps):
        radar = radar3.extract_sweeps([sweep])
        assert np.array_equal(
            radar.sweep_metadata["nexrad_scan_index"]["data"], [sweep]
        )

    # sweep_metadata with different keys can not be joined
    radar2.sweep_metadata = {"elevation": {"data": np.array([0.5, 1.5])}}
    assert pyart.util.join_radar(radar1, radar2).sweep_metadata is None

    # sweep_metadata on only one radar can not be joined
    radar2.sweep_metadata = None
    radar3 = pyart.util.join_radar(radar1, radar2)
    assert radar3.sweep_metadata is None
    radar3.extract_sweeps([3])


def test_join_radar_cfradial_round_trip(tmp_path):
    radar1 = _make_ray_radar(np.zeros(8, dtype="int32"), 1.0)
    transition2 = np.ma.masked_array(np.ones(8, dtype="int32"), mask=False)
    transition2[5] = np.ma.masked
    radar2 = _make_ray_radar(transition2, 2.0)
    radar1.heading = {"data": np.full(8, 10.0, dtype="float32")}
    radar2.heading = {"data": np.full(8, 20.0, dtype="float32")}
    radar3 = pyart.util.join_radar(radar1, radar2)

    filename = str(tmp_path / "joined.nc")
    pyart.io.write_cfradial(filename, radar3)
    radar4 = pyart.io.read_cfradial(filename)
    assert radar4.nrays == 16
    assert np.allclose(radar4.heading["data"][:8], 10.0)
    assert np.allclose(radar4.heading["data"][8:], 20.0)
    transition = radar4.antenna_transition["data"]
    assert transition.shape == (16,)
    assert np.array_equal(np.nonzero(np.ma.getmaskarray(transition))[0], [13])
    assert np.all(transition[:8] == 0)
    assert np.all(np.delete(transition[8:], 5) == 1)
    assert np.allclose(radar4.scan_rate["data"][8:], 2.0)


def test_to_vpt():
    # single scan
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    radar.instrument_parameters = {"prt_mode": {"data": np.array(["fixed"] * 3)}}
    pyart.util.to_vpt(radar)
    assert pyart.util.is_vpt(radar)
    assert radar.nsweeps == 1
    assert radar.azimuth["data"][10] == 0.0
    assert radar.elevation["data"][0] == 90.0
    assert len(radar.instrument_parameters["prt_mode"]["data"]) == 1

    # multiple scans
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    radar.instrument_parameters = {"prt_mode": {"data": np.array(["fixed"] * 3)}}
    pyart.util.to_vpt(radar, False)
    assert pyart.util.is_vpt(radar)
    assert radar.nsweeps == 108
    assert radar.azimuth["data"][10] == 10.0
    assert radar.elevation["data"][0] == 90.0
    assert len(radar.instrument_parameters["prt_mode"]["data"]) == 108


def test_determine_sweeps():
    # ppi
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    radar.elevation["data"] = radar.elevation["data"] * np.ceil(
        np.arange(1, 36 * 3 + 1) / 36
    )
    pyart.util.determine_sweeps(radar)
    assert np.all(radar.sweep_end_ray_index["data"] == [35, 71, 107])
    assert np.all(radar.sweep_start_ray_index["data"] == [0, 36, 72])
    assert len(radar.sweep_number["data"]) == 3
    assert radar.nsweeps == 3

    # rhi
    radar = pyart.testing.make_empty_rhi_radar(10, 25, 5)
    radar.azimuth["data"] = (
        radar.azimuth["data"] * np.ceil(np.arange(1, 25 * 5 + 1) / 25) * 25
    )
    pyart.util.determine_sweeps(radar)
    assert np.all(radar.sweep_end_ray_index["data"] == [24, 49, 74, 99, 124])
    assert np.all(radar.sweep_start_ray_index["data"] == [0, 25, 50, 75, 100])
    assert len(radar.sweep_number["data"]) == 5
    assert radar.nsweeps == 5


def test_subset_radar():
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    field = {"data": np.ones((36 * 3, 10))}
    radar.add_field("f1", field)
    radar.add_field("f2", field)
    azi_min = 10
    azi_max = 100
    rng_min = 200
    rng_max = 800
    ele_min = 0.75
    ele_max = 0.75
    radarcut = pyart.util.radar_utils.subset_radar(
        radar,
        ["f1"],
        rng_min=200,
        rng_max=800,
        ele_min=0.75,
        ele_max=0.75,
        azi_min=10,
        azi_max=100,
    )
    # assert correct domain and correct fields
    assert radarcut.azimuth["data"].min() >= azi_min
    assert radarcut.azimuth["data"].max() <= azi_max
    assert radarcut.range["data"].min() >= rng_min
    assert radarcut.range["data"].max() <= rng_max
    assert radarcut.elevation["data"].min() >= ele_min
    assert radarcut.elevation["data"].max() <= ele_max
    assert list(radarcut.fields) == ["f1"]


def test_subset_radar_moving_platform_location():
    # per-ray location follows the rays kept (and reordered) by subset_radar
    radar = pyart.testing.make_empty_ppi_radar(10, 5, 3)
    radar.add_field("f1", {"data": np.ones((radar.nrays, radar.ngates))})
    radar.fixed_angle["data"] = np.array([0.5, 1.5, 2.5], dtype="float32")
    radar.elevation["data"] = np.repeat(radar.fixed_angle["data"], 5)
    radar.azimuth["data"] = np.tile([144.0, 216.0, 288.0, 0.0, 72.0], 3)
    radar.latitude["data"] = 36.0 + 0.01 * np.arange(radar.nrays)
    radar.longitude["data"] = -97.0 - 0.01 * np.arange(radar.nrays)
    radar.altitude["data"] = 200.0 + 10.0 * np.arange(radar.nrays)
    # subset_radar does not subset antenna_transition, which would set the
    # size of the time dimension in the written file
    radar.antenna_transition = None

    radarcut = pyart.util.radar_utils.subset_radar(
        radar, ["f1"], ele_min=1.5, ele_max=1.5, azi_min=50, azi_max=250
    )

    # sweep 1, azimuths 72, 144 and 216 are source rays 9, 5 and 6
    rays = [9, 5, 6]
    assert radarcut.nrays == 3
    np.testing.assert_allclose(radarcut.azimuth["data"], [72.0, 144.0, 216.0])
    for name in ["latitude", "longitude", "altitude"]:
        np.testing.assert_allclose(
            getattr(radarcut, name)["data"],
            getattr(radar, name)["data"][rays],
            err_msg=name,
        )

    with pyart.testing.InTemporaryDirectory():
        pyart.io.write_cfradial("tmp_subset.nc", radarcut)
        radar2 = pyart.io.read_cfradial("tmp_subset.nc")
    np.testing.assert_allclose(radar2.latitude["data"], radar.latitude["data"][rays])


def test_ma_broadcast_to():
    buf = np.ma.zeros(5)
    buf.mask = [1, 1, 0, 0, 0]
    buf_broad = pyart.util.radar_utils.ma_broadcast_to(buf, (10, 5))
    assert buf_broad.shape == (10, 5)
    assert buf_broad.mask.shape == (10, 5)
    expected_mask = np.tile(np.array([True, True, False, False, False]), [10, 1])
    assert np.all(expected_mask == buf_broad.mask)


# read in example file
radar = pyart.io.read_nexrad_archive(pyart.testing.NEXRAD_ARCHIVE_MSG31_FILE)


def test_image_mute_radar():
    # image mute example file
    mute_radar = pyart.util.image_mute_radar(
        radar,
        field="reflectivity",
        mute_field="cross_correlation_ratio",
        mute_threshold=0.97,
    )

    # check that fields are added to the radar object
    assert "nonmuted_reflectivity" in mute_radar.fields.keys()
    assert "muted_reflectivity" in mute_radar.fields.keys()

    # check that the number of points in the muted and non muted reflectivity
    # fields have the same number of points as the rhoHV field
    n_rhohv = np.sum(~mute_radar.fields["cross_correlation_ratio"]["data"].mask)
    n_mutez = np.sum(~mute_radar.fields["muted_reflectivity"]["data"].mask)
    n_nonmutez = np.sum(~mute_radar.fields["nonmuted_reflectivity"]["data"].mask)

    assert n_mutez + n_nonmutez == n_rhohv


@pytest.fixture(scope="module")
def msg31_radar():
    return pyart.io.read_nexrad_archive(pyart.testing.NEXRAD_ARCHIVE_MSG31_FILE)


def _original_sweep_indices(radar, selected_radar):
    """Return source sweep indices retained in the extracted Radar."""
    return selected_radar.sweep_number["data"]


def test_select_unique_elevation_sweeps_returns_radar(msg31_radar):
    selected = pyart.util.select_unique_elevation_sweeps(msg31_radar)

    assert selected is not msg31_radar
    assert selected.nsweeps == 14
    np.testing.assert_array_equal(
        _original_sweep_indices(msg31_radar, selected),
        [0, 2, *range(4, 16)],
    )


def test_select_unique_elevation_sweeps_keeps_first_representative(msg31_radar):
    selected = pyart.util.select_unique_elevation_sweeps(
        msg31_radar,
        strategy="first",
    )

    np.testing.assert_array_equal(
        _original_sweep_indices(msg31_radar, selected),
        [0, 2, *range(4, 16)],
    )


def test_select_unique_elevation_sweeps_keeps_last_representative(msg31_radar):
    selected = pyart.util.select_unique_elevation_sweeps(
        msg31_radar,
        strategy="last",
    )

    np.testing.assert_array_equal(
        _original_sweep_indices(msg31_radar, selected),
        [1, 3, *range(4, 16)],
    )


@pytest.mark.parametrize(
    "waveform_type, expected_sweeps",
    [
        ("contiguous_surveillance", [0, 2]),
        ("contiguous_doppler_with_ambiguity_resolution", [1, 3]),
        ("batch", [4, 5, 6, 7, 8]),
        ("contiguous_doppler_without_ambiguity_resolution", list(range(9, 16))),
    ],
)
def test_select_unique_elevation_sweeps_filters_waveform(
    msg31_radar, waveform_type, expected_sweeps
):
    selected = pyart.util.select_unique_elevation_sweeps(
        msg31_radar,
        waveform_type=waveform_type,
    )

    np.testing.assert_array_equal(
        _original_sweep_indices(msg31_radar, selected),
        expected_sweeps,
    )


def test_select_unique_elevation_sweeps_filters_both_cd_variants(msg31_radar):
    selected = pyart.util.select_unique_elevation_sweeps(
        msg31_radar,
        waveform_type=[
            "contiguous_doppler_with_ambiguity_resolution",
            "contiguous_doppler_without_ambiguity_resolution",
        ],
    )

    np.testing.assert_array_equal(
        _original_sweep_indices(msg31_radar, selected),
        [1, 3, *range(9, 16)],
    )


def test_select_unique_elevation_sweeps_preserves_sweep_metadata(msg31_radar):
    selected = pyart.util.select_unique_elevation_sweeps(
        msg31_radar,
        waveform_type=[
            "contiguous_doppler_without_ambiguity_resolution",
            "contiguous_doppler_with_ambiguity_resolution",
            "batch",
        ],
    )

    expected_indices = np.array([1, 3, *range(4, 16)])
    np.testing.assert_array_equal(
        selected.sweep_number["data"],
        expected_indices,
    )

    for key, metadata in msg31_radar.sweep_metadata.items():
        np.testing.assert_array_equal(
            selected.sweep_metadata[key]["data"],
            metadata["data"][expected_indices],
        )


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"atol": -0.1}, "atol must be non-negative"),
        ({"strategy": "middle"}, "strategy must be"),
    ],
)
def test_select_unique_elevation_sweeps_rejects_invalid_options(
    msg31_radar, kwargs, message
):
    with pytest.raises(ValueError, match=message):
        pyart.util.select_unique_elevation_sweeps(msg31_radar, **kwargs)
