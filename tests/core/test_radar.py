"""Unit Tests for Py-ART's core/radar.py module."""

import pickle
import sys

# we need a class which excepts str for writing in Python 2 and 3
try:
    from StringIO import StringIO
except ImportError:
    from io import StringIO

import inspect

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_almost_equal

import pyart
from pyart.lazydict import LazyLoadDict


def test_radar_picklable():
    # verify that Radar instances are picklable
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    picklestring = pickle.dumps(radar)
    radar_new = pickle.loads(picklestring)
    assert "data" in radar.gate_x
    assert "data" in radar_new.gate_x


def test_gate_longitude_latitude():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.azimuth["data"][:] = [0, 90, 180, 270, 0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0, 10, 10, 10, 10]
    radar.range["data"][:] = [5, 15, 25, 35, 45]

    assert radar.gate_longitude["data"].shape == (8, 5)
    assert radar.gate_latitude["data"].shape == (8, 5)
    assert_almost_equal(radar.gate_longitude["data"][0, 0], -97.5, 1)
    assert_almost_equal(radar.gate_latitude["data"][0, 0], 36.5, 1)

    # reset and try again with a non-default lat_0/lon_0
    radar.init_gate_longitude_latitude()
    radar.projection.pop("_include_lon_0_lat_0")
    radar.projection["lat_0"] = 20.0
    radar.projection["lon_0"] = 60.0

    assert_almost_equal(radar.gate_longitude["data"][0, 0], 60.0, 1)
    assert_almost_equal(radar.gate_latitude["data"][0, 0], 20.0, 1)


def test_gate_altitude():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.azimuth["data"][:] = [0, 90, 180, 270, 0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0, 10, 10, 10, 10]
    radar.range["data"][:] = [5, 15, 25, 35, 45]

    assert radar.gate_altitude["data"].shape == (8, 5)
    assert_almost_equal(radar.gate_altitude["data"][0, 0], 200.0, 1)

    radar.init_gate_altitude()
    radar.altitude["data"][0] = 150.0
    assert_almost_equal(radar.gate_altitude["data"][0, 0], 150.0, 1)


@pytest.mark.parametrize("ngates", [5, 1, 8])
def test_gate_altitude_per_ray(ngates):
    # moving platform: one altitude per ray is added along the rays
    radar = pyart.testing.make_empty_ppi_radar(ngates, 4, 2)
    radar.elevation["data"][:] = 0.0
    radar.range["data"][:] = 0.0
    radar.altitude["data"] = np.arange(8, dtype="float64") * 100.0

    gate_altitude = radar.gate_altitude["data"]
    assert gate_altitude.shape == (8, ngates)
    expected = radar.altitude["data"][:, np.newaxis] + radar.gate_z["data"]
    assert_allclose(gate_altitude, expected)
    assert_allclose(gate_altitude[:, 0], np.arange(8) * 100.0, atol=1e-3)


@pytest.mark.parametrize("ngates", [5, 1, 8])
def test_gate_altitude_per_gate(ngates):
    # an altitude with the same shape as gate_z is added gate by gate
    radar = pyart.testing.make_empty_ppi_radar(ngates, 4, 2)
    altitude = np.arange(8 * ngates, dtype="float64").reshape(8, ngates) * 10.0
    radar.altitude["data"] = altitude
    assert_allclose(radar.gate_altitude["data"], altitude + radar.gate_z["data"])


def test_gate_altitude_masked():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    # a masked single altitude stays masked
    radar.altitude["data"] = np.ma.masked_array([200.0], mask=[True])
    assert np.ma.isMaskedArray(radar.gate_altitude["data"])
    assert radar.gate_altitude["data"].mask.all()

    # a masked per-ray altitude masks only that ray
    radar.init_gate_altitude()
    altitude = np.ma.masked_array(np.arange(8) * 100.0, mask=False)
    altitude[3] = np.ma.masked
    radar.altitude["data"] = altitude
    gate_altitude = radar.gate_altitude["data"]
    assert gate_altitude.mask[3].all()
    assert not gate_altitude.mask[[0, 1, 2, 4, 5, 6, 7]].any()


def test_gate_x_y_z():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.azimuth["data"][:] = [0, 90, 180, 270, 0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0, 10, 10, 10, 10]
    radar.range["data"][:] = [5, 15, 25, 35, 45]

    assert radar.gate_x["data"].shape == (8, 5)
    assert_allclose(radar.gate_x["data"][0], [0, 0, 0, 0, 0], atol=1e-14)
    assert_allclose(radar.gate_x["data"][1], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(radar.gate_x["data"][2], [0, 0, 0, 0, 0], atol=1e-5)
    assert_allclose(radar.gate_x["data"][3], [-5, -15, -25, -35, -45], atol=1e-14)

    assert radar.gate_y["data"].shape == (8, 5)
    assert_allclose(radar.gate_y["data"][0], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(radar.gate_y["data"][1], [0, 0, 0, 0, 0], atol=1e-5)
    assert_allclose(radar.gate_y["data"][2], [-5, -15, -25, -35, -45], atol=1e-14)
    assert_allclose(radar.gate_y["data"][3], [0, 0, 0, 0, 0], atol=1e-6)

    assert radar.gate_z["data"].shape == (8, 5)
    z_sweep0 = np.array([1.47e-6, 1.324e-5, 3.679e-5, 7.210e-5, 1.1919e-4])
    assert_allclose(radar.gate_z["data"][0], z_sweep0, atol=1e-3)
    assert_allclose(radar.gate_z["data"][1], z_sweep0, atol=1e-3)
    assert_allclose(radar.gate_z["data"][2], z_sweep0, atol=1e-3)
    assert_allclose(radar.gate_z["data"][3], z_sweep0, atol=1e-3)


def test_get_gate_x_y_z():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.azimuth["data"][:] = [0, 90, 180, 270, 0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0, 10, 10, 10, 10]
    radar.range["data"][:] = [5, 15, 25, 35, 45]

    gate_x, gate_y, gate_z = radar.get_gate_x_y_z(0)
    assert gate_x.shape == (4, 5)
    assert_allclose(gate_x[0], [0, 0, 0, 0, 0], atol=1e-5)
    assert_allclose(gate_x[1], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(gate_x[2], [0, 0, 0, 0, 0], atol=1e-5)
    assert_allclose(gate_x[3], [-5, -15, -25, -35, -45], atol=1e-14)

    assert gate_y.shape == (4, 5)
    assert_allclose(gate_y[0], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(gate_y[1], [0, 0, 0, 0, 0], atol=1e-5)
    assert_allclose(gate_y[2], [-5, -15, -25, -35, -45], atol=1e-14)
    assert_allclose(gate_y[3], [0, 0, 0, 0, 0], atol=1e-5)

    assert gate_z.shape == (4, 5)
    z_sweep0 = np.array([1.47e-6, 1.324e-5, 3.679e-5, 7.210e-5, 1.1919e-4])
    assert_allclose(gate_z[0], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[1], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[2], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[3], z_sweep0, atol=1e-3)


def test_get_gate_x_y_z_edges():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 1)
    radar.azimuth["data"][:] = [315.0, 45, 135.0, 225.0]
    radar.elevation["data"][:] = [0, 0, 0, 0]
    radar.range["data"][:] = [5, 15, 25, 35, 45]

    gate_x, gate_y, gate_z = radar.get_gate_x_y_z(0, edges=True)

    zeros = np.array([0, 0, 0, 0, 0, 0])
    even = np.array([0, 10, 20, 30, 40, 50])
    atol = 1e-4

    assert gate_x.shape == (5, 6)
    assert_allclose(gate_x[0], -even, atol=atol)
    assert_allclose(gate_x[1], zeros, atol=atol)
    assert_allclose(gate_x[2], even, atol=atol)
    assert_allclose(gate_x[3], zeros, atol=atol)
    assert_allclose(gate_x[4], -even, atol=atol)

    assert gate_y.shape == (5, 6)
    assert_allclose(gate_y[0], zeros, atol=atol)
    assert_allclose(gate_y[1], even, atol=atol)
    assert_allclose(gate_y[2], zeros, atol=atol)
    assert_allclose(gate_y[3], -even, atol=atol)
    assert_allclose(gate_y[4], zeros, atol=atol)

    assert gate_z.shape == (5, 6)
    z_sweep0 = np.array([0, 5.89e-6, 2.354e-5, 5.297e-5, 9.418e-5, 1.4715e-4])
    assert_allclose(gate_z[0], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[1], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[2], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[3], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[4], z_sweep0, atol=1e-3)


def test_get_gate_x_y_z_transitions():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.azimuth["data"][:] = [0, 90, 180, 270, 0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0, 10, 10, 10, 10]
    radar.range["data"][:] = [5, 15, 25, 35, 45]
    radar.antenna_transition["data"][:] = [0, 0, 1, 0, 0, 0, 0, 0]

    gate_x, gate_y, gate_z = radar.get_gate_x_y_z(0, filter_transitions=True)
    assert gate_x.shape == (3, 5)
    assert_allclose(gate_x[0], [0, 0, 0, 0, 0], atol=1e-14)
    assert_allclose(gate_x[1], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(gate_x[2], [-5, -15, -25, -35, -45], atol=1e-14)

    assert gate_y.shape == (3, 5)
    assert_allclose(gate_y[0], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(gate_y[1], [0, 0, 0, 0, 0], atol=1e-5)
    assert_allclose(gate_y[2], [0, 0, 0, 0, 0], atol=1e-5)

    assert gate_z.shape == (3, 5)
    z_sweep0 = np.array([1.47e-6, 1.324e-5, 3.679e-5, 7.210e-5, 1.1919e-4])
    assert_allclose(gate_z[0], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[1], z_sweep0, atol=1e-3)
    assert_allclose(gate_z[2], z_sweep0, atol=1e-3)


def test_get_gate_lat_lon_alt():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    lat, lon, alt = radar.get_gate_lat_lon_alt(0)
    assert lat.shape == (4, 5)
    assert_allclose(lat[0], [36.5, 36.502243, 36.50449, 36.506744, 36.50899], atol=1e-3)
    assert_allclose(
        lat[1], [36.5, 36.502243, 36.50449, 36.506737, 36.508984], atol=1e-3
    )
    assert_allclose(
        lat[2], [36.5, 36.502243, 36.50449, 36.506737, 36.508984], atol=1e-3
    )
    assert_allclose(lat[3], [36.5, 36.50224, 36.504486, 36.50673, 36.508976], atol=1e-3)

    assert lon.shape == (4, 5)
    assert_allclose(
        lon[0], [-97.49999, -97.49999, -97.49999, -97.49999, -97.49999], atol=1e-3
    )
    assert_allclose(
        lon[1], [-97.49999, -97.49995, -97.4999, -97.499855, -97.499794], atol=1e-3
    )
    assert_allclose(
        lon[2], [-97.49999, -97.4999, -97.499794, -97.4997, -97.4996], atol=1e-3
    )
    assert_allclose(
        lon[3], [-97.49999, -97.499855, -97.4997, -97.49956, -97.499405], atol=1e-3
    )

    assert lat.shape == (4, 5)
    alt_sweep0 = np.array([200.0, 203.0, 206.0, 209.0, 213.0])
    assert_allclose(alt[0], alt_sweep0, atol=1e-3)
    assert_allclose(alt[1], alt_sweep0, atol=1e-3)
    assert_allclose(alt[2], alt_sweep0, atol=1e-3)
    assert_allclose(alt[3], alt_sweep0, atol=1e-3)


def test_get_gate_lat_lon_alt_transitions():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.antenna_transition["data"][:] = [0, 0, 1, 0, 0, 0, 0, 0]
    lat, lon, alt = radar.get_gate_lat_lon_alt(0, filter_transitions=True)
    assert lat.shape == (3, 5)
    assert_allclose(lat[0], [36.5, 36.502243, 36.50449, 36.506744, 36.50899], atol=1e-3)
    assert_allclose(
        lat[1], [36.5, 36.502243, 36.50449, 36.506737, 36.508984], atol=1e-3
    )
    assert_allclose(lat[2], [36.5, 36.50224, 36.504486, 36.50673, 36.508976], atol=1e-3)

    assert lon.shape == (3, 5)
    assert_allclose(
        lon[0], [-97.49999, -97.49999, -97.49999, -97.49999, -97.49999], atol=1e-3
    )
    assert_allclose(
        lon[1], [-97.49999, -97.49995, -97.4999, -97.499855, -97.499794], atol=1e-3
    )
    assert_allclose(
        lon[2], [-97.49999, -97.499855, -97.4997, -97.49956, -97.499405], atol=1e-3
    )

    assert lat.shape == (3, 5)
    alt_sweep0 = np.array([200.0, 203.0, 206.0, 209.0, 213.0])
    assert_allclose(alt[0], alt_sweep0, atol=1e-3)
    assert_allclose(alt[1], alt_sweep0, atol=1e-3)
    assert_allclose(alt[2], alt_sweep0, atol=1e-3)


def test_init_gate_x_y_z():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 1)
    radar.azimuth["data"][:] = [0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0]
    radar.range["data"][:] = [5, 15, 25, 35, 45]

    # access and check initial gate locations
    assert_allclose(radar.gate_x["data"][1], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(radar.gate_y["data"][0], [5, 15, 25, 35, 45], atol=1e-14)
    z_sweep0 = np.array([1.47e-6, 1.324e-5, 3.679e-5, 7.210e-5, 1.1919e-4])
    assert_allclose(radar.gate_z["data"][0], z_sweep0, atol=1e-3)

    # change range, gate_x, y, z are not updated
    radar.range["data"][:] = [15, 25, 35, 45, 55]
    assert_allclose(radar.gate_x["data"][1], [5, 15, 25, 35, 45], atol=1e-14)
    assert_allclose(radar.gate_y["data"][0], [5, 15, 25, 35, 45], atol=1e-14)
    z_sweep0 = np.array([1.47e-6, 1.324e-5, 3.679e-5, 7.210e-5, 1.1919e-4])
    assert_allclose(radar.gate_z["data"][0], z_sweep0, atol=1e-3)

    # call init_gate_x_y_z, now the attributes are updated
    radar.init_gate_x_y_z()
    assert_allclose(radar.gate_x["data"][1], [15, 25, 35, 45, 55], atol=1e-14)
    assert_allclose(radar.gate_y["data"][0], [15, 25, 35, 45, 55], atol=1e-14)
    z_sweep0 = np.array([1.324e-5, 3.679e-5, 7.210e-5, 1.1919e-4, 1.7805e-4])
    assert_allclose(radar.gate_z["data"][0], z_sweep0, atol=1e-3)


def test_rays_per_sweep_attribute():
    radar = pyart.testing.make_target_radar()
    rays_per_sweep = radar.rays_per_sweep
    assert isinstance(rays_per_sweep, LazyLoadDict)
    assert rays_per_sweep["data"].shape == (1,)
    assert rays_per_sweep["data"][0] == 360


def test_iterators():
    radar = pyart.testing.make_empty_ppi_radar(30, 20, 5)
    radar.fields["reflectivity"] = {"data": np.zeros((100, 30), dtype=np.float32)}

    starts = [0, 20, 40, 60, 80]
    ends = [19, 39, 59, 79, 99]
    starts_ends = [(s, e) for s, e in zip(starts, ends)]

    assert inspect.isgenerator(radar.iter_start())
    assert [s for s in radar.iter_start()] == starts

    assert inspect.isgenerator(radar.iter_end())
    assert [s for s in radar.iter_end()] == ends

    assert inspect.isgenerator(radar.iter_start_end())
    assert [s for s in radar.iter_start_end()] == starts_ends

    assert inspect.isgenerator(radar.iter_slice())
    for s, start, end in zip(radar.iter_slice(), starts, ends):
        assert s.start == start
        assert s.stop == end + 1
        assert s.step is None

    assert inspect.isgenerator(radar.iter_field("reflectivity"))
    for d in radar.iter_field("reflectivity"):
        assert d.shape == (20, 30)
        assert d.dtype == np.float32
    pytest.raises(KeyError, radar.iter_field, "foobar")

    assert inspect.isgenerator(radar.iter_azimuth())
    for d in radar.iter_azimuth():
        assert d.shape == (20,)

    assert inspect.isgenerator(radar.iter_elevation())
    for d in radar.iter_elevation():
        assert d.shape == (20,)


def test_get_methods():
    radar = pyart.testing.make_empty_ppi_radar(30, 20, 5)
    radar.fields["reflectivity"] = {"data": np.zeros((100, 30), dtype=np.float32)}

    assert radar.get_start(0) == 0
    assert radar.get_start(1) == 20
    pytest.raises(IndexError, radar.get_start, -1)
    pytest.raises(IndexError, radar.get_start, 20)

    assert radar.get_end(0) == 19
    assert radar.get_end(1) == 39
    pytest.raises(IndexError, radar.get_end, -1)
    pytest.raises(IndexError, radar.get_end, 20)

    assert radar.get_start_end(0) == (0, 19)
    assert radar.get_start_end(1) == (20, 39)
    pytest.raises(IndexError, radar.get_start_end, -1)
    pytest.raises(IndexError, radar.get_start_end, 20)

    assert radar.get_slice(0) == slice(0, 20)
    assert radar.get_slice(1) == slice(20, 40)
    pytest.raises(IndexError, radar.get_slice, -1)
    pytest.raises(IndexError, radar.get_slice, 20)

    data = radar.get_field(0, "reflectivity")
    assert data.shape == (20, 30)
    assert data.dtype == np.float32
    data = radar.get_field(1, "reflectivity")
    assert data.shape == (20, 30)
    assert data.dtype == np.float32
    pytest.raises(KeyError, radar.get_field, 0, "foobar")
    pytest.raises(IndexError, radar.get_field, -1, "reflectivity")
    pytest.raises(IndexError, radar.get_field, 20, "reflectivity")

    assert radar.get_azimuth(0).shape == (20,)
    pytest.raises(IndexError, radar.get_azimuth, -1)
    pytest.raises(IndexError, radar.get_azimuth, 20)

    assert radar.get_elevation(0).shape == (20,)
    pytest.raises(IndexError, radar.get_elevation, -1)
    pytest.raises(IndexError, radar.get_elevation, 20)

    pytest.raises(LookupError, radar.get_nyquist_vel, 0)
    radar.instrument_parameters = {"nyquist_velocity": {"data": np.ones((100,))}}
    assert round(radar.get_nyquist_vel(0)) == 1
    pytest.raises(IndexError, radar.get_nyquist_vel, -1)
    radar.instrument_parameters["nyquist_velocity"]["data"][0] = 2
    pytest.raises(Exception, radar.get_nyquist_vel, 0)


def test_get_gate_area():
    radar = pyart.testing.make_empty_ppi_radar(5, 4, 2)
    radar.azimuth["data"][:] = [0, 90, 180, 270, 0, 90, 180, 270]
    radar.elevation["data"][:] = [0, 0, 0, 0, 10, 10, 10, 10]
    radar.range["data"][:] = [5, 15, 25, 35, 45]
    area = radar.get_gate_area(0)
    assert_allclose(area[0], [157.07964, 314.1593, 471.23892, 628.3185], atol=1e-3)


def test_extract_sweeps():
    radar = pyart.testing.make_empty_ppi_radar(100, 360, 3)
    radar.fields["reflectivity"] = {"data": np.zeros((1080, 100))}
    radar.fields["velocity"] = {"data": np.zeros((1080, 100))}

    eradar = radar.extract_sweeps([0, 2])

    # extracted radar should have 720 rays, 2 sweeps, 100 gates
    assert eradar.time["data"].shape == (720,)
    assert eradar.range["data"].shape == (100,)

    assert eradar.metadata["instrument_name"] == "fake_radar"
    assert eradar.scan_type == "ppi"

    assert eradar.latitude["data"].shape == (1,)
    assert eradar.longitude["data"].shape == (1,)
    assert eradar.altitude["data"].shape == (1,)
    assert eradar.altitude_agl is None

    assert eradar.sweep_number["data"].shape == (2,)
    assert eradar.sweep_mode["data"].shape == (2,)
    assert eradar.fixed_angle["data"].shape == (2,)
    assert eradar.sweep_start_ray_index["data"].shape == (2,)
    assert eradar.sweep_end_ray_index["data"].shape == (2,)
    assert eradar.target_scan_rate is None

    assert eradar.azimuth["data"].shape == (720,)
    assert eradar.elevation["data"].shape == (720,)
    assert eradar.scan_rate is None
    assert eradar.antenna_transition["data"].shape == (720,)

    assert eradar.instrument_parameters is None
    assert eradar.radar_calibration is None

    assert eradar.ngates == 100
    assert eradar.nrays == 720
    assert eradar.nsweeps == 2

    assert eradar.fields["reflectivity"]["data"].shape == (720, 100)
    assert eradar.fields["velocity"]["data"].shape == (720, 100)


def test_extract_sweeps_extra():
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 3)
    radar.instrument_parameters = {
        "prt": {"data": np.zeros((108,))},
        "prt_mode": {"data": np.array(["fixed"] * 3)},
        "radar_antenna_gain_h": {"data": np.array(0)},
    }

    radar.radar_calibration = {
        "r_calib_index": {"data": np.zeros((108,))},
        "r_calib_time": {"data": np.zeros((8,))},
    }

    eradar = radar.extract_sweeps([0, 2])

    instr = eradar.instrument_parameters
    assert instr["prt"]["data"].shape == (72,)
    assert instr["prt_mode"]["data"].shape == (2,)
    assert instr["radar_antenna_gain_h"]["data"].shape == ()

    calib = eradar.radar_calibration
    assert calib["r_calib_index"]["data"].shape == (72,)
    assert calib["r_calib_time"]["data"].shape == (8,)


@pytest.mark.parametrize("sweeps", [[2], [1, 3]])
def test_extract_sweeps_moving_platform_location(sweeps):
    # per-ray location (moving platform) must follow the selected rays
    rays_per_sweep = 5
    radar = pyart.testing.make_empty_ppi_radar(10, rays_per_sweep, 4)
    nrays = radar.nrays
    radar.latitude["data"] = 36.0 + 0.01 * np.arange(nrays)
    radar.longitude["data"] = -97.0 - 0.01 * np.arange(nrays)
    radar.altitude["data"] = 200.0 + 10.0 * np.arange(nrays)
    radar.altitude_agl = {"data": 50.0 + 1.0 * np.arange(nrays)}

    eradar = radar.extract_sweeps(sweeps)

    rays = np.concatenate(
        [np.arange(s * rays_per_sweep, (s + 1) * rays_per_sweep) for s in sweeps]
    )
    assert eradar.nrays == len(rays)
    assert_allclose(eradar.time["data"], radar.time["data"][rays])
    for name in ["latitude", "longitude", "altitude", "altitude_agl"]:
        edata = getattr(eradar, name)["data"]
        assert edata.shape == (eradar.nrays,), name
        assert_allclose(edata, getattr(radar, name)["data"][rays], err_msg=name)


@pytest.mark.parametrize("sweeps", [[0], [2], [1, 3]])
def test_extract_sweeps_mixed_location_sizes(sweeps):
    # each location attribute is sliced only when it has one value per ray
    rays_per_sweep = 5
    radar = pyart.testing.make_empty_ppi_radar(10, rays_per_sweep, 4)
    nrays = radar.nrays
    rays = np.concatenate(
        [np.arange(s * rays_per_sweep, (s + 1) * rays_per_sweep) for s in sweeps]
    )

    # per-ray latitude and longitude, single altitude
    radar.latitude["data"] = 36.0 + 0.01 * np.arange(nrays)
    radar.longitude["data"] = -97.0 - 0.01 * np.arange(nrays)
    eradar = radar.extract_sweeps(sweeps)
    assert_allclose(eradar.latitude["data"], radar.latitude["data"][rays])
    assert_allclose(eradar.longitude["data"], radar.longitude["data"][rays])
    assert_allclose(eradar.altitude["data"], radar.altitude["data"])

    # single latitude, longitude and altitude_agl, per-ray altitude
    radar.latitude["data"] = np.array([36.5])
    radar.longitude["data"] = np.array([-97.5])
    radar.altitude["data"] = 200.0 + 10.0 * np.arange(nrays)
    radar.altitude_agl = {"data": np.array([50.0])}
    eradar = radar.extract_sweeps(sweeps)
    assert_allclose(eradar.latitude["data"], [36.5])
    assert_allclose(eradar.longitude["data"], [-97.5])
    assert_allclose(eradar.altitude["data"], radar.altitude["data"][rays])
    assert_allclose(eradar.altitude_agl["data"], [50.0])


@pytest.mark.parametrize("rays_per_sweep", [1, 5])
@pytest.mark.parametrize("sweeps", [[0], [2], [1, 3], [3, 1], np.array([1, 3])])
def test_extract_sweeps_location_per_sweep(sweeps, rays_per_sweep):
    # one location value per sweep is selected by sweep, as before
    radar = pyart.testing.make_empty_ppi_radar(10, rays_per_sweep, 4)
    nsweeps = radar.nsweeps
    radar.latitude["data"] = 36.0 + 0.1 * np.arange(nsweeps)
    radar.longitude["data"] = -97.0 - 0.1 * np.arange(nsweeps)
    radar.altitude["data"] = 200.0 + 10.0 * np.arange(nsweeps)
    radar.altitude_agl = {"data": 50.0 + 1.0 * np.arange(nsweeps)}

    eradar = radar.extract_sweeps(sweeps)

    assert eradar.nsweeps == len(sweeps)
    for name in ["latitude", "longitude", "altitude", "altitude_agl"]:
        edata = getattr(eradar, name)["data"]
        assert edata.shape == (len(sweeps),), name
        assert_allclose(edata, getattr(radar, name)["data"][sweeps], err_msg=name)


@pytest.mark.parametrize("ngates", [5, 7])
def test_extract_sweeps_moving_platform_gate_altitude(ngates):
    # per-ray altitude of the extracted rays is added along each ray, also
    # when the number of rays equals the number of gates
    radar = pyart.testing.make_empty_ppi_radar(ngates, 5, 3)
    radar.elevation["data"][:] = 0.0
    radar.range["data"][:] = 0.0
    radar.altitude["data"] = 100.0 * np.arange(radar.nrays)

    eradar = radar.extract_sweeps([1])

    gate_altitude = eradar.gate_altitude["data"]
    assert gate_altitude.shape == (5, ngates)
    expected = np.repeat(100.0 * np.arange(5, 10)[:, np.newaxis], ngates, axis=1)
    assert_allclose(gate_altitude, expected, atol=1e-3)


def test_extract_sweeps_errors():
    radar = pyart.testing.make_empty_ppi_radar(10, 36, 2)
    pytest.raises(ValueError, radar.extract_sweeps, [0, 2])
    pytest.raises(ValueError, radar.extract_sweeps, [-1, 1])


def test_radar_creation():
    radar = pyart.testing.make_target_radar()
    assert isinstance(radar, pyart.core.Radar)


def test_radar_airborne():
    radar = pyart.testing.make_empty_rhi_airborne_radar(5, 20, 5)
    assert isinstance(radar, pyart.core.Radar)

    assert radar.northward_velocity["data"].shape == (100,)
    assert radar.northward_wind["data"].shape == (100,)
    assert radar.heading_change_rate["data"].shape == (100,)
    assert radar.rotation["data"].shape == (100,)
    assert radar.tilt["data"].shape == (100,)
    assert radar.roll["data"].shape == (100,)
    assert radar.drift["data"].shape == (100,)

    assert_almost_equal(radar.northward_velocity["data"][0], 3.1, 1)
    assert_almost_equal(radar.northward_wind["data"][0], 3.4, 1)
    assert_almost_equal(radar.heading_change_rate["data"][0], 0.45, 1)
    assert_almost_equal(radar.rotation["data"][0], 1.0, 1)
    assert_almost_equal(radar.tilt["data"][0], 1.1, 1)
    assert_almost_equal(radar.roll["data"][0], 1.2, 1)
    assert_almost_equal(radar.drift["data"][0], 1.3, 1)

    assert radar.northward_velocity["units"] == "meters_per_second"
    assert radar.northward_velocity["long_name"] == "platform_northward_velocity"
    assert (
        radar.northward_velocity["comment"]
        == "NS velocity of the platform. Positive is northwards."
    )

    assert radar.heading_change_rate["units"] == "degrees_per_second"
    assert (
        radar.heading_change_rate["long_name"]
        == "platform_heading_angle_rate_of_change"
    )

    assert radar.drift["units"] == "degrees"
    assert radar.drift["standard_name"] == "platform_drift_angle"
    assert radar.drift["long_name"] == "Platform drift angle"


def test_add_field():
    radar = pyart.testing.make_target_radar()
    dic = {"data": np.zeros((360, 50)), "standard_name": "test"}
    radar.add_field("test", dic)
    assert "test" in radar.fields
    assert "data" in radar.fields["test"]
    assert radar.fields["test"]["standard_name"] == "test"


def test_add_field_errors():
    radar = pyart.testing.make_target_radar()

    pytest.raises(ValueError, radar.add_field, "reflectivity", {})

    dic = {"dat": np.zeros((360, 50)), "standard_name": "test"}
    pytest.raises(KeyError, radar.add_field, "test", dic)

    dic = {"data": np.zeros((360, 49)), "standard_name": "test"}
    pytest.raises(ValueError, radar.add_field, "test", dic)


def test_add_field_like():
    radar = pyart.testing.make_target_radar()
    data = np.zeros((360, 50))
    radar.add_field_like("reflectivity", "test", data)
    assert "test" in radar.fields
    assert "data" in radar.fields["test"]
    assert radar.fields["test"]["units"] == "dBZ"


def test_add_field_like_bug():
    # tests for bug where adding a field over-writes 'like' field
    # data/metadata.
    radar = pyart.testing.make_target_radar()
    data = np.ones((360, 50))
    radar.add_field_like("reflectivity", "test", data)
    radar.fields["test"]["units"] = "fake"

    # check field added
    assert radar.fields["test"]["units"] == "fake"
    assert radar.fields["test"]["data"][0, 0] == 1

    # check original field
    assert radar.fields["reflectivity"]["units"] == "dBZ"
    assert radar.fields["reflectivity"]["data"][0, 0] == 0


def test_add_field_like_errors():
    radar = pyart.testing.make_target_radar()
    pytest.raises(ValueError, radar.add_field_like, "foo", "bar", [])


def test_add_filter():
    radar = pyart.io.read(pyart.testing.NEXRAD_ARCHIVE_MSG1_FILE)
    # Add basic filter
    gatefilter = pyart.filters.GateFilter(radar)
    gatefilter.exclude_below("reflectivity", 10.1)

    # Test replace_existing False
    radar.add_filter(gatefilter, replace_existing=False, include_fields=None)
    assert "filtered_velocity" in radar.fields.keys()
    assert "filtered_spectrum_width" in radar.fields.keys()
    assert "filtered_reflectivity" in radar.fields.keys()
    del radar

    # Test replace_existing True
    radar2 = pyart.io.read(pyart.testing.NEXRAD_ARCHIVE_MSG1_FILE)
    # Test replace_existing True
    radar2.add_filter(gatefilter, replace_existing=True, include_fields=None)
    assert len(np.argwhere(radar2.fields["reflectivity"]["data"] <= 10.0)) == 0
    del radar2

    # Testing for error and include_fields
    include_fields_bad = ["foo"]
    replace_existing = False
    radar3 = pyart.io.read(pyart.testing.NEXRAD_ARCHIVE_MSG1_FILE)
    pytest.raises(
        KeyError, radar3.add_filter, gatefilter, replace_existing, include_fields_bad
    )

    include_fields_good = ["reflectivity"]
    radar3.add_filter(gatefilter, replace_existing, include_fields_good)
    assert len(np.argwhere(radar3.fields["filtered_reflectivity"]["data"] <= 10.0)) == 0
    assert len(np.argwhere(radar3.fields["reflectivity"]["data"] <= 10.0)) == 35762
    assert sum(1 for d in radar3.fields.keys() if "filtered" in d) == 1
    del radar3


@pytest.mark.parametrize("level", ["standard", "s", "compact", "c", "full", "f"])
def test_info_levels(level):
    check_info(level)


def test_info_nonstandard():
    # build a non-standard radar object for testing all paths in info
    radar = pyart.testing.make_target_radar()
    radar.fields["reflectivity"]["data"] = [1, 2, 3, 4]
    radar.instrument_parameters = {"foobar": {"data": [1, 2], "bar": "foo"}}
    radar.radar_calibration = {"foobar": {"data": [1, 2], "bar": "foo"}}
    check_info("standard", radar)


def check_info(level, radar=None):
    out = StringIO()
    get_info(level, out, radar)
    # don't check the output, just that something was printed.
    assert len(out.getvalue()) != 0


def get_info(level="standard", out=sys.stdout, radar=None):
    if radar is None:
        radar = pyart.testing.make_target_radar()
    radar.info(level, out)


def test_info_errors():
    pytest.raises(ValueError, check_info, "foo")
