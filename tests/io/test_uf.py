"""Unit tests for Py-ART's io/uf.py and io/uffile.py modules."""

import struct
from datetime import datetime

try:
    from StringIO import StringIO
except ImportError:
    from io import BytesIO as StringIO

import numpy as np
import pytest
from numpy.testing import assert_almost_equal

import pyart
from pyart.io.uffile import (
    UF_DATA_HEADER,
    UF_FIELD_HEADER,
    UF_FIELD_POSITION,
    UF_MANDATORY_HEADER,
    UFFile,
    UFRay,
)

radar = pyart.io.read_uf(pyart.testing.UF_FILE, file_field_names=True)


def test_time():
    assert radar.time["units"] == "seconds since 2011-05-20T10:54:16Z"
    assert_almost_equal(radar.time["data"][0], 0)


def test_range():
    assert np.allclose(radar.range["data"], np.arange(667) * 60 + 30)
    assert radar.range["meters_to_center_of_first_gate"] == 30
    assert radar.range["meters_between_gates"] == 60


def test_lat_lon_alt():
    assert_almost_equal(radar.latitude["data"], 36.49, 2)
    assert_almost_equal(radar.longitude["data"], -97.59, 2)
    assert_almost_equal(radar.altitude["data"], 214)


def test_sweep_start_ray_index():
    assert np.allclose(radar.sweep_start_ray_index["data"], np.array([0]))


def test_sweep_end_ray_index():
    assert np.allclose(radar.sweep_end_ray_index["data"], np.array([0]))


def test_sweep_number():
    assert np.allclose(radar.sweep_number["data"], np.array([0]))


def test_scan_type_ppi():
    assert radar.scan_type == "ppi"


def test_sweep_mode():
    assert radar.sweep_mode["data"].dtype.char == "S"
    assert radar.sweep_mode["data"] == np.array([b"azimuth_surveillance"])


def test_fixed_angle():
    assert np.allclose(radar.fixed_angle["data"], np.array([0.5]))


def test_elevation():
    assert np.allclose(radar.elevation["data"], np.array([0.484375]))


def test_azimuth():
    assert np.allclose(radar.azimuth["data"], np.array([359.9375]))


fields = {
    "CZ": 0.0,
    "DR": 0.0,
    "DZ": -6.0499999999999998,
    "HC": 1.0,
    "KD": 0.0,
    "PH": 90.0,
    "RH": 1.0,
    "SQ": 1.0,
    "SW": 0.01,
    "VR": 0.0,
    "ZD": 0.0,
    "ZT": -6.0499999999999998,
}


@pytest.mark.parametrize("field, field_value", fields.items(), ids=list(fields.keys()))
def test_fields(field, field_value):
    check_field(field, field_value)


def check_field(field, value):
    assert_almost_equal(radar.fields[field]["data"][0, 0], value)


def test_raises_ioerror():
    fake_bad_file = StringIO(b"XXXXXXXX")
    pytest.raises(IOError, pyart.io.read_uf, fake_bad_file)


def test_read_fileobj():
    fh = open(pyart.testing.UF_FILE, "rb")
    pyart.io.read_uf(fh)
    fh.close()


def test_instrument_parameters():
    # Test that instrument parameters exist.
    assert radar.scan_rate is not None
    assert "pulse_width" in radar.instrument_parameters
    assert "radar_beam_width_h" in radar.instrument_parameters
    assert "radar_beam_width_v" in radar.instrument_parameters
    assert "radar_receiver_bandwidth" in radar.instrument_parameters
    assert "polarization_mode" in radar.instrument_parameters
    assert "frequency" in radar.instrument_parameters
    assert "prt" in radar.instrument_parameters
    assert "nyquist_velocity" in radar.instrument_parameters


def test_nyquist_vel():
    # No ray has a Nyquist value: return None.
    ufile = UFFile(pyart.testing.UF_FILE)
    try:
        for header in ufile.rays[0].field_headers:
            header.pop("nyquist", None)

        assert ufile.get_nyquists() is None
    finally:
        ufile.close()

    # One ray has a value and the other does not: return a masked array.
    ufile = UFFile(pyart.testing.UF_FILE)
    try:
        original = ufile.get_nyquists()
        assert original is not None
        assert not np.ma.getmaskarray(original)[0]
        expected = original[0]

        ray = UFRay(ufile.rays[0]._buf)
        for header in ray.field_headers:
            header.pop("nyquist", None)

        ufile.rays.append(ray)
        ufile.nrays = len(ufile.rays)

        result = ufile.get_nyquists()

        assert result is not None
        np.testing.assert_array_equal(np.ma.getmaskarray(result), [False, True])
        np.testing.assert_allclose(result[0], expected)
    finally:
        ufile.close()


def test_datetime():
    ufile = UFFile(pyart.testing.UF_FILE)
    ray = ufile.rays[0]
    assert ray.get_datetime() == datetime(2011, 5, 20, 10, 54, 16)

    # Test case where midnight is incorrectly represented as 24:00:00.
    ray.mandatory_header["hour"] = 24
    ray.mandatory_header["minute"] = 0
    ray.mandatory_header["second"] = 0
    assert ray.get_datetime() == datetime(2011, 5, 21, 0, 0, 0)


def test_polarization():
    ufile = UFFile(pyart.testing.UF_FILE)
    ufile.rays[0].field_headers[0]["polarization"] = 99
    assert ufile.get_sweep_polarizations()[0] == "elliptical"


def test_frequency():
    ufile = UFFile(pyart.testing.UF_FILE)
    filemetadata = pyart.config.FileMetadata("uf")

    ip = pyart.io.uf._get_instrument_parameters(ufile, filemetadata)
    assert "frequency" in ip
    assert_almost_equal(ip["frequency"]["data"][0], 9.69026150e09, -3)

    # An invalid wavelength should throw a warning.
    ufile.rays[0].field_headers[0]["wavelength_cm"] = 0
    pytest.warns(
        UserWarning, pyart.io.uf._get_instrument_parameters, ufile, filemetadata
    )


def test_scan_type_uf():
    ufile = UFFile(pyart.testing.UF_FILE)
    ufray = ufile.rays[0]

    scan_type = pyart.io.uf._get_scan_type(ufray)
    assert scan_type == "ppi"

    # An invalid scan mode should throw a warning.
    ufray.mandatory_header["sweep_mode"] = 99
    pytest.warns(UserWarning, pyart.io.uf._get_scan_type, ufray)


def test_skip_field():
    test_radar = pyart.io.read_uf(
        pyart.testing.UF_FILE, exclude_fields=["DZ"], file_field_names=True
    )
    assert "DZ" not in test_radar.fields.keys()


def test_range_start_nonzero():
    radar = pyart.io.read_uf(pyart.testing.UF_FILE)
    radar.range["meters_to_center_of_first_gate"] += 1500.0
    in_mem = StringIO()
    pyart.io.write_uf(in_mem, radar)

    in_mem.seek(0)
    radar2 = pyart.io.read_uf(in_mem)
    assert_almost_equal(radar2.range["meters_to_center_of_first_gate"], 1530)
    assert_almost_equal(radar2.range["data"][0], 1530)


# Helpers and regression test for fields that vary between rays.


def _pack_uf_structure(structure, values):
    """Pack a UF structure, defaulting unspecified values to zero or blanks."""
    fmt = ">" + "".join(field_format for _, field_format in structure)
    packed_values = []

    for name, field_format in structure:
        default = b"" if field_format.endswith("s") else 0
        packed_values.append(values.get(name, default))

    return struct.pack(fmt, *packed_values)


def _make_uf_record(source_radar, ray_index, field_names, nbins, scale, missing):
    """Create one unpadded UF record from a ray in a test Radar object.

    The fields share a range start and gate spacing. Each field's data is
    encoded as signed 16-bit integers using the supplied scale and missing
    value.
    """
    mandatory_size = struct.calcsize(
        ">" + "".join(fmt for _, fmt in UF_MANDATORY_HEADER)
    )
    data_header_size = struct.calcsize(">" + "".join(fmt for _, fmt in UF_DATA_HEADER))
    position_size = struct.calcsize(">" + "".join(fmt for _, fmt in UF_FIELD_POSITION))
    field_header_size = struct.calcsize(
        ">" + "".join(fmt for _, fmt in UF_FIELD_HEADER)
    )

    nfields = len(field_names)

    # Reserve the mandatory header, data header, and field position entries.
    # Field headers and their data are appended after this region.
    record = bytearray(mandatory_size + data_header_size + nfields * position_size)
    positions = []

    for field_name in field_names:
        # UF offsets are one-based and measured in 16-bit words.
        field_header_offset = len(record) // 2 + 1
        data_offset = (len(record) + field_header_size) // 2 + 1

        field_header = {
            "data_offset": data_offset,
            "scale_factor": scale,
            "range_start_km": 0,
            "range_start_m": 0,
            "range_spacing_m": 1000,
            "nbins": nbins,
            "pulse_width_m": 150,
            "beam_width_h": 64,
            "beam_width_v": 64,
            "bandwidth": 16,
            "polarization": 0,
            "wavelength_cm": 640,
            "sample_size": 1,
            "prt_ms": 1000,
            "bits_per_bin": 16,
        }
        record.extend(_pack_uf_structure(UF_FIELD_HEADER, field_header))

        values = np.ma.asarray(
            source_radar.fields[field_name]["data"][ray_index, :nbins]
        )
        mask = np.ma.getmaskarray(values)

        # Encode masked source values with this ray's UF missing-data value.
        raw = np.rint(values.filled(0) * scale).astype(np.int16)
        raw[mask] = missing
        record.extend(raw.astype(">i2").tobytes())

        positions.append(
            {
                "data_type": field_name.encode("ascii"),
                "offset_field_header": field_header_offset,
            }
        )

    assert len(record) % 2 == 0

    mandatory_header = {
        "uf_string": b"UF",
        "record_length": len(record) // 2,
        "offset_optional_header": 0,
        "offset_local_use_header": 0,
        "offset_data_header": mandatory_size // 2 + 1,
        "record_number": ray_index + 1,
        "volume_number": 1,
        "ray_number": ray_index + 1,
        "ray_record_number": 1,
        "sweep_number": 1,
        "radar_name": b"TEST",
        "site_name": b"TEST",
        "year": 2020,
        "month": 1,
        "day": 1,
        "hour": 0,
        "minute": 0,
        "second": ray_index,
        "time_zone": b"UT",
        "azimuth": ray_index * 64,
        "elevation": 64,
        "sweep_mode": 1,
        "fixed_angle": 64,
        "sweep_rate": 64,
        "missing_data_value": missing,
    }

    data_header = {
        "ray_nfields": nfields,
        "ray_nrecords": 1,
        "record_nfields": nfields,
    }

    record[:mandatory_size] = _pack_uf_structure(UF_MANDATORY_HEADER, mandatory_header)

    data_header_start = mandatory_size
    positions_start = data_header_start + data_header_size
    record[data_header_start:positions_start] = _pack_uf_structure(
        UF_DATA_HEADER, data_header
    )

    for index, position in enumerate(positions):
        start = positions_start + index * position_size
        record[start : start + position_size] = _pack_uf_structure(
            UF_FIELD_POSITION, position
        )

    return bytes(record)


@pytest.fixture
def variable_field_uf():
    """Return synthetic UF bytes and the Radar used as the expected result."""
    source_radar = pyart.testing.make_empty_ppi_radar(
        ngates=4,
        rays_per_sweep=3,
        nsweeps=1,
    )

    # Masks cover both explicitly missing UF values and gates or fields that
    # are absent from a given ray.
    source_radar.add_field(
        "DZ",
        {
            "data": np.ma.array(
                [
                    [1.0, 2.0, 0.0, 0.0],
                    [3.0, 0.0, 5.0, 0.0],
                    [0.0, 0.0, 0.0, 0.0],
                ],
                mask=[
                    [False, False, True, True],
                    [False, True, False, True],
                    [True, True, True, True],
                ],
            )
        },
    )

    source_radar.add_field(
        "VR",
        {
            "data": np.ma.array(
                [
                    [10.0, 11.0, 0.0, 0.0],
                    [12.0, 13.0, 14.0, 0.0],
                    [15.0, 16.0, 17.0, 18.0],
                ],
                mask=[
                    [False, False, True, True],
                    [False, False, False, True],
                    [False, False, False, False],
                ],
            )
        },
    )

    source_radar.add_field(
        "SW",
        {
            "data": np.ma.array(
                [
                    [0.0, 0.0, 0.0, 0.0],
                    [0.0, 0.0, 0.0, 0.0],
                    [1.0, 2.0, 3.0, 4.0],
                ],
                mask=[
                    [True, True, True, True],
                    [True, True, True, True],
                    [False, False, False, False],
                ],
            )
        },
    )

    # Ray 1 reverses the order of DZ and VR.
    # Ray 2 omits DZ, introduces SW, and has more gates than ray 0.
    # Scale factors and missing-data values also vary by ray.
    records = [
        _make_uf_record(
            source_radar, 0, ["DZ", "VR"], nbins=2, scale=10, missing=-9999
        ),
        _make_uf_record(
            source_radar, 1, ["VR", "DZ"], nbins=3, scale=20, missing=-8888
        ),
        _make_uf_record(source_radar, 2, ["VR", "SW"], nbins=4, scale=5, missing=-7777),
    ]

    return b"".join(records), source_radar


def test_read_uf_variable_fields_and_gate_counts(variable_field_uf):
    uf_bytes, expected_radar = variable_field_uf

    # Check the low-level file-wide field union and gate count.
    ufile = UFFile(StringIO(uf_bytes))
    try:
        assert ufile.nrays == 3
        assert ufile.field_names == [b"DZ", b"VR", b"SW"]
        assert ufile.ngates == 4
    finally:
        ufile.close()

    # Preserve the UF codes rather than relying on the configured mapping.
    actual_radar = pyart.io.read_uf(
        StringIO(uf_bytes),
        file_field_names=True,
    )

    assert actual_radar.nrays == 3
    assert actual_radar.ngates == 4
    assert set(actual_radar.fields) == {"DZ", "VR", "SW"}

    for name in ("DZ", "VR", "SW"):
        actual = np.ma.asarray(actual_radar.fields[name]["data"])
        expected = expected_radar.fields[name]["data"]

        assert actual.shape == (3, 4)
        np.testing.assert_array_equal(
            np.ma.getmaskarray(actual),
            np.ma.getmaskarray(expected),
        )
        np.testing.assert_allclose(
            actual.filled(np.nan),
            expected.filled(np.nan),
            equal_nan=True,
        )

    # The shared range coordinate must match the padded field arrays.
    np.testing.assert_allclose(
        actual_radar.range["data"],
        [500.0, 1500.0, 2500.0, 3500.0],
    )
