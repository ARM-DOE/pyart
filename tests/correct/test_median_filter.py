"""Tests for median-based filling of masked radar gates."""

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

import pyart


def test_fill_masked_gates_swx_sweep_0_zoom_region():
    """Fill the 15 eligible gates in the sweep 0 plot region with medians."""
    filename = pyart.testing.get_test_data("swx_20120520_0641.nc")
    radar = pyart.io.read(filename)
    field_name = "reflectivity_horizontal"
    original = np.ma.array(radar.fields[field_name]["data"], copy=True)
    original_mask = np.ma.getmaskarray(original)

    corrected_field = pyart.correct.fill_masked_gates(radar, field_name)
    corrected = corrected_field["data"]
    corrected_mask = np.ma.getmaskarray(corrected)
    newly_filled = original_mask & ~corrected_mask

    # Confirm that filling did not alter the source field or mask valid gates.
    assert_array_equal(radar.fields[field_name]["data"].data, original.data)
    assert_array_equal(
        np.ma.getmaskarray(radar.fields[field_name]["data"]), original_mask
    )
    assert not np.any(~original_mask & corrected_mask)

    sweep_slice = radar.get_slice(0)
    x, y, _ = radar.get_gate_x_y_z(0, filter_transitions=False)
    in_plot_region = (
        (x >= -10_000)
        & (x <= 0)
        & (y >= 20_000)
        & (y <= 30_000)
    )
    regional_fills = newly_filled[sweep_slice] & in_plot_region
    fill_locations = np.argwhere(regional_fills)
    assert fill_locations.shape[0] == 15

    original_sweep = original[sweep_slice]
    corrected_sweep = corrected[sweep_slice]
    original_sweep_mask = np.ma.getmaskarray(original_sweep)

    for ray, gate in fill_locations:
        ray, gate = int(ray), int(gate)
        assert 0 < ray < original_sweep.shape[0] - 1
        assert 0 < gate < original_sweep.shape[1] - 1
        window = original_sweep[ray - 1 : ray + 2, gate - 1 : gate + 2]
        neighbor_mask = np.ma.getmaskarray(window).copy()
        neighbor_mask[1, 1] = True
        neighbor_values = window.data[~neighbor_mask]

        assert neighbor_values.size == 8
        assert original_sweep_mask[ray, gate]
        assert_allclose(
            corrected_sweep[ray, gate],
            np.median(neighbor_values),
        )


def test_fill_masked_gates_supports_larger_neighborhood_and_lower_n():
    """Use a 5-by-5 neighborhood when 23 surrounding gates are valid."""
    radar = pyart.testing.make_empty_ppi_radar(5, 5, 1)
    values = np.arange(25, dtype=np.float32).reshape(5, 5)
    mask = np.zeros((5, 5), dtype=bool)
    mask[2, 2] = True
    mask[1, 1] = True
    radar.fields["reflectivity_horizontal"] = {
        "data": np.ma.array(values, mask=mask)
    }

    corrected = pyart.correct.fill_masked_gates(
        radar, "reflectivity_horizontal", n=23, size=5
    )["data"]

    assert not np.ma.getmaskarray(corrected)[2, 2]
    assert_allclose(corrected[2, 2], np.median(values[~mask]))

    strict_corrected = pyart.correct.fill_masked_gates(
        radar, "reflectivity_horizontal", n=24, size=5
    )["data"]
    assert np.ma.getmaskarray(strict_corrected)[2, 2]


def test_fill_masked_gates_swx_size_4_in_sweep_0_zoom_region():
    """Fill sweep 0 gates in the zoom region with 4-by-4 medians."""
    filename = pyart.testing.get_test_data("swx_20120520_0641.nc")
    radar = pyart.io.read(filename)
    field_name = "reflectivity_horizontal"
    original = np.ma.array(radar.fields[field_name]["data"], copy=True)
    corrected = pyart.correct.fill_masked_gates(
        radar, field_name, n=15, size=4
    )["data"]
    newly_filled = np.ma.getmaskarray(original) & ~np.ma.getmaskarray(corrected)

    sweep_slice = radar.get_slice(0)
    x, y, _ = radar.get_gate_x_y_z(0, filter_transitions=False)
    in_plot_region = (
        (x >= -10_000)
        & (x <= 0)
        & (y >= 20_000)
        & (y <= 30_000)
    )
    regional_fills = np.argwhere(newly_filled[sweep_slice] & in_plot_region)
    assert regional_fills.shape[0] == 9

    original_sweep = original[sweep_slice]
    corrected_sweep = corrected[sweep_slice]
    for ray, gate in regional_fills:
        ray, gate = int(ray), int(gate)
        assert 2 <= ray < original_sweep.shape[0] - 1
        assert 2 <= gate < original_sweep.shape[1] - 1
        window = original_sweep[ray - 2 : ray + 2, gate - 2 : gate + 2]
        neighbor_mask = np.ma.getmaskarray(window).copy()
        neighbor_mask[2, 2] = True
        neighbor_values = window.data[~neighbor_mask]

        assert neighbor_values.size == 15
        assert_allclose(
            corrected_sweep[ray, gate],
            np.median(neighbor_values),
        )
