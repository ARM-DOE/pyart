"""Median-filter helpers for correcting radar fields."""

import numpy as np
import numpy.ma as ma
from numpy.lib.stride_tricks import sliding_window_view
from scipy.ndimage import correlate

from ..config import get_metadata


def fill_masked_gates(radar, field, n=None, size=3):
    """Fill masked gates using the median of valid neighboring gates.

    Filling uses a square neighborhood in each sweep, excluding the masked
    gate itself. A gate is filled when at least ``n`` surrounding gates are
    unmasked. For even neighborhood sizes, the target gate is at index
    ``size // 2`` in each dimension, leaving one extra row and column before
    the target. Neighborhoods do not cross sweep boundaries. At sweep or range
    boundaries, fewer neighbors are available.

    Parameters
    ----------
    radar : Radar
        Radar object containing the field to correct.
    field : str
        Name of the field whose masked gates will be filled.
    n : int or None, optional
        Minimum number of valid surrounding gates required to fill a masked
        gate, from 1 through ``size**2 - 1``. If None, it defaults to
        ``size**2 - 1`` (8 for size 3).
    size : int, optional
        Side length of the square neighborhood. Must be at least 2. The
        default is 3.

    Returns
    -------
    corrected_field : dict
        Field dictionary with eligible masked gates filled by the median of
        their neighboring gates. The input field is not modified.

    Raises
    ------
    KeyError
        If ``field`` is not present in ``radar.fields``.
    ValueError
        If ``n`` is not an integer from 1 through ``size**2 - 1``, ``size`` is
        not an integer of at least 2, or the field is not two-dimensional.
    TypeError
        If the field does not contain numeric data.
    """
    if field not in radar.fields:
        raise KeyError(f"Field not available: {field}")
    if (
        isinstance(size, (bool, np.bool_))
        or not isinstance(size, (int, np.integer))
        or size < 2
    ):
        raise ValueError("size must be an integer of at least 2")

    size = int(size)
    neighbor_count = size**2 - 1
    if n is None:
        n = neighbor_count
    elif isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)):
        raise ValueError("n must be an integer")
    if n < 1:
        raise ValueError("n must be at least 1")
    if n > neighbor_count:
        raise ValueError("n cannot exceed the number of surrounding gates")
    n = int(n)

    field_data = ma.asarray(radar.fields[field]["data"])
    if field_data.ndim != 2:
        raise ValueError("Radar field data must be two-dimensional")
    if not np.issubdtype(field_data.dtype, np.number):
        raise TypeError("Radar field data must be numeric")

    # Treat NaNs and infinities as invalid gates as well as masked values.
    if np.issubdtype(field_data.dtype, np.inexact):
        field_data = ma.masked_invalid(field_data, copy=True)
    else:
        field_data = field_data.copy()

    # Promote integer data so the median of an even-sized neighborhood can
    # retain fractional values.
    result_dtype = np.result_type(field_data.dtype, np.float32)
    result = ma.array(field_data, dtype=result_dtype, copy=True)
    original_mask = ma.getmaskarray(field_data)
    center = size // 2
    padding_before = center
    padding_after = size - 1 - center
    neighbor_kernel = np.ones((size, size), dtype=np.uint32)
    neighbor_kernel[center, center] = 0

    for sweep_slice in radar.iter_slice():
        sweep_mask = original_mask[sweep_slice]
        sweep_data = field_data.data[sweep_slice]
        valid_count = correlate(
            (~sweep_mask).astype(np.uint32),
            neighbor_kernel,
            mode="constant",
            cval=0,
        )
        eligible = sweep_mask & (valid_count >= n)
        if not np.any(eligible):
            continue

        pad_width = (
            (padding_before, padding_after),
            (padding_before, padding_after),
        )
        padded_data = np.pad(
            sweep_data, pad_width, mode="constant", constant_values=0
        )
        padded_mask = np.pad(
            sweep_mask, pad_width, mode="constant", constant_values=True
        )
        data_windows = sliding_window_view(padded_data, (size, size))[eligible]
        mask_windows = sliding_window_view(padded_mask, (size, size))[eligible].copy()
        mask_windows[:, center, center] = True
        window_values = np.where(mask_windows, np.nan, data_windows)
        medians = np.nanmedian(window_values, axis=(1, 2))
        rays, gates = np.where(eligible)
        result[sweep_slice.start + rays, gates] = medians

    corrected_name = field if field.startswith("corrected_") else f"corrected_{field}"
    corrected_field = radar.fields[field].copy()
    corrected_field.update(get_metadata(corrected_name))
    corrected_field["data"] = result
    note = (
        f"Masked gates were median-filled when at least {n} surrounding gates in the "
        f"{size}-by-{size} neighborhood were valid."
    )
    if corrected_field.get("comment"):
        corrected_field["comment"] = f"{corrected_field['comment']} {note}"
    else:
        corrected_field["comment"] = note

    return corrected_field
