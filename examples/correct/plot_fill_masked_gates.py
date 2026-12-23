"""
Fill masked radar gates with a neighborhood median
==================================================

This example fills masked gates in a reflectivity field when all 8 gates in
the surrounding 3-by-3 neighborhood are valid. It compares the original and
filled data in a small region of a PPI sweep.
"""

# Author: Py-ART Developers
# License: BSD 3 clause

import matplotlib.pyplot as plt
import numpy as np
from open_radar_data import DATASETS

import pyart

# Read a multi-sweep radar volume with horizontal reflectivity.
filename = DATASETS.fetch("swx_20120520_0641.nc")
radar = pyart.io.read(filename)

field = "reflectivity_horizontal"
filled_field = pyart.correct.fill_masked_gates(radar, field, n=8, size=3)
filled_name = "median_filled_reflectivity_horizontal"
radar.add_field(filled_name, filled_field)

# Compare the original and median-filled data on the first sweep.
display = pyart.graph.RadarDisplay(radar)
fig, axes = plt.subplots(1, 2, figsize=(12, 6), constrained_layout=True)
plot_options = {
    "sweep": 0,
    "vmin": -20,
    "vmax": 70,
    "cmap": "NWSRef",
    "colorbar_flag": False,
    "title_flag": False,
    "raster": True,
}
display.plot_ppi(field, ax=axes[0], **plot_options)
display.plot_ppi(filled_name, ax=axes[1], **plot_options)

axes[0].set_title("Original reflectivity")
axes[1].set_title("Median-filled reflectivity")
for ax in axes:
    ax.set_xlim(-5, 0)
    ax.set_ylim(24, 30)
    ax.set_aspect("equal", adjustable="box")

fig.suptitle("Sweep 0 reflectivity: 3-by-3 neighborhood, n=8")
fig.colorbar(
    display.plots[-1],
    ax=axes,
    label="Reflectivity (dBZ)",
    ticks=np.arange(-20, 71, 10),
    shrink=0.9,
)
plt.show()
