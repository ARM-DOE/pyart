"""
==========================================
Plot Halo Photonics Lidar Data with Py-ART
==========================================

Read Halo Photonics Doppler lidar data from an HPL file with xradar, wrap the
resulting ``DataTree`` with Py-ART's xradar bridge, and plot each elevation
sweep with :class:`pyart.graph.RadarDisplay`.

Adapted from xradar's `Halo Photonics example
<https://github.com/openradar/xradar/blob/main/docs/notebooks/HaloPhotonics.md>`_.
HPL files do not include the lidar site coordinates, so the latitude and
longitude below are supplied when opening the file. Replace these coordinates
and the altitude with the values for another lidar site.

"""

# Author: Py-ART developers
# License: BSD 3 clause

import matplotlib.pyplot as plt
import xradar as xd
from open_radar_data import DATASETS

import pyart

# Open the Halo Photonics HPL file with xradar. With no sweep argument,
# open_hpl_datatree reads all the sweeps in the file.
filename = DATASETS.fetch("User1_184_20240601_013257.hpl")
tree = xd.io.open_hpl_datatree(
    filename,
    latitude=41.24276244459537,
    longitude=-70.1070364814594,
    altitude=0.0,
)

# Attach Py-ART's Radar interface to the xradar DataTree.
radar = tree.pyart.to_radar(scan_type="ppi")

# Plot the mean Doppler velocity for each elevation sweep. The HPL example
# contains nine sweeps; determine the layout from the file for flexibility.
ncols = 3
nrows = (radar.nsweeps + ncols - 1) // ncols
fig, axes = plt.subplots(nrows, ncols, figsize=(12, 3.5 * nrows), squeeze=False)
display = pyart.graph.RadarDisplay(radar)

for sweep, ax in enumerate(axes.flat):
    if sweep >= radar.nsweeps:
        ax.set_visible(False)
        continue

    fixed_angle = radar.fixed_angle["data"][sweep]
    display.plot_ppi(
        "mean_doppler_velocity",
        sweep=sweep,
        vmin=-20,
        vmax=20,
        cmap="balance",
        title=f"{fixed_angle:.1f} degree scan",
        # The bridge supplies gate-center coordinates. Keep all rays aligned
        # with those coordinates and let Matplotlib infer the cell edges.
        edges=False,
        filter_transitions=False,
        shading="auto",
        ax=ax,
    )
    # Py-ART's PPI axes are in kilometers (the xradar example uses meters).
    ax.set_xlim([-4, 1])
    ax.set_ylim([-4, 0])

fig.tight_layout()
plt.show()
