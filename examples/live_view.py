#!/usr/bin/env python3
"""Draw the surface while BEACH computes it.

BEACH starts this program as the last rank of its MPI job, because live_view.toml names it
in [export.programs.viewer]::

    mpirun -n 3 beach live_view.toml

It needs the Python package of CoToCoA (built with the MPI of BEACH, from the commit that
docs/guide/LiveData.md names), numpy, and matplotlib.
"""

from __future__ import annotations

import sys
from pathlib import Path

import cotocoa
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402 (after choosing the backend)
import numpy as np  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

directory = Path(sys.argv[1])
directory.mkdir(parents=True, exist_ok=True)
app = cotocoa.App("viewer")


@app.each("surface")
def draw(frame):
    """The charge density of the elements, from the vertices in their rows."""
    triangles = np.stack(
        [np.stack([frame.column(f"x{v}"), frame.column(f"y{v}")], axis=1) for v in (1, 2, 3)], axis=1
    )
    density = frame.column("charge_density") * 1.0e9
    fig, ax = plt.subplots()
    faces = ax.add_collection(PolyCollection(triangles, array=density, cmap="Blues_r"))
    fig.colorbar(faces, label="charge density [nC/m²]")
    ax.set(xlabel="x [m]", ylabel="y [m]", title=f"batch {frame.step}", aspect="equal")
    ax.autoscale_view()
    fig.savefig(directory / f"surface_{frame.step:05d}.png")
    plt.close(fig)


@app.register
class LowestPotential:
    """The lowest potential of every batch, drawn at the end."""

    def __init__(self):
        self.batches, self.volts = [], []

    @app.on("lowest")
    def add(self, frame):
        self.batches.append(frame.step)
        self.volts.append(frame.array[0])

    def finish(self):
        fig, ax = plt.subplots()
        ax.plot(self.batches, self.volts)
        ax.set(xlabel="batch", ylabel="lowest surface potential [V]")
        fig.savefig(directory / "lowest_potential.png")


app.run()
