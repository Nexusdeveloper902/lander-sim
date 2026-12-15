"""Shared plot style: one palette, recessive grid, titled axes with units."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .params import ROOT  # noqa: E402

# categorical slots in fixed order (validated colour-blind-safe order, light background)
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK = "#191919"
INK2 = "#666666"
LIMIT = "#ec4647"      # hard limits / failure
GRID = "#e6e6e6"


def setup():
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 150, "font.size": 10,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "axes.titlesize": 11,
        "axes.titleweight": "bold", "axes.grid": True, "grid.color": GRID,
        "grid.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": INK2, "ytick.color": INK2, "lines.linewidth": 2.0,
        "legend.frameon": False, "figure.constrained_layout.use": True,
    })


def outdir(sim):
    d = ROOT / "plots" / sim
    d.mkdir(parents=True, exist_ok=True)
    return d


def save(fig, sim, name):
    path = Path(outdir(sim)) / name
    fig.savefig(path)
    plt.close(fig)
    return path
