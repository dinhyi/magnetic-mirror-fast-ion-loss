"""Spherical versus flat angular diffusion in a square-well mirror.

Run with python -B mirror_first_passage.py (NumPy and SciPy required).
The adjacent mirror_operator.py supplies the Table 1 DT survival solver.
Energy diffusion is omitted.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from mirror_operator import evolve


def energy_budget():
    """First-crossing energy in the midplane, divided by all birth energy.

    The initial loss cone is excluded from the numerator. Along x decreasing
    from 1 to x_min, the integrated energy is integral x^2 dS(x), with
    increasing integration limits x_min to 1. Use integration by parts.
    """
    for n in (100, 200, 400, 800):
        # Quadratic clustering near x=1 resolves the initial absorption layer.
        x = 1 - 0.8 * np.linspace(0, 1, n + 1)**2
        for model in ("spherical", "mu", "flat"):
            survival = evolve(0.1, 5, model, n, x[1:])
            energy = survival[0] - x[-1]**2 * survival[-1] + simpson(2*x*survival, x=x)
            yield dict(model=model, n=n, x_min=0.2, initial=survival[0],
                       still_confined=survival[-1], lost_during_slowing=survival[0]-survival[-1],
                       midplane_energy_fraction=energy)


if __name__ == "__main__":
    rows = list(energy_budget())
    path = Path(__file__).resolve().parents[1] / "data" / "mirror_energy_budget.csv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(path.name, len(rows))
