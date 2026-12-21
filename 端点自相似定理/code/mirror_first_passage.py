"""Spherical versus flat angular diffusion in a square-well mirror.

Run with python -B mirror_first_passage.py (NumPy and SciPy required).
The adjacent mirror_operator.py supplies the Table 1 DT survival solver.
The terminal-spectrum calculation below uses a separate log-angle mesh.
It solves both angular PDEs and checks an exact Legendre-polynomial solution.
No fitted exponent enters either solver. Energy diffusion is omitted.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import hyperu, pbdv

from mirror_operator import evolve


def angular_solution(model, a, n, exact=False):
    """Return loss densities per unit E/Phi, at successive decades in E/Phi-1.

    Theta runs from the loss-cone half-angle h to pi/2. At the equator we
    reflect. The spherical density is per |mu|, the flat density per theta.
    For the regular cases both start uniformly in |mu| among initially
    trapped particles, E0=2 Phi. For the exact case f=1-(E/Phi)P2(mu)
    without renormalizing the initial mass on the half interval.
    """
    if model not in ("sphere", "flat") or (exact and model != "sphere"):
        raise ValueError("Invalid operator for this test")
    ratio = 1.5 if exact else 4.
    equator = np.pi / 2
    y = np.arange(1, n + 1) / n
    h0 = np.arcsin(np.sqrt(0.5 / ratio))
    theta0 = equator * np.exp((y - 1) * np.log(equator / h0))
    f = np.full(n, 1 / np.cos(h0))
    if model == "flat":
        f *= np.sin(theta0)
    if exact:
        f = 2 - 3 * np.cos(theta0)**2

    steps_per_decade = n // 3
    dq = np.log(10.) / steps_per_decade
    fluxes = []
    for step in range(6 * steps_per_decade + 1):
        # q=-log(gap), gap=E/Phi-1. The exact test uses g=6*nu*E.
        gap = np.exp(-step * dq)
        inv_drag = 1 / (6 * (1 + gap)) if exact else 1 / (4 * ratio * a)
        h = np.arcsin(np.sqrt(gap / ((1 + gap) * ratio)))
        width = np.log(equator / h)
        width_q = np.tan(h) / (2 * h * (1 + gap))
        theta = equator * np.exp((y - 1) * width)
        diffusion = gap * inv_drag / theta**2
        geometry = theta / np.tan(theta) if model == "sphere" else 0.
        second = diffusion * (n / width)**2
        first = (diffusion * (geometry - 1) + (y - 1) * width_q) * n / (2 * width)
        matrix = np.zeros((3, n))
        matrix[0, 1:] = second[:-1] + first[:-1]
        matrix[1] = -2 * second
        matrix[2, :-1] = second[1:] - first[1:]
        matrix[2, -2] = 2 * second[-1]
        if step:
            weight = 1. if step <= 6 else 0.5
            lhs = -weight * dq * matrix
            lhs[1] += 1
            rhs = f + (1 - weight) * dq * previous[1] * f
            rhs[:-1] += (1 - weight) * dq * previous[0, 1:] * f[1:]
            rhs[1:] += (1 - weight) * dq * previous[2, :-1] * f[:-1]
            f = solve_banded((1, 1), lhs, rhs)
        previous = matrix
        if step and step % steps_per_decade == 0:
            derivative = n * (2 * f[0] - 0.5 * f[1]) / (h * width)
            measure = np.sin(h) if model == "sphere" else 1.
            fluxes.append(inv_drag * measure * derivative)
    if not np.all(np.isfinite(fluxes)) or min(fluxes) <= 0:
        raise ArithmeticError("Non-positive flux")
    return np.asarray(fluxes)


def spectra():
    for n in (300, 600, 1200):
        gap = 10.**(-np.arange(1, 7))
        b = np.sqrt((1 + 2 / (1 + gap)) / 3)
        # Integral over 0<mu<b is (E/Phi)*b^3.
        expected = b * gap / (3 * (1 + gap))
        error = abs(angular_solution("sphere", 1., n, exact=True) / expected - 1)
        print(f"Legendre check: n={n}, maximum relative flux error {max(error):.4g}")
        for a in (0.05, 0.25, 0.7, 1.):
            for model in ("sphere", "flat"):
                flux = angular_solution(model, a, n)
                if model == "sphere":
                    exponent = brentq(lambda r: hyperu(-r, 1, a), 0, 1.1)
                else:
                    # Equivalent zero condition U(-r, 3/2, a)=0.
                    exponent = brentq(lambda r: pbdv(1 + 2*r, np.sqrt(2*a))[0], 0, 1)
                slopes = -np.diff(np.log10(flux))
                yield dict(a=a, model=model, n=n, predicted=exponent,
                           slope_1e4_to_1e5=slopes[-2], slope_1e5_to_1e6=slopes[-1],
                           flux_gap_1e_minus_5=flux[-2], flux_gap_1e_minus_6=flux[-1])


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
    for name, generate in [("mirror_slope_comparison", spectra), ("mirror_energy_budget", energy_budget)]:
        rows = list(generate())
        path = Path(__file__).resolve().parents[1] / "data" / (name + ".csv")
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
        print(path.name, len(rows))
