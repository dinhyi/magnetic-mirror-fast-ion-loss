"""Compare the printed Eqs. (10) and (14) of Mesa Dame et al., PLA 552 (2025).

Use their Table 1 DT coefficients and a shell initially uniform in mu at x=1.
Each reported probability is divided by all injected particles, including
those born in the loss cone. The first row of each series is the initial b.
This computes continuum predictions from the equations, without access to
the authors' implementation. No finite energy diffusion in this check.

q=-log x, alpha=|theta-pi/2|, mu_abs=sin(alpha). Use u=alpha/A(q) or
u=mu_abs/b(q). Integrate the density F per unit u on [0,1], reflected at 0,
absorbed at 1. For F_q = d_u(D F_u + C F), C includes the boundary motion.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded


def coefficients(q, xa, ratio, faces, model):
    x = np.exp(-q)
    y = (xa / x)**2
    b = np.sqrt(1 - (1 - y) / ratio)
    b_rate = y / (ratio * b)
    # nu * dt/dq = Z_perp / (2 Z_parallel) along a slowing shell.
    diffusion = (140.14 + 16.369 * x - 0.5 / x**2) / (2 * (233.33 + 3819.5 * x**3))
    if model == "mu":
        return diffusion * (1 - (faces*b)**2) / b**2, faces * b_rate / b
    width = np.arcsin(b)
    motion = faces * b_rate / (width * np.sqrt(1 - b*b))
    if model == "spherical":
        motion += diffusion * np.tan(faces * width) / width
    elif model != "flat":
        raise ValueError("Unknown angular model")
    return np.full_like(faces, diffusion / width**2), motion


def evolve(xa, ratio, model, n, targets):
    b0 = np.sqrt(1 - (1 - xa**2) / ratio)
    faces = np.arange(1, n + 1) / n
    if model == "mu":
        f = np.full(n, b0)
    else:
        f = n * np.diff(np.sin(np.arcsin(b0) * np.arange(n + 1) / n))
    probabilities = [f.mean()]
    q = 0.
    steps = 0
    for target in targets:
        end = -np.log(target)
        count = max(12, int(np.ceil((end - q) * 3 * n)))
        dt = (end - q) / count
        for _ in range(count):
            weight = 1.0 if steps < 8 else 0.5
            d, c = coefficients(q + weight * dt, xa, ratio, faces, model)
            # Centered face fluxes. Upwind locally when motion dominates.
            right = n * (n * d + np.maximum(c / 2, c - n*d))
            left = n * np.maximum(n * d - c / 2, 0.)
            left[-1] = 2 * n**2 * d[-1]  # F=0 on the face, half-cell spacing
            diag = -left
            diag[1:] -= right[:-1]
            band = np.zeros((3, n))
            band[0, 1:] = -dt * weight * right[:-1]
            band[2, :-1] = -dt * weight * left[:-1]
            band[1] = 1 - dt * weight * diag
            rhs = f + dt * (1 - weight) * diag * f
            rhs[1:] += dt * (1 - weight) * left[:-1] * f[:-1]
            rhs[:-1] += dt * (1 - weight) * right[:-1] * f[1:]
            f = solve_banded((1, 1), band, rhs)
            q += dt
            steps += 1
        q = end
        probabilities.append(f.mean())
    if not np.isfinite(f).all() or np.min(f) < -1e-9 or np.max(np.diff(probabilities)) > 1e-9:
        raise ArithmeticError("Check density or survival monotonicity")
    return np.array(probabilities)


def compare():
    for xa, ratio in [(0.1, 5), (0.3, 5), (0.5, 5), (0.3, 2), (0.3, 50)]:
        targets = sorted(set([x for x in (.8, .6, .4, .3, .2, .15, .12) if x > xa]
                             + [1.01 * xa]), reverse=True)
        for n in [100, 200, 400]:
            mu, polar, flat = [evolve(xa, ratio, m, n, targets)
                               for m in ("mu", "spherical", "flat")]
            for j, speed in enumerate([1.] + targets):
                yield dict(xa=xa, R=ratio, N=n, x=speed, eq10_mu=mu[j],
                           eq10_angle=polar[j], eq14_flat=flat[j],
                           coordinate_difference=abs(mu[j] - polar[j]),
                           difference_percentage_points=100 * (polar[j] - flat[j]))


if __name__ == "__main__":
    rows = list(compare())
    with (Path(__file__).resolve().parents[1] / "data" / "mirror_operator.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        if row["N"] == 400 and row["x"] in (.6, .4, .2):
            print(" ".join(f"{float(v):.7g}" for v in row.values()))
