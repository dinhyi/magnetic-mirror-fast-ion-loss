"""Independent local 2-D check of the proposed mirror end-loss spectrum.

Run with Python 3, NumPy, SciPy in the same folder as mirror_endpoint.py.
The steady problem has constant coefficients g, D_EE, nu. X=(E-Phi)/delta,
y=2 R (1-|mu|)/epsilon, delta=D_EE/g, epsilon=delta/Phi, a=g/(4 R Phi nu).
We solve f_XX+f_X+(1/a) d_y[y (1-epsilon*y/(4R)) f_y]=0.

At the true pitch loss boundary X=xb(y) set f=0. At y=0 use regularity,
at X=-12 use zero X derivative, at y=Y use an artificial unit reservoir.
Compare only normalized spectra near the tip. The hypergeometric prediction
does not enter the solve. epsilon=0 denotes the inner limit, not D_EE=0.
This is not a solution for a specific injection distribution or collision model.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import hyp1f1

from mirror_endpoint import predicted_exponent


def solve(a, epsilon, extent, n, mirror_ratio=4.0, left_extent=12.0):
    if epsilon * extent >= 1 or mirror_ratio <= 1:
        raise ValueError("The y interval must stay within the loss boundary chart")
    y = np.expm1(np.linspace(0, np.log1p(extent), n + 1))
    angular = y * (1 - epsilon * y / (4 * mirror_ratio))
    xb = angular / (1 - epsilon * angular)
    slope = (1 - epsilon * y / (2 * mirror_ratio)) / (1 - epsilon * angular)**2
    left = int(np.ceil(np.log1p(left_extent) * n / np.log1p(extent)))
    x = np.r_[-np.expm1(np.linspace(np.log1p(left_extent), 0, left + 1)[:-1]), xb]

    # Diagonal grid points land on the exact absorbing curve.
    j, i = np.nonzero(np.arange(x.size)[None, :] < left + np.arange(n)[:, None])
    ids = np.full((n + 1, x.size), -1, dtype=int)
    rows = np.arange(i.size)
    ids[j, i] = rows
    rhs = np.zeros(i.size)
    diag = np.zeros_like(rhs)
    entries = []

    def add(neighbour, rate):
        diag[:] -= rate
        active = neighbour >= 0
        entries.append((rows[active], neighbour[active], rate[active]))

    # Centered second difference. Exponential fitting of the drift keeps
    # off-diagonal entries positive on the coarsest part of the mesh.
    dx_right = x[i + 1] - x[i]
    dx_left = np.where(i == 0, dx_right, x[i] - x[i - 1])
    dx = (dx_right + dx_left) / 2
    add(ids[j, i + 1], -1 / (dx * np.expm1(-dx_right)))
    add(ids[j, i - 1], np.where(i == 0, 0, 1 / (dx * np.expm1(dx_left))))

    def conductivity(position):
        return position * (1 - epsilon * position / (4 * mirror_ratio)) / a

    hi = (y[j + 1] + y[j]) / 2
    lo = np.where(j == 0, 0, (y[j - 1] + y[j]) / 2)
    upper = conductivity(hi) / ((hi - lo) * (y[j + 1] - y[j]))
    lower = conductivity(lo) / ((hi - lo) * (y[j] - y[j - 1]))
    add(ids[j + 1, i], upper)
    add(ids[j - 1, i], lower)
    rhs[j == n - 1] -= upper[j == n - 1]
    entries.append((rows, rows, diag))
    row, col, val = (np.concatenate(z) for z in zip(*entries))
    matrix = coo_matrix((val, (row, col)), shape=(i.size, i.size)).tocsc()
    f = spsolve(matrix, rhs)
    if not np.isfinite(f).all() or f.min() < -1e-8 or f.max() > 1 + 1e-8:
        raise ArithmeticError("Failed the discrete maximum principle")

    # At X=xb(y), f_y = -xb'(y) f_X. Include both flux components and
    # dy/dX. Estimate the normal derivative via a one-sided X difference.
    j = np.arange(n)
    edge = left + j
    d1, d2 = x[edge] - x[edge - 1], x[edge] - x[edge - 2]
    minus_fx = (d2 * f[ids[j, edge - 1]] / d1 - d1 * f[ids[j, edge - 2]] / d2) / (d2 - d1)
    spectrum = minus_fx * (1 / slope[j] + angular[j] * slope[j] / a)
    return xb[j], spectrum / spectrum[0]


def main():
    results = []
    for a in (0.25, 0.7):
        for extent, n in ((24, 120), (96, 160), (384, 200), (384, 400)):
            # Keep the reservoir at the same physical angle while delta shrinks.
            epsilon = 0.3 / extent
            x, ratio = solve(a, epsilon, extent, n)
            sample = np.array([0.25, 1., 2., 4.])
            measured = np.interp(sample, x, ratio)
            prediction = hyp1f1(-predicted_exponent(a), 1, -sample)
            error = np.abs(measured / prediction - 1)
            print(f"a={a} Y={extent:3} N={n:3} eps={epsilon:.6g} max error={error.max():.3%}")
            for point, value, model, err in zip(sample, measured, prediction, error):
                results.append(dict(a=a, Y=extent, N=n, epsilon=epsilon, X=point,
                                    normalized_flux=value, prediction=model, relative_error=err))
    with (Path(__file__).resolve().parents[1] / "data" / "mirror_diffusion.csv").open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
