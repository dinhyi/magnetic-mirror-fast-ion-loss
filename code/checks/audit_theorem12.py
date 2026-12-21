"""Independent integral and data checks for Appendix O.8. Read-only.

Run python code/checks/audit_theorem12.py from the repository root.
Does not call the Volterra solver, its heat kernel or the Monte Carlo code.
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

DATA = Path(__file__).resolve().parents[2] / "data" / "flight"


def coefficients(c, n):
    # t = x^3/2 removes the endpoint log in the outer integral.
    nodes, weights = roots_legendre(n)
    x, w = (nodes + 1) / 2, weights / 2
    t, dt = x**3 / 2, 1.5 * x**2 * w
    u, d, k = 1 - 1.98*t, 0.01, 1 + 4*c
    den = k*u - d
    a = 1 - d/u
    g = 2*(u - d)/den
    # The integral of (g(t-h)-g(t))/h is elementary on this track.
    singular = 8*c*d/(k*den)*np.log((k-d)/den)
    h = t[:, None] * x
    rem = np.empty_like(h)
    near = h < 0.002
    z = h[near]
    rem[near] = 1/3 + z/15 + 4*z*z/315
    z = h[~near]
    rem[~near] = sum(2*(2*j+1)*np.exp(-j*(j+1)*z) for j in range(0, 182, 2)) - 1/z
    prev = u[:, None] + 1.98*h
    regular = t*((rem * (2*(prev-d)/(k*prev-d))) @ w)
    bg = (np.log(t)+np.euler_gamma)*g + singular + regular
    scale = a/(4*c+a)
    basis = np.array([g, scale*g, scale*(np.log(c)*g-bg), np.pi**2/(24*c)*a*scale*g])
    return {"K": basis @ (dt*(u-d)), "P": basis @ dt}


def rows(file):
    with (DATA/file).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check():
    logs = rows("log_order.csv")
    assert len(logs) == 56
    results = {}
    for c in (0.25, 1.0):
        fine, coarse = coefficients(c, 320), coefficients(c, 160)
        for key in fine:
            np.testing.assert_allclose(fine[key], coarse[key], rtol=0, atol=1e-10)
            print(c, key, "A B C D", *[f"{v:.12f}" for v in fine[key]])
            results[c, key] = fine[key]
    grid = {}
    for row in logs:
        c, L = float(row["c"]), float(row["L"])
        name = row["weight"]
        target = results[c, name]
        np.testing.assert_allclose(target, [float(row[k]) for k in "ABCD"], rtol=0, atol=1e-10)
        f, off = float(row["full"]), float(row["off"])
        A, B, _, D = target
        cm, dm = L**2*(f-A/L)-B*math.log(L), L**3*(f-off)
        grid[c, L, name, int(row["nodes"])] = np.array([cm, dm])
        np.testing.assert_allclose([cm, dm, dm/D],
                                   [float(row[k]) for k in ("measured_C", "measured_D", "delta_ratio")],
                                   rtol=0, atol=1e-7)
        if row["nodes"] == "1800" and name == "K" and L in (12, 576):
            print(c, L, "measured C, D ratio", cm, dm/D)
    assert len(grid) == 56
    diff = np.max([abs(v-grid[c, L, key, 900]) for (c, L, key, n), v in grid.items()
                   if n == 1800], axis=0)
    print("max mesh differences for C and D", diff)
    assert np.all(diff < [2.4e-5, 1.3e-7])

    selected = {}
    for r in rows("transition_mc.csv"):
        R, length = float(r["R"]), float(r["length"])
        if r["level"] == "2" and 0.25 <= 4*R*length/math.log(R) <= 4:
            assert (R, length) not in selected
            selected[R, length] = r
    assert len(selected) == 22
    for key in ("K", "P"):
        errors = {}
        for r in rows("linear_memory.csv"):
            if r["nodes"] != "960" or r["weight"] != key:
                continue
            point = float(r["R"]), float(r["length"])
            assert point not in errors
            m = float(selected[point][key])
            assert abs(m-float(r["mc"])) < 1e-14
            errors[point] = 100*abs(float(r["full"])/m-1)
        assert errors.keys() == selected.keys()
        avg = np.mean(list(errors.values()))
        print(key, len(errors), "flight points, mean absolute relative error (%)", avg)
        assert round(avg, 4) == {"K": 0.6435, "P": 0.4026}[key]


if __name__ == "__main__":
    check()
