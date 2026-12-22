"""Checks for Theorems 4 and 6, independent of solvers and fitting routines.

Run with Python 3 and NumPy. Pass --symbolic for the optional SymPy checks.
Reads the archived CSV rows. Does not repeat simulations or spectral solves.
"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data" / "flight"


def rows(name):
    with (DATA / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        return [{k: v if k == "source" else float(v) for k, v in r.items()}
                for r in csv.DictReader(stream)]


def check_transition():
    """Integrate (27) analytically after substituting x=u-d."""
    d, T = 0.01, 0.25
    H = 1 - d
    table = rows("transition8")
    assert len(table) == 12 and len({(r["R"], r["q"]) for r in table}) == 12
    errors = []
    for r in table:
        L, Y = math.log(r["R"]), r["length"] * r["R"]
        np.testing.assert_allclose(4 * Y / L, r["q"], rtol=1e-13)
        A = L + 4 * Y
        b = 4 * Y * d / A
        int0 = H - b * math.log1p(H / b)
        int1 = H**2 / 2 - b * int0
        for field, integral in [("P", int0), ("K", int1)]:
            value = 2 * T * integral / (H * A)
            errors.append(abs(value - r[field + "_leading"]))
            np.testing.assert_allclose(r[field] / r[field + "_leading"],
                                       r[field + "_over_leading"], rtol=1e-13)
        if r["R"] == 1e8:
            print(f'T4 q={r["q"]:4.2f}  K/K0={r["K_over_leading"]:.8g}  '
                  f'parallel={r["parallel_fraction"]:.8g}')
    # Archived adaptive quadrature used the default absolute tolerance.
    assert max(errors) < 1e-11
    print(f"T4 12 rows, max absolute difference in P0,K0 = {max(errors):.3g}")


def intercept(R, y, se):
    """Evaluate weighted quadratic fit at 1/R=0 via its six data weights."""
    x = 16 / R
    design = np.column_stack((np.ones_like(x), x, x*x))
    Q, U = np.linalg.qr(design / se[:, None])
    weights = (Q @ np.linalg.solve(U.T, [1.0, 0.0, 0.0])) / se
    np.testing.assert_allclose(weights @ design, [1, 0, 0], atol=2e-13)
    return weights @ y, np.linalg.norm(weights * se)


def check_second():
    """Reconstruct the number and kinetic energy deficits from P,K and C."""
    fourier, laplace = rows("second_fourier"), rows("second_laplace")
    summary = rows("second_summary")
    d, T = 0.01, 0.5
    H = 1 - d
    diffs = []
    for length, source in [(0.1, "mc_fine"), (0.25, "mc_fine"),
                           (0.6, "mc_return_fine"), (0.6, "mc_return_check")]:
        sample = sorted((r for r in rows("second_" + source)
                         if r["length"] == length), key=lambda r: r["R"])
        assert all((r["T"], r["d"], r["kappa"]) == (T, d, 1) for r in sample)

        def column(key):
            return np.array([r[key] for r in sample])

        R = column("R")
        np.testing.assert_array_equal(R, 16 * 2**np.arange(6))
        f = max((r for r in fourier if r["length"] == length),
                key=lambda r: r["q_max"])
        a = max((r for r in laplace if r["length"] == length),
                key=lambda r: r["legendre"])
        ref, = [r for r in summary if (r["length"], r["source"]) == (length, source)]
        diffs.append([abs(a["B"]-f["B_energy"]), abs(a["P2"]-f["B_number"])])
        np.testing.assert_allclose(column("pair") - column("deficit"),
                                   column("overlap"), rtol=1e-10, atol=2e-14)
        if length > T:
            np.testing.assert_allclose(column("pair"), column("same_section"), atol=1e-14)
            np.testing.assert_allclose(a["same_section"], a["B"], atol=1e-14)
        factor = T / (2 * length * H)
        C = factor * (H**2/2 - d*H - d**2 * math.log(d))
        P1 = factor * (H + d * math.log(d))
        for key, c, coef, lead, deficit in [
                ("K", C, "B", "C", "deficit"), ("P", P1, "P2", "P1", "P_deficit")]:
            np.testing.assert_allclose(column(lead), c, rtol=1e-12)
            np.testing.assert_allclose(a[lead], c, rtol=1e-12)
            # K and P were reconstructed using the archived quadrature for c.
            # Reuse that rounded column here to avoid amplifying its error by R.
            y = (column(lead)/R - column(key))*R**2
            se = column(key+"_se")*R**2
            np.testing.assert_allclose(y, column(deficit), atol=2e-12, rtol=1e-12)
            np.testing.assert_allclose(se, column(deficit+"_se"), rtol=1e-12)
            fit, err = intercept(R, y, se)
            np.testing.assert_allclose([fit, err],
                                       [ref[deficit+"_quad"], ref[deficit+"_quad_se"]],
                                       atol=2e-12, rtol=1e-11)
            print(f'T6 l={length:.2f} dt={sample[0]["dt"]:.5f} {key} '
                  f'B={a[coef]:.11g}  intercept={fit:.11g} +/- {err:.6g} '
                  f'({(fit-a[coef])/err:+.3f} se)')
    worst = np.max(diffs, axis=0)
    assert worst[0] < 1.82e-12 and worst[1] < 5.26e-12
    print("T6 max absolute Fourier vs Laplace differences (energy, number):", worst)


def check_symbolic():
    import sympy as sp

    m, r, k, kp, eps = sp.symbols("m r k kp eps")
    def equal(lhs, rhs):
        remainder = sp.factor(lhs - rhs)
        if remainder != 0:
            raise AssertionError(remainder)

    def generator_ratio(log_f):
        return (kp * log_f.diff(k) - m/k * log_f.diff(r) - 2*m*log_f.diff(m)
                + (1-m*m) * (log_f.diff(m, 2) + log_f.diff(m)**2))

    a = eps + k*r
    z = (1-m*m)/(2*a)
    equal(generator_ratio(-sp.log(a) - z/2),
          kp*r/a*(z/2-1) + ((3*m+1)*z - m*z*z)/(1+m))
    A, X = eps + 2*k*r, 1-m
    equal(generator_ratio(-sp.log(A) - X/A), X**2/A**2 + 2*kp*r/A*(X/A-1))
    R, b, zeta, phi, dphi, u, c = sp.symbols("R b zeta phi dphi u c")
    y = R*(1-m*m)/(zeta+b)
    h1, h2 = -phi/y, phi/y**2-dphi/y
    equal((1-m*m)*(h2*y.diff(m)**2+h1*y.diff(m, 2))-2*m*h1*y.diff(m),
          2*phi - 4*R*m*m*dphi/(zeta+b))
    equal(u*zeta*h1*y.diff(zeta)*(-c*(1-zeta)/u),
          -c*(1-zeta)*zeta*phi/(zeta+b))
    h, g, b1, b2, V = sp.symbols("h expG b1 b2 V")
    matrix = sp.diag(g**2, 2*h*g**2, 2*h*g**2, 2*(V+h*(b1**2+b2**2)))
    matrix[1, 3] = matrix[3, 1] = 2*h*g*b1
    matrix[2, 3] = matrix[3, 2] = 2*h*g*b2
    equal(matrix.det(), 8*g**6*h**2*V)
    print("D.2, D.3, D.5 (angle and time), G.2: five symbolic identities passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbolic", action="store_true", help="also use SymPy")
    args = parser.parse_args()
    check_transition()
    check_second()
    if args.symbolic:
        check_symbolic()
