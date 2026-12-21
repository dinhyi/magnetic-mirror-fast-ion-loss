"""Test the endpoint expansion without inserting it into the moving-boundary PDE.

Run using Python with numpy, scipy, mpmath. Uses the previously implemented
logarithmic |mu| grid and the DT table in mirror_ratio_check.py. The interval
[x/10,x] here uses x=(E-Phi)/Phi, NOT the normalized speed in that file.
"""
from pathlib import Path
import csv
import math

import mpmath as mp
import numpy as np
from mirror_ratio_check import log_mu_check, scattering_per_log_speed


def eigenvalues(a):
    # Consecutive roots are separated by more than one. Bracket at step 1/4.
    with mp.workdps(32):
        def residual(lam):
            return mp.hyperu(-lam, 1, mp.mpf(a))
        roots = []
        lo = mp.mpf(0)
        while len(roots) < 3 and lo < 15:
            hi = lo + mp.mpf("0.25")
            if residual(hi) == 0:
                roots.append(float(hi))
            elif residual(lo)*residual(hi) < 0:
                root = mp.findroot(residual, (lo, hi), solver="anderson")
                assert lo < root < hi and abs(residual(root)) < 1e-23
                roots.append(float(root))
            lo = hi
    assert len(roots) == 3 and min(np.diff(roots)) > 1
    return roots


def first_correction(ratio, a, gamma, m):
    return ((1 + gamma/2)*m + (gamma+1-a)*(1+m/2-1/(3*ratio))
            - (1+1/a)/(12*ratio))


def case(xa, ratio, grids):
    # kappa=nu/g. K=Phi*kappa(Phi); m=Phi*kappa'(Phi)/kappa(Phi).
    K = scattering_per_log_speed(xa)/2
    a = 1/(4*ratio*K)
    m = -1+0.5*((16.369*xa+1/xa**2)/(140.14+16.369*xa-0.5/xa**2)
                -3*3819.5*xa**3/(233.33+3819.5*xa**3))
    gamma, lam1, lam2 = eigenvalues(a)
    gap = lam1-gamma
    assert 1 < gap < 2
    B = first_correction(ratio, a, gamma, m)
    print(f"R={ratio}, gamma={gamma:.10f}, gap={gap:.10f}, B={B:.10f}", flush=True)
    slopes = {}
    for n in grids:
        slopes[n] = log_mu_check(xa, ratio, n)[3]
        print(f"  n={n}: {slopes[n]}", flush=True)
    for n in grids[1:]:
        est = (4*slopes[n]-slopes[n//2])/3
        x = 10.**(-np.arange(1,6))
        # Ratio of J(x)/x^gamma at the two ends of the energy interval.
        r = np.exp(np.log(10.)*(est-gamma))
        # Each row gives the equation b1 B + b2 D = r-1 up to O(x^2).
        b1, b2 = x*(1-r/10), x**gap*(1-r*10**(-gap))
        residual = np.expm1(np.log(10.)*(est-gamma))
        D = (residual-B*b1)/b2
        for j in range(len(x)):
            B_pair, D_pair = "", ""
            if j+1 < len(x):
                pair = np.column_stack((b1,b2))[j:j+2]
                B_pair, D_pair = np.linalg.solve(pair, residual[j:j+2])
            yield dict(R=ratio, xa=xa, grid_coarse=n//2, grid_fine=n,
                       x_upper=x[j], x_lower=x[j]/10, K=K, m=m, a=a,
                       gamma=gamma, lambda1=lam1, lambda2=lam2, gap=gap,
                       predicted_B=B, slope_coarse=slopes[n//2][j],
                       slope_fine=slopes[n][j], slope_extrapolated=est[j],
                       D_given_B=D[j], B_two_intervals=B_pair, D_two_intervals=D_pair)


if __name__ == "__main__":
    # Exact P_2 example: kappa=1/(6E), R=3/2.
    assert math.isclose(first_correction(1.5,1,1,-1), -4/3)
    rows = []
    for ratio in (5,50,2):
        rows.extend(case(0.1, ratio, (960,1920,3840)))
    path = (Path(__file__).resolve().parents[1] / "data" / "mirror_endpoint_correction.csv")
    with path.open("w", newline="", encoding="utf-8") as file:
        out = csv.DictWriter(file, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    print("Wrote", path.name, len(rows))
