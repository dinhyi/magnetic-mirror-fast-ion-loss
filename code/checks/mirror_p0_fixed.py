"""Best simultaneous fixed-cone fits to the moving sphere in data/p0/scan.csv.

Only the aperture varies. Birth losses and the slowing clock are unchanged.
The extra trapped band of a narrower fixed cone starts empty. Both P and W
use all births in the denominator and omit prompt losses in the numerator.
"""
import csv
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import perf_counter

for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code"))
from mirror_p0_angle import integrate, solve_angles, time_grid
from mirror_p0_scan import CHECKS, DATA, coordinates, save
from mirror_ratio_check import scattering_per_log_speed

N, M = 1024, 512


@lru_cache(maxsize=256)
def mesh(xa, n, m):
    h, stages, indices = time_grid(n)
    cosine = np.cos(np.pi*stages/2)
    cosine[-1,-1] = 0.
    sine = np.sin(np.pi*stages/2)
    x = xa+(1-xa)*cosine**2
    rate = np.pi*(1-xa)*sine*cosine*scattering_per_log_speed(x)/x
    z = np.linspace(0., 1., m+1)
    faces = z*(1.99-.99*z)
    faces[-1] = 1.
    energy = coordinates(xa, n)[0]
    mid = .5*(energy[1:]+energy[:-1])
    return h, indices, rate, np.zeros_like(rate), faces, mid


def fixed(xa, ratio, shift, n, m):
    """Solve the spherical equation with sin²(h*)=sin²(h0)*exp(-shift)."""
    h, indices, rate, zero, faces, mid = mesh(xa, n, m)
    cap = (1-xa**2)/ratio
    b0 = np.sqrt(1-cap)
    width = np.arccos(np.sqrt(cap*np.exp(-shift)))
    # Integrate the true initial density over each angular cell. The cap at
    # b0 also gives the exact mass of the one cell straddling the old edge.
    initial = np.diff(np.minimum(b0, np.sin(width*faces)))
    loss, remaining, minimum = integrate(initial, faces, h, np.full_like(rate, width),
                                         zero, rate/(width*width), True)
    P = loss.sum()
    if not np.isfinite(P) or abs(P+remaining-b0)>1e-8 or minimum < -1e-9:
        raise ArithmeticError((xa, ratio, shift, n, m, P, remaining, minimum))
    increments = np.add.reduceat(loss, np.r_[0,indices[:-1]])
    return P, increments@mid


def fit(job, n=N, m=M):
    xa, ratio, P, W = job
    calls = {}
    def balance(shift):
        p,w = fixed(xa, ratio, shift, n, m)
        calls[shift] = p,w
        return p/P+w/W-2
    # Both moments decrease as the cone narrows. Equal and opposite relative
    # errors minimize the larger absolute relative error over all shifts >= 0.
    shift = brentq(balance, 0., 2., xtol=1e-10)
    p,w = calls[shift]
    p_err, w_err = p/P-1., w/W-1.
    err = max(abs(p_err),abs(w_err))
    if abs(p_err+w_err)>1e-8 or not 0<=err<=1:
        raise ArithmeticError((job, shift, p_err, w_err))
    return dict(xa=xa, R=ratio, err=err, shift=shift, P=P, W=W, P_fixed=p,
                W_fixed=w, rel_P=p_err, rel_W=w_err, n=n, m=m,
                residual=abs(p_err+w_err))


def jobs():
    with (DATA/"scan.csv").open(encoding="utf8") as f:
        rows = sorted(tuple(float(r[k]) for k in ("xa","R","P","W"))
                      for r in csv.DictReader(f) if r["model"] == "sphere")
    assert len({r[:2] for r in rows}) == len(rows) == 2337
    return rows


def check_points(rows):
    """Include historical fits, extrema and points near common error levels."""
    with (ROOT/"data"/"mirror_fixed_fit.csv").open(encoding="utf8") as f:
        legacy = {(float(r["xa"]),float(r["R"])):float(r["max_relative_error"])
                  for r in csv.DictReader(f) if int(r["n"])==1024}
    assert len(legacy)==4
    selected = set(CHECKS) | set(legacy)
    selected.update((xa,r) for xa in (.32,.34,.36,.6,.8,.9) for r in (2.,100.))
    for level in (0.,.05,.10,.20,.30,1.):
        result = min(rows, key=lambda r: abs(r["err"]-level))
        selected.add((result["xa"], result["R"]))
    return [(row,legacy.get((row["xa"],row["R"]))) for row in rows
            if (row["xa"],row["R"]) in selected]


def check(job):
    row, previous = job
    xa, ratio = row["xa"],row["R"]
    args = xa,ratio,row["P"],row["W"]
    coarse = fit(args, N//2, M//2)
    fine = fit(args, 2*N, 2*M)
    # Repeat the optimization after refining the moving target as well.
    n,m = 4096,1600
    S = solve_angles(xa, ratio, n, m)[0]
    u = coordinates(xa,n)[0]
    P, W = S[0]-S[-1], -np.diff(S)@(.5*(u[1:]+u[:-1]))
    both = fit((xa,ratio,P,W),n,m)
    return dict(xa=xa, R=ratio, err=row["err"], err_coarse=coarse["err"],
                err_fine=fine["err"], err_both_refined=both["err"],
                change_coarse=abs(coarse["err"]-row["err"]),
                change_fine=abs(fine["err"]-row["err"]),
                change_both=abs(both["err"]-row["err"]),
                shift=row["shift"], shift_refined=both["shift"],
                P_refined=P, W_refined=W, P_fixed_refined=both["P_fixed"],
                W_fixed_refined=both["W_fixed"],
                legacy_err=previous if previous is not None else "",
                legacy_change=abs(row["err"]-previous) if previous is not None else "")


def main():
    start = perf_counter()
    items = jobs()
    fit(items[0])  # compile once before dispatching the full scan
    with ThreadPoolExecutor(max_workers=12) as pool:
        rows = list(pool.map(fit, items))
        save("fixed",rows)
        print("full scan",len(rows),"points",round(perf_counter()-start,1),"s",flush=True)
        refined = list(pool.map(check,check_points(rows)))
    save("fixed_check",refined)
    print("refined",len(refined),"points",round(perf_counter()-start,1),"s")
    print("maximum change in err",max(r["change_both"] for r in refined))


if __name__ == "__main__":
    main()
