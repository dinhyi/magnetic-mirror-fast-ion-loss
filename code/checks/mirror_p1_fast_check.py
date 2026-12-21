"""Reproduce compiled DT Volterra checks and warm/cold timings.

Run from the project root with python -B code/checks/mirror_p1_fast_check.py.
All results go to data/p1/fast*.csv. No original solver or data is modified.
"""
import os

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "NUMBA_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter

import numba
import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
from mirror_p0_scan import CHECKS
from mirror_p1_fast import first_hit, prepare, solve, spectrum
from mirror_volterra import solve as original
from mirror_volterra_check import quadratic_moments

DATA = ROOT / "data" / "p1"
LEVELS = (1024, 2048, 4096)
MOMENTS = ("P", "W", "mean_E_keV", "mean_time_s")
METRICS = [f"abs_{key}" for key in MOMENTS] + [
    "max_abs_F", "max_abs_bin", "conditional_TV", "tail_P", "tail_W", "negative_mass"]


def save(name, rows):
    DATA.mkdir(exist_ok=True)
    with (DATA / f"fast_{name}.csv").open("w", newline="", encoding="utf8") as f:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def same_grid():
    rows = []
    cases = [(xa, R, n, 1e-12, ()) for xa, R in CHECKS for n in (1024, 4096)]
    cases.extend((.1, R, 4096, 1e-12, (1000., 350., 140.)) for R in (5, 50))
    cases.extend([(.1, 100, 4096, 1e-9, ()), (.9, 100, 4096, 1e-12, ())])
    for xa, R, n, tol, cuts in cases:
        a = solve(xa, R, n, tol, cuts)
        b = original(xa, R, n, tol, cuts)
        if a["cuts"] != b["cuts"]:
            raise ArithmeticError("Energy cuts changed")
        for field in ("u", "t", "tail_P", "tail_W", "prompt"):
            np.testing.assert_array_equal(a[field], b[field])
        dp = a["p"]-b["p"]
        dw = a["w"]-b["w"]
        row = dict(xa=xa, R=R, n=n, tol=tol, cuts_keV=" ".join(map(str, cuts)),
                   P=a["P"], W=a["W"], abs_P=abs(a["P"]-b["p"].sum()),
                   abs_W=abs(a["W"]-b["w"].sum()), max_abs_F=np.max(abs(dp.cumsum())),
                   max_abs_cumulative_W=np.max(abs(dw.cumsum())),
                   max_abs_p=np.max(abs(dp)), max_abs_w=np.max(abs(dw)),
                   abs_min_diagonal=abs(a["min_diagonal"]-b["min_diagonal"]),
                   min_mass=a["min_mass"], negative_mass=a["negative_mass"])
        if max(row["max_abs_F"], row["max_abs_cumulative_W"]) > 1e-12:
            raise ArithmeticError(("Unexpected same-grid discrepancy", row))
        rows.append(row)
    save("same_grid", rows)


def continuous():
    """Manufactured moving boundary and fixed-cap spectral remainder check."""
    rows = []

    def primitive(u):
        return ((u-1.)*np.sqrt(u*(u+2.))-3.*np.arccosh(u+1.))/(2*np.sqrt(3.))

    for n in (512, *LEVELS):
        s = np.log(2.)/6*np.sin(np.pi*np.arange(n)/(2*n))**2
        mid = .5*(s[1:]+s[:-1])
        b = np.sqrt((1+np.exp(6*s))/3)
        p, _ = first_hit(s, b, np.sqrt((1+np.exp(6*mid))/3), initial=quadratic_moments)
        u = 2.*np.exp(-6*s)
        norm = 2*b[0]**3
        F = 1.-u*b**3/norm
        W = (primitive(2.)-primitive(u))/(6*norm)
        b0 = 1/np.sqrt(3.)
        t = .5*(np.arange(n+1)/n)**2
        q, _ = first_hit(t, np.full(n+1, b0), np.full(n, b0))
        principal = (5*b0/6)*np.exp(-6*t[-1])
        remainder = (b0/6)*np.exp(-9*np.pi**2*t[-1]/2)
        rows.append(dict(n=n, moving_max_abs_F=np.max(abs(np.cumsum(p)-F[1:])),
                         moving_max_abs_W=np.max(abs(np.cumsum(p*np.exp(-6*mid))-W[1:])),
                         moving_max_abs_bin=np.max(abs(p-np.diff(F))),
                         fixed_abs_P_upper=abs(b0-q.sum()-principal)+remainder))
    for key in list(rows[0])[1:]:
        if not np.all(np.diff([row[key] for row in rows]) < 0.):
            raise ArithmeticError(("Continuous benchmark did not improve", key))
    save("continuous", rows)


def boundaries():
    rows = []
    for tag, xa, R, n, cuts in [
        ("coarse", .9, 2., 512, ()), ("refined", .9, 2., 1024, ()),
        ("refined", .9, 2., 2048, ()), ("refined", .9, 2., 4096, ()),
        ("nonpositive_scattering", .05, 5., 1024, ()), ("zero_interval", 1., 5., 1024, ()),
        ("invalid_ratio", .1, 1., 1024, ()), ("duplicate_cut", .1, 5., 1024, (350., 350.))]:
        for solver in (solve, original):
            row = dict(case=tag, xa=xa, R=R, n=n, solver=solver.__module__)
            try:
                a = solver(xa, R, n, cuts_keV=cuts)
            except (ArithmeticError, ValueError) as exc:
                if tag == "refined":
                    raise
                row.update(status=type(exc).__name__, detail=str(exc))
            else:
                if tag != "refined":
                    raise ArithmeticError(("Expected rejection", row))
                row.update(status="ok", P=a["p"].sum(), min_mass=a["p"].min(),
                           negative_mass=np.maximum(-a["p"], 0.).sum())
            rows.append(row)
    save("boundary", rows)


def compare_one(plan, R, base, base_dp, keep_spectrum):
    row = dict(xa=plan.xa, R=R, n=len(plan.times), modes_total=int(plan.counts.sum()),
               modes_peak=int(plan.counts.max()), status="ok")
    try:
        a = plan.solve(R)
        data = spectrum(a)
    except ArithmeticError as exc:
        row.update(status=str(exc))
        return row, []
    dp = data["dP"]
    for key in MOMENTS:
        row[key] = a[key]
        row["P0_"+key] = float(base[key])
        row["abs_"+key] = abs(a[key]-float(base[key]))
    for key in ("tail_P", "tail_W", "min_mass", "negative_mass", "min_diagonal"):
        row[key] = a[key]
    err = dp-base_dp
    row.update(max_abs_F=max(abs(err.cumsum())), max_abs_bin=max(abs(err)),
               min_bin=dp.min(), conditional_TV=.5*sum(abs(dp/a["P"]-base_dp/base_dp.sum())))
    bins = []
    if keep_spectrum:
        energy, times = data["E_edges_keV"], data["t_edges_s"]
        for i, mass in enumerate(dp):
            bins.append(dict(xa=plan.xa, R=R, n=len(plan.times), bin=i+1,
                             E_high_keV=energy[i], E_low_keV=energy[i+1],
                             t_start_s=times[i], t_end_s=times[i+1], dP=mass,
                             conditional_per_keV=data["conditional_per_keV"][i],
                             conditional_per_s=data["conditional_per_s"][i],
                             P0_dP=base_dp[i], abs_bin=abs(err[i])))
    return row, bins


def compare_p0(workers):
    """All 2337 pairs and three time grids. Time the validation separately."""
    with (ROOT / "data/p0/scan.csv").open(encoding="utf8") as fp:
        base = {(float(row["xa"]), float(row["R"])): row for row in csv.DictReader(fp)
                if row["model"] == "sphere"}
    with np.load(ROOT / "data/p0/spectra.npz") as packed:
        xa_values = packed["xa"]
        ratios = packed["R"]
        j = np.flatnonzero(packed["models"] == "sphere")[0]
        dp_all = packed["dP"][:, :, j]
        E_edges = packed["E_edges_keV"]
        t_edges = packed["t_edges_s"]
    rows, bins, worst = [], [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for n in LEVELS:
            start = perf_counter()
            group = []
            for i, xa in enumerate(xa_values):
                plan = prepare(xa, n)
                jobs = [pool.submit(compare_one, plan, R, base[xa, R], dp_all[i, j],
                                    n == 4096 and (xa, R) in CHECKS)
                        for j, R in enumerate(ratios)]
                for job in jobs:
                    row, detailed = job.result()
                    group.append(row)
                    bins.extend(detailed)
                    if detailed:
                        np.testing.assert_allclose([r["E_low_keV"] for r in detailed],
                                                   E_edges[i, 1:], rtol=1e-13)
                        np.testing.assert_allclose([r["t_end_s"] for r in detailed],
                                                   t_edges[i, 1:], atol=1e-14, rtol=0.)
            valid = [r for r in group if r["status"] == "ok"]
            for key in METRICS:
                r = max(valid, key=lambda row: row[key])
                worst.append(dict(n=n, valid=len(valid), rejected=len(group)-len(valid),
                                  metric=key, maximum=r[key], xa=r["xa"], R=r["R"]))
            rows.extend(group)
            print("P0 comparison", n, len(valid), "/", len(group),
                  f"{perf_counter()-start:.2f}s", flush=True)
    save("scan", rows)
    save("worst", worst)
    save("spectra", bins)
    if any(r["status"] != "ok" for r in rows if r["n"] == 4096):
        raise ArithmeticError("Incomplete finest-grid comparison")


def timed_row(xa, R, n, method, samples, P, W, workers=1, count=1, warmups=1):
    row = dict(xa=xa, R=R, n=n, method=method, workers=workers, count=count,
               warmups=warmups, P_sum=P, W_sum=W, median_ms=1e3*median(samples),
               ms_per_point=1e3*median(samples)/count,
               python=platform.python_version(), numpy=np.__version__,
               scipy=scipy.__version__, numba=numba.__version__, cpu=platform.processor())
    for i, sample in enumerate(samples, 1):
        row[f"run_{i}_ms"] = 1e3*sample
    return row


def timed_single(xa, R, n):
    plan = prepare(xa, n)
    methods = [("original", lambda: original(xa, R, n)),
               ("full", lambda: solve(xa, R, n)),
               ("prepared", lambda: plan.solve(R))]
    samples = [[] for _ in methods]
    # Compute both moments for all methods, including the original solver.
    for run in range(6):
        for offset in range(len(methods)):
            i = (offset+run) % len(methods)
            start = perf_counter()
            result = methods[i][1]()
            P, W = result["p"].sum(), result["w"].sum()
            elapsed = perf_counter()-start
            if run:
                samples[i].append(elapsed)
            if run == 0 and offset == 0:
                reference = P, W
            np.testing.assert_allclose((P, W), reference, rtol=0., atol=1e-12)
    for i, (method, compute) in enumerate(methods):
        result = compute()
        yield timed_row(xa, R, n, method, samples[i], result["p"].sum(), result["w"].sum())


def batch(xa, ratios, n, workers):
    # Include plan construction and, where applicable, the worker pool.
    plan = prepare(xa, n)
    if workers == 1:
        runs = [plan.solve(ratio) for ratio in ratios]
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            runs = list(pool.map(plan.solve, ratios))
    return sum(v["P"] for v in runs), sum(v["W"] for v in runs)


def timing(workers):
    start = perf_counter()
    cold = solve(.1, 5., 1024)
    elapsed = perf_counter()-start
    rows = [timed_row(.1, 5., 1024, "first_call", [elapsed], cold["P"], cold["W"],
                      warmups=0)]
    for xa, R in ((.1, 5.), (.1, 50.), (.5, 20.), (.9, 2.)):
        for n in LEVELS:
            group = list(timed_single(xa, R, n))
            print("Single", xa, R, n,
                  [round(r["median_ms"], 3) for r in group], flush=True)
            rows.extend(group)
    with np.load(ROOT / "data/p0/spectra.npz") as data:
        ratios = data["R"]
    for n in LEVELS:
        for threads in sorted({1, workers}):
            times = []
            for run in range(6):
                start = perf_counter()
                sums = batch(.1, ratios, n, threads)
                elapsed = perf_counter()-start
                if not run and threads == 1:
                    reference = sums
                np.testing.assert_array_equal(sums, reference)
                if run:
                    times.append(elapsed)
            rows.append(timed_row(.1, "all", n, "batch", times, *sums, workers=threads,
                                  count=len(ratios)))
    save("timing", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=4)
    parser.add_argument("--part", choices=("all", "scan", "check", "timing"), default="all")
    args = parser.parse_args()
    if args.part in ("all", "timing"):
        timing(args.workers)
    if args.part in ("all", "check"):
        same_grid()
        continuous()
        boundaries()
    if args.part in ("all", "scan"):
        compare_p0(args.workers)


if __name__ == "__main__":
    main()
