"""Independent checks of the 128-bin DT loss spectra and the reported moments.

F excludes prompt losses and uses all births as denominator. Only the two
angular models and the monotone DE have conditional probability spectra.
The two archived benchmarks supply raw F, not fine-grid moment integrals.
Their extrapolants are only used to estimate their own convergence.
"""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
from mirror_p0_scan import (BINS, CHECKS, E0, MODELS, TAU_I, ZE, ZI,
                            coordinates, paths, save, summarize)
from mirror_volterra import slowing_clock, solve

FIELDS = ("P", "W", "mean_E_keV", "mean_time_s")


def read_benchmarks():
    records = {}
    with (ROOT / "data" / "mirror_p0_reference.csv").open(encoding="utf8") as f:
        for row in csv.DictReader(f):
            if int(row["n"]) == 4096:
                key = float(row["xa"]), float(row["R"]), row["model"]
                records.setdefault(key, []).append(row)
    benchmarks = {}
    for key, rows in records.items():
        rows.sort(key=lambda r: int(r["i"]))
        if [int(r["i"]) for r in rows] != list(range(BINS+1)):
            raise ValueError(("Invalid benchmark indices", key))
        u, _ = coordinates(key[0], BINS)
        np.testing.assert_allclose([float(r["x"])**2 for r in rows], u,
                                   atol=1e-14, rtol=0.)
        F = np.array([float(r["F"]) for r in rows])
        extrap = np.array([float(r["F_extrapolated"]) for r in rows])
        benchmarks[key] = (F, {"P": F[-1]}, dict(
            ref_extrap_max_abs_F=np.max(abs(F-extrap)),
            tail_P=rows[0]["tail_bound"], min_diagonal=rows[0]["min_diagonal"],
            min_panel=rows[0]["min_panel"]))
    return benchmarks


def scan(xa, ratio, n, m):
    S = paths(xa, float(ratio), n, m)
    summaries, bins = summarize(xa, ratio, S)
    F = S[:, :1] - S[:, ::n//BINS]
    np.testing.assert_allclose(np.diff(F, axis=1), bins[:, :, 0],
                               rtol=0., atol=1e-14)
    return {name: (F[j], summaries[j], {}) for j, name in enumerate(MODELS)}


def volterra(xa, ratio):
    result = solve(xa, ratio, 4096)
    p, w = result["p"], result["w"]
    P, W = p.sum(), w.sum()
    # The Volterra clock is scattering time. Use physical time at exactly
    # the same midpoints as the energy quadrature, including zero-mass cells.
    _, energy = slowing_clock(xa)
    clock = result["t"]
    u_mid = energy(0.5*(clock[1:]+clock[:-1]))
    np.testing.assert_allclose(u_mid*p, w, atol=1e-16, rtol=1e-14)
    time_mid = TAU_I/(3*ZE)*np.log((ZI+ZE)/(ZI+ZE*u_mid**1.5))
    summary = dict(P=P, W=W, mean_E_keV=E0*W/P, mean_time_s=p@time_mid/P)

    x = np.sqrt(result["u"])
    r = 2/np.pi * np.arccos(np.sqrt(np.clip((x-xa)/(1-xa), 0., 1.)))
    samples = np.arange(BINS+1)/BINS
    if r[0] != 0. or r[-1] < samples[-2] or np.any(np.diff(r) <= 0.):
        raise ValueError(("Unresolved Volterra grid", xa, ratio, r[0], r[-1]))
    # The last cap has zero area. Bound the omitted tail separately, with
    # no extrapolation beyond the last collocation point.
    interpolate = PchipInterpolator(r, np.r_[0., np.cumsum(p)], extrapolate=False)
    F = np.r_[interpolate(samples[:-1]), P]
    diag = dict(tail_P=result["tail_P"], tail_W=result["tail_W"],
                min_diagonal=result["min_diagonal"], min_panel=p.min())
    return F, summary, diag


def compare(xa, ratio, model, method, main, reference):
    F, summary, _ = main
    G, other, diagnostics = reference
    row = dict(xa=xa, R=ratio, model=model, reference=method)
    for field in FIELDS:
        row["main_"+field] = summary[field]
        row["ref_"+field] = other.get(field, "")
        row["abs_"+field] = abs(summary[field]-other[field]) if field in other else ""
    p, q = np.diff(F), np.diff(G)
    if not np.all(np.isfinite([F, G])) or F[0] != 0. or G[0] != 0.:
        raise ArithmeticError(("Invalid cumulative masses", xa, ratio, model, method))
    tv = ""
    if model != "DE_raw":
        if min(p.min(), q.min()) < -1e-12:
            raise ArithmeticError(("Negative bin", xa, ratio, model, method))
        tv = np.sum(abs(p/F[-1]-q/G[-1]))/2
    row.update(max_abs_F=np.max(abs(F-G)), i_max_F=np.argmax(abs(F-G)),
               max_abs_bin=np.max(abs(p-q)), i_max_bin=1+np.argmax(abs(p-q)),
               sum_abs_bin=np.sum(abs(p-q)), conditional_TV=tv)
    for field in ("ref_extrap_max_abs_F", "tail_P", "tail_W", "min_diagonal", "min_panel"):
        row[field] = diagnostics.get(field, "")
    return row


def main():
    benchmarks = read_benchmarks()
    rows = []
    for xa, ratio in CHECKS:
        base = scan(xa, ratio, 2048, 800)
        finer = scan(xa, ratio, 4096, 1600)
        for model in MODELS:
            rows.append(compare(xa, ratio, model, "4096x1600", base[model], finer[model]))
        for model in ("sphere", "flat"):
            rows.append(compare(xa, ratio, model, "archive4096", base[model],
                                benchmarks[xa, ratio, model]))
        rows.append(compare(xa, ratio, "sphere", "volterra4096", base["sphere"],
                            volterra(xa, ratio)))
        print(xa, ratio, rows[-1], flush=True)
    save("reference_check", rows)


if __name__ == "__main__":
    main()
