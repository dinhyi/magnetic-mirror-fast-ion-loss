"""Wall time for computing the two loss moments at one DT parameter point.

Each solver and resolution gets one untimed warm-up per point, followed by
five serial calls. The time includes grid setup, computation and reduction to
P and W. Imports, correctness checks and file output are outside the timer.
"""

import csv
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter

import numpy as np
import scipy

CODE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CODE))
from mirror_ratio_check import angular_budget, log_mu_check
from mirror_volterra import solve


def volterra_budget(xa, ratio, n):
    result = solve(xa, ratio, n)
    return result["p"].sum(), result["w"].sum()


def spherical_budget(xa, ratio, n):
    return angular_budget(xa, ratio, n, "spherical")


def benchmark(xa, ratio):
    cases = [
        ("solve", 1024, volterra_budget),
        ("solve", 4096, volterra_budget),
        ("angular_budget_spherical", 960, spherical_budget),
        ("log_mu_check", 960, log_mu_check),
    ]
    reference = [solver(xa, ratio, n) for _, n, solver in cases]
    timings = [[] for _ in cases]
    for trial in range(5):
        for offset in range(len(cases)):
            # Change the first solver each round to spread order effects.
            i = (trial + offset) % len(cases)
            name, n, solver = cases[i]
            start = perf_counter()
            p, w = solver(xa, ratio, n)
            elapsed = perf_counter() - start
            if not 0 <= w <= p <= 1:
                raise ArithmeticError(f"Invalid loss moments for {name} at R={ratio}")
            np.testing.assert_allclose((p, w), reference[i], rtol=1e-12, atol=1e-14)
            timings[i].append(elapsed)

    for (name, n, _), (p, w), samples in zip(cases, reference, timings):
        row = dict(xa=xa, R=ratio, method=name, n=n, P=p, W=w,
                   median_s=median(samples), warmups=1)
        row.update({f"run_{i}_s": value for i, value in enumerate(samples, 1)})
        row.update(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
        print(f"R={ratio:2} {name:24} n={n:4} P={p:.9f} W={w:.9f} "
              f"median={row['median_s']:.5f} s", flush=True)
        yield row


if __name__ == "__main__":
    rows = [row for ratio in (5, 50) for row in benchmark(0.1, ratio)]
    output = CODE.parent / "data" / "mirror_timing.csv"
    with output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
