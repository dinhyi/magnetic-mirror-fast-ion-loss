"""Reverse Monte Carlo for first escape on the DT slowing track of Eq. (22).

At an energy-weighted free crossing estimate the indicator of *no* earlier
successful crossing. The first and second outputs of mirror_second_dt.batch
count the paths with at least one such crossing and the total number of such
crossings respectively. Only the former enters K. Independent 1024-path
stratified batches supply the sampling errors. Level changes the angular
time cap, safety margin and axial substeps, not the energy table.

Run from the repository root:
python code/checks/mirror_dt_transition_mc.py --workers 5
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_second_dt import BATCH, D, OUT, batch, initial, finite_part

RATIOS = (1.e6, 3.e6, 1.e7, 3.e7, 1.e8, 3.e8)
LENGTH = 10.
OUTPUT = OUT / "dt_transition_mc.csv"


def sample(pool, table, cdf, r, level, seed, batches):
    def run(i):
        return batch(seed+i, table, cdf, r, LENGTH, level)

    counts = np.asarray(list(pool.map(run, range(batches))))
    assert np.all((counts[:,0] >= 0) & (counts[:,0] <= BATCH))
    assert np.all(counts[:,1] >= counts[:,0])
    # Average the surviving counts directly, avoiding a cancellation when
    # many of the selected free crossings are repeated encounters.
    free = cdf[-1]/r
    first = (BATCH-counts[:,0]) * (free/BATCH)
    pair = counts[:,1] * (free/BATCH)
    k = first.mean()
    se = first.std(ddof=1)/np.sqrt(batches)
    assert 0 < k < free and se > 0
    return dict(R=r, length=LENGTH, d=D, level=level, batches=batches, paths=batches*BATCH,
                seed=seed, C=cdf[-1], K_free=free, K=k, K_se=se,
                first_fraction=k/free, rel_se_pct=100*se/k,
                pair=pair.mean()*r*r, pair_se=pair.std(ddof=1)*r*r/np.sqrt(batches))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=5)
    p.add_argument("--coarse", type=int, default=128)
    p.add_argument("--fine", type=int, default=384)
    p.add_argument("--seed", type=int, default=24157371)
    args = p.parse_args()
    assert 1 <= args.workers <= 5 and 2 <= args.coarse <= args.fine < 100000
    start = perf_counter()
    table, cdf = initial(LENGTH)
    # The final increments below one ulp give a flat tail. searchsorted
    # uses the left end of any plateau, so these bins receive zero mass.
    assert cdf[1] > 0 and np.all(np.diff(cdf) >= 0)
    assert abs(cdf[-1]/finite_part(240, True, LENGTH)['C']-1) < 1.e-7
    batch(17711, table, cdf, RATIOS[0], LENGTH, 2)
    OUT.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool, OUTPUT.open(
            'w', encoding='utf8', newline='') as stream:
        writer = None
        for j,r in enumerate(RATIOS):
            for level,batches in [(2,args.coarse), (4,args.fine)]:
                seed = args.seed + (2*j + level//2 - 1)*100000
                row = sample(pool, table, cdf, r, level, seed, batches)
                if writer is None:
                    writer = csv.DictWriter(stream, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                stream.flush()
                print(f"R={r:g} level={level} K={row['K']:.10g} +/- {row['K_se']:.3g} "
                      f"rel SE={row['rel_se_pct']:.3f}% at {perf_counter()-start:.1f}s",
                      flush=True)


if __name__ == "__main__":
    main()
