"""Independent finite-length trials for (N5) at R=40 and x_stop=.05.

Restart from the saved first-entry grid and propagate through true sections.
Subtract the individual prompt parallel energy before forming batch averages.
Run python code/checks/mirror_short_scan.py after mirror_short_flight.py.
"""
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import math
import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_joint import BATCH, D, OUT, rates, propagate
from mirror_return_bounds import constants

R = 40.
STOP = .05
GRID = 1200


@njit(nogil=True)
def batch(seed, ell, level, xs, cdf, prompt, table):
    np.random.seed(seed)
    out = np.zeros(3)
    for i in range(BATCH):
        p = (i+np.random.random())*(cdf[-1]/BATCH)
        if p < prompt:
            x, mu = 1., 1.-p
            baseline = (1.-D)-R*p*(2.-p)
        else:
            x = xs[np.searchsorted(cdf, p)]
            mu = math.sqrt(1.-(1.-D/x**2)/R)
            baseline = 0.
        count, k, par, _ = propagate(x, mu, np.random.random(), ell, R,
                                      table, level, True, STOP)
        out[0] += 1-count
        out[1] += x*x-D-k
        out[2] += par-baseline
    return out*cdf[-1]/BATCH


def main():
    with np.load(OUT/"return_flux"/"return_R40_n1200_s0.05.npz") as data:
        xs, masses, prompt = data["x_hit"], data["masses"], data["prompt"].item()
    cdf = prompt+np.cumsum(masses)
    with (OUT/"short_flight.csv").open(encoding="utf8") as stream:
        target = next(r for r in csv.DictReader(stream) if float(r["R"])==R
                      and int(r["grid"])==GRID and float(r["x_stop"])==STOP)
    assert abs(cdf[-1]-float(target["G_entry"])) < 1.e-12
    lam = constants(STOP)[0]
    table = rates(1, STOP)
    rows = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for level, groups in [(8,512), (16,2048)]:
            for i,ell in enumerate((.01,.1,1.,10.,100.)):
                seed = 7321000+level*10000+5000*i
                def trial(j):
                    return batch(seed+j, ell, level, xs, cdf, prompt, table)
                draws=np.array(list(pool.map(trial,range(groups))))
                scaled=draws/np.sqrt(ell)
                for key,values in zip(("G","K","parallel","joint"),
                                      [*scaled.T, scaled[:,1]+lam*scaled[:,0]]):
                    predicted=float(target[key+"_coef"])
                    mean=values.mean()
                    se=values.std(ddof=1)/np.sqrt(groups)
                    assert mean > 0 and se > 0
                    rows.append(dict(R=R,x_stop=STOP,grid=GRID,length_m=ell,level=level,
                                     groups=groups,paths=BATCH*groups,seed=seed,metric=key,
                                     observed=mean*np.sqrt(ell),coef=predicted,
                                     scaled=mean,scaled_se=se,ratio=mean/predicted,
                                     ratio_se=se/predicted))
                print(level,ell,[(u["metric"],round(u["ratio"],5),round(u["ratio_se"],5))
                                  for u in rows[-4:]],flush=True)
    with (OUT/"short_scan.csv").open("w",newline="",encoding="utf8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
