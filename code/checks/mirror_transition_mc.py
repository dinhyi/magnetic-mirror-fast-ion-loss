"""Independent reverse Monte Carlo for the linear slowing test of Section 6.8.

T=0.5, d=0.01, u=1-1.98*s, kappa=1.  Start at a hypothetical free crossing
with z=R*(1-mu**2) stratified in [0,1-d], positive pitch by symmetry.  Detailed
balance reverses the free angular dynamics, and reversing the position axis
restores positive streaming velocity at launch.  Each crossing contributes
dt dz/(2 R length) to the free intensity. At reverse age h, a prior crossing
with z' rules out h<t<min(H(z),h+H(z')), H=zeta^{-1}. Since ages increase,
accumulate the complement of these intervals online, integrating the weights
1 and u(t)-d exactly. No pair truncation, angular solver or fit is used.

P includes all birth directions; K is kinetic energy after the barrier, in
units of the initial total energy. Reuse reverse histories across the six
nested spacings at each R; seeds are disjoint across R and step sizes. Errors
are standard errors of batch means, excluding time-step error.

Run python code/checks/mirror_transition_mc.py --workers 6
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from time import perf_counter

import numpy as np
from numba import njit

from mirror_second_mc import BATCH, D, MAX_Z, OUT, T, inverse_zeta, rotate

SPACING = 0.0025
LEVELS = 6
RATIOS = (16, 32, 64, 128, 256, 512)


@njit(inline="always")
def add_free(result, i, start, end):
    if end > start:
        result[i, 0] += end-start
        result[i, 1] += MAX_Z*(end-start)*(1-(start+end)/(2*T))


@njit(nogil=True)
def batch(seed, ratio, dt):
    np.random.seed(seed)
    result = np.zeros((LEVELS, 2))
    rights = np.zeros(LEVELS)
    for idx in range(BATCH):
        z = MAX_Z*(idx+np.random.random())/BATCH
        limit = inverse_zeta(z)
        mu = math.sqrt(1-z/ratio)
        rights[:] = 0.
        x = age = 0.
        while age < limit:
            # |mu|<=1, so time to next plane >= distance. Snap only for a
            # final axial microstep of size O(dt^2). Near the equator both
            # cones (|mu|>0.968) are remote, skipping planes is safe up to
            # a Gaussian tail that vanishes rapidly as dt decreases.
            snap = False
            h = dt
            if abs(mu) > .48:
                n = math.floor(x)+1 if mu>0 else math.ceil(x)-1
                gap = abs(x-n)*SPACING
                if gap < 2*dt*dt:
                    h = gap/abs(mu)
                    snap = True
                else:
                    h = min(dt,gap)
            if age+h >= limit:
                break
            new, _ = rotate(mu,h,0.)
            age += h
            if not snap:
                x += .5*h*(mu+new)/SPACING
            else:
                x = float(n)
                zp = ratio*(1-new)*(1+new)
                if zp < MAX_Z:
                    end = min(limit,age+inverse_zeta(zp))
                    for i in range(LEVELS):
                        if n % (1 << i):
                            break
                        add_free(result,i,rights[i],age)
                        rights[i] = max(rights[i],end)
                    if rights[LEVELS-1]>=limit:
                        break
            mu = new
        for i in range(LEVELS):
            add_free(result,i,rights[i],limit)
    return result*MAX_Z/(2*ratio*BATCH)


def run(pool, level, ratio, dt, seed, batches):
    draws = np.array(list(pool.map(lambda i:batch(seed+i,float(ratio),dt),range(batches))))
    assert np.isfinite(draws).all() and draws.min()>=0
    assert np.all(draws[:,:,1] <= MAX_Z*draws[:,:,0]+1e-14)
    # Dividing out the 1/length intensity leaves a monotone sequence:
    # with larger spacing, a subset of previous planes can rule out t.
    assert np.all(np.diff(draws,axis=1)>=-1e-12)
    for i in range(LEVELS):
        length = SPACING*2**i
        samples = draws[:,i,:]/length
        row = dict(level=level,R=ratio,length=length,T=T,d=D,kappa=1,dt=dt,
                   snap_max=2*dt*dt,seed=seed,paths=BATCH*batches,batches=batches)
        for j,key in enumerate(('P','K')):
            row[key] = samples[:,j].mean()
            row[key+'_se'] = samples[:,j].std(ddof=1)/math.sqrt(batches)
        row.update(P_total=row['P'],P_total_se=row['P_se'])
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--seed',type=int,default=9620191)
    parser.add_argument('--coarse',type=int,default=512,help='independent batches per R')
    parser.add_argument('--fine',type=int,default=1280,help='independent batches per R')
    cfg = parser.parse_args()
    assert 0<cfg.workers<=6 and min(cfg.coarse,cfg.fine)>1
    assert max(cfg.coarse,cfg.fine)<1000000
    start = perf_counter()
    batch(11,16.,.0025)
    OUT.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(cfg.workers) as pool, (OUT/'transition_mc.csv').open('w',newline='',encoding='utf8') as f:
        writer = None
        for level,blocks in ((1,cfg.coarse),(2,cfg.fine)):
            dt = .0025/level
            for j,ratio in enumerate(RATIOS):
                seed = cfg.seed + ((level-1)*len(RATIOS)+j)*1000000
                rows = list(run(pool,level,ratio,dt,seed,blocks))
                if writer is None:
                    writer = csv.DictWriter(f,fieldnames=list(rows[0]))
                    writer.writeheader()
                writer.writerows(rows)
                f.flush()
                print(level,ratio,'largest K relative se %.4f%%'%(100*max(r['K_se']/r['K'] for r in rows)),
                      'time %.2f'%(perf_counter()-start),flush=True)


if __name__ == '__main__':
    main()
