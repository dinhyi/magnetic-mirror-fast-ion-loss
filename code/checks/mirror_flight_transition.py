"""Reverse a free eligible crossing to test whether it was the first one.
Synthetic trajectory with kappa=1, T=1/4, u(s)=1-(1-d)*s/T. No angular solver.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from pathlib import Path
import sys

import numpy as np
from numba import njit
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_flight import OUT, D, BATCH, propagate

T = .25
REV = np.array([[D,1.],[1.,1.]])


@njit(nogil=True)
def reverse_group(seed, ell, ratio, level):
    np.random.seed(seed)
    sums = np.zeros(4)
    for i in range(BATCH):
        t = T*(i+np.random.random())/BATCH
        u = D+(1-D)*t/T
        p = np.random.random()
        a = 1-D/u
        m = math.sqrt(1-a*p/ratio)
        prev, _, _ = propagate(t,m,0.,ell,ratio,T,1/T,REV,level,True)
        if not prev:
            sums[0] += a
            sums[1] += a*(u-D)
            sums[2] += a*(u-D)*(1-p)
            sums[3] += a*(p-.5)**2
    return sums*T/(2*ratio*ell*BATCH)


def measure(pool, r, q, groups, seed, level):
    ell = q*math.log(r)/(4*r)
    def one(i):
        return reverse_group(seed+i,ell,float(r),level)
    samples = np.array(list(pool.map(one,range(groups))))
    p,k,par,dev2 = samples.T
    def first_order(s):
        u = 1-(1-D)*s/T
        a = 1-D/u
        return 2*a/(a*math.log(r)+4*r*ell)
    p0 = quad(first_order,0.,T)[0]
    k0 = quad(lambda s:(1-D)*(1-s/T)*first_order(s),0.,T)[0]
    result = dict(R=r,q=q,length=ell,level=level,seed=seed,paths=BATCH*groups,
                  P_leading=p0,K_leading=k0)
    for name,obs,base in [('P',p,1.),('K',k,1.),('P_over_leading',p,p0),
                          ('K_over_leading',k,k0),('parallel_fraction',par,k),
                          ('centered_second',dev2,p)]:
        x = obs.mean()/np.mean(base)
        result[name] = x
        result[name+'_se'] = np.std(obs-x*base,ddof=1)/(np.mean(base)*np.sqrt(groups))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--groups',type=int,default=48)
    parser.add_argument('--seed',type=int,default=292812)
    parser.add_argument('--level',type=int,default=2)
    parser.add_argument('--powers',type=int,nargs='+',default=[2,4,6,8])
    parser.add_argument('--output',default='transition.csv')
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    reverse_group(1,.01,100.,args.level)
    rows = []
    with ThreadPoolExecutor(args.workers) as pool:
        for power in args.powers:
            for q in [.25,1.,4.]:
                row = measure(pool,10**power,q,args.groups,args.seed+len(rows)*10000,args.level)
                rows.append(row)
                print(power,q,*[round(row[k],5) for k in ('P_over_leading','K_over_leading','parallel_fraction')],flush=True)
    with (OUT/args.output).open('w',encoding='utf8',newline='') as file:
        table = csv.DictWriter(file,fieldnames=list(rows[0]))
        table.writeheader()
        table.writerows(rows)
