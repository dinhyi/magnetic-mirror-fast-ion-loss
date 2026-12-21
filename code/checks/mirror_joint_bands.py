"""Resolve the number/energy change near 100 keV for R=40, including actual flight.
Reuse main-run paths to test the bookkeeping directly. Low and high sum to the total.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys
import math
import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_joint import OUT, BATCH, D, starts, rates, propagate


@njit(inline="always")
def add_moments(values, k, sign):
    # Smooth the 100-keV cut by averaging over cutoffs from 50 to 150 keV.
    low = max(0., min(1., (150.-3500.*k)/100.))
    values[0] += sign*low
    values[1] += sign*low*k
    values[2] += sign*(1.-low)
    values[3] += sign*(1.-low)*k


@njit(nogil=True)
def draw(seed, table, xs, cdf, prompt, level):
    np.random.seed(seed)
    out = np.zeros(4)
    for i in range(BATCH):
        mass = ((i+np.random.random())/BATCH)*cdf[-1]
        if mass < prompt:
            x, mu = 1., 1.-mass
        else:
            x = xs[np.searchsorted(cdf,mass)]
            mu = math.sqrt(1.-(1.-D/(x*x))/40.)
        p,k,_,_ = propagate(x,mu,np.random.random(),10.,40.,table,level,True)
        add_moments(out,x*x-D,-1.)
        if p:
            add_moments(out,k,1.)
    return out*cdf[-1]/BATCH


def run(row, pool):
    flag,grid,level,seed,groups=(int(row[k]) for k in ('diffusion','grid','level','seed','groups'))
    xs,cdf,prompt,p0,k0=starts(40.,flag,grid)
    base=np.zeros(4)
    add_moments(base,1.-D,prompt)
    for x,m in zip(xs,np.diff(cdf,prepend=prompt)):
        add_moments(base,x*x-D,m)
    assert abs(base[0]+base[2]-p0)+abs(base[1]+base[3]-k0)<1.e-12
    table=rates(flag)
    def one(i):
        return draw(seed+i,table,xs,cdf,prompt,level)
    vals=np.array(list(pool.map(one,range(groups))))+base
    means=vals.mean(axis=0)
    errors=vals.std(axis=0,ddof=1)/math.sqrt(groups)
    assert abs(means[0]+means[2]-float(row["P"]))<1.e-11
    assert abs(means[1]+means[3]-float(row["K"]))<1.e-11
    record=dict(diffusion=flag,grid=grid,level=level,seed=seed,groups=groups)
    for i,key in enumerate(['P_low','K_low','P_high','K_high']):
        record[key+'_instant']=base[i]
        record[key]=means[i]
        record[key+'_se']=errors[i]
    print(flag,grid,level,means*100,errors*100,flush=True)
    return record


def main():
    rows=[]
    with ThreadPoolExecutor(max_workers=8) as pool:
        for name in ('joint_zero','joint_one','joint_target'):
            with (OUT/(name+'.csv')).open(encoding="utf8") as stream:
                for row in csv.DictReader(stream):
                    if float(row['R'])==40 and row['method']=='restart' and int(row['level']) in (8,24):
                        rows.append(run(row,pool))
    assert len(rows)==4
    with (OUT/'joint_bands.csv').open('w',newline='',encoding="utf8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    main()
