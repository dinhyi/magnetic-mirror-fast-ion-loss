"""First exit through two point mirrors separated by a uniform central cell.

Lengths are full lengths in m; s is the paper's scattering time, kappa=nu/v.
The flight starts at the angular hit (no resampling of angle afterwards).
A separate direct simulation starts at an arbitrary birth angle instead.
Only NumPy, SciPy, Numba and the existing angular solver are needed.
"""
import argparse
import csv
import math
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import perf_counter

import numpy as np
from numba import njit
from scipy.integrate import simpson

from mirror_p1_fast import prepare, slowing_clock, terminal_kinetic

OUT = Path(__file__).resolve().parents[1] / "data" / "flight"
V0 = 1.299e7
XA = .1
D = XA**2
BATCH = 2048


@njit(inline="always")
def sample(s, scale, table):
    pos = min(s*scale, len(table)-1.0000000001)
    i = int(pos)
    w = pos-i
    return (table[i,0]+w*(table[i+1,0]-table[i,0]),
            table[i,1]+w*(table[i+1,1]-table[i,1]))


@njit(inline="always")
def turn(mu, step):
    # Exponential map of an isotropic normal in the tangent plane. Its
    # infinitesimal generator is the spherical Laplacian, including the drift.
    z1 = np.random.normal()
    z2 = np.random.normal()
    r = math.sqrt(z1*z1+z2*z2+1.e-100)
    angle = math.sqrt(2*step)*r
    new = mu*math.cos(angle)+math.sqrt(max(0., (1-mu)*(1+mu)))*math.sin(angle)*z1/r
    return min(1.,max(-1.,new))


@njit(nogil=True)
def propagate(s, mu, phase, ell, ratio, total, scale, table, level, backwards=False):
    # Unfold all specular reflections. In the vicinity of a possible exit,
    # integrate in axial distance to land on the section, with ds/dz=kappa/m.
    # Away from BOTH caps, integrate in s and skip substeps to far sections.
    # The sine difference underestimates the angular distance to the cap.
    safety2 = 2*(5.5+level/2)**2
    while s < total:
        u, kappa = sample(s, scale, table)
        m = abs(mu)
        perp = math.sqrt(max(0.,(1-m)*(1+m)))
        # For the time-reversed test the cone widens as the clock runs.
        max_opening = 1. if backwards else max(0.,1-D/u)
        gap = max(0.,perp-math.sqrt(max_opening/ratio))
        safe = gap**2/safety2
        cap = min(.0015, .00012+.03*s)/level
        remain = total-s
        if m < .5 or safe > kappa*ell/m:
            # R>=5 keeps |mu|<1/2 far from either loss cone.
            h = min(safe, cap, remain)
            if h >= remain:
                break
            half = turn(mu,.5*h)
            new = turn(half,.5*h)
            _, kmid = sample(s+.5*h, scale, table)
            _, kend = sample(s+h, scale, table)
            phase += h*(mu/kappa+4*half/kmid+new/kend)/(6*ell)
            phase -= math.floor(phase)
            s += h
            mu = new
        else:
            gap_face = 1-phase if mu > 0 else phase
            if gap_face <= 0.:
                gap_face = 1.
            ds_per_cell = kappa*ell/m
            fraction = min(gap_face, 1./level, cap/ds_per_cell)
            h = ds_per_cell*fraction
            if h > 3*remain:
                break
            # Euler in the distance-changed angular diffusion, trapezoidal
            # flight clock. Reduce both the distance step and the s step.
            new = turn(mu,h)
            _, kend = sample(min(total,s+h), scale, table)
            if mu*new <= 0 or abs(new) < .15:
                raise ValueError("Direction reversal inside an axial step")
            s += .5*(h+kend*ell*fraction/abs(new))
            if s >= total:
                break
            mu = new
            if fraction == gap_face:
                phase = 0.
                u1, _ = sample(s,scale,table)
                parallel = (u1-D)-u1*ratio*(1-mu)*(1+mu)
                if parallel > 0:
                    return 1., u1-D, parallel
            else:
                phase += math.copysign(fraction, mu)
                phase -= math.floor(phase)
    return 0., 0., 0.


@njit(nogil=True)
def batch(seed, count, ell, ratio, total, table, cdf, times, level, direct):
    # The birth phase is uniform and independent of the whole angular path
    # up to the first angular hit. Translate it, then randomize it at this hit.
    np.random.seed(seed)
    scale = (len(table)-1)/total
    prompt = 1-math.sqrt(1-(1-D)/ratio)
    sums = np.zeros(6)
    for i in range(count):
        r = (i+np.random.random())/count
        if direct:
            s = 0.
            mu = r
            born = mu >= 1-prompt
        else:
            mass = r*cdf[-1]
            born = mass < prompt
            if born:
                s = 0.
                mu = 1-mass
            else:
                s = times[np.searchsorted(cdf,mass)]
                u, _ = sample(s,scale,table)
                mu = math.sqrt(1-(1-D/u)/ratio)
        u, _ = sample(s,scale,table)
        p,k,par = propagate(s,mu,np.random.random(),ell,ratio,total,scale,table,level)
        if direct:
            sums[0] += p
            sums[1] += k
        else:
            sums[0] += 1-p
            sums[1] += u-D-k
        sums[2] += par
        if born:
            sums[3] += p
            sums[4] += k
            sums[5] += par
    return sums*(1 if direct else cdf[-1])/count


@lru_cache(None)
def clock():
    total, energy = slowing_clock(XA)
    s = np.linspace(0.,total,262145)
    u = energy(s)
    x = np.sqrt(u)
    nu = (140.14+16.369*x-.5/u)/(2*2114.3*x**3)
    return total,np.column_stack((u,nu/(V0*x)))


@lru_cache(None)
def inputs(ratio, n):
    grid = prepare(XA,n=n)
    ref = grid.solve(ratio)
    assert ref['negative_mass'] < 1.e-10
    cdf = ref['prompt']+np.r_[0.,np.cumsum(np.maximum(0.,ref['p']))]
    times = np.r_[0.,.5*(ref['t'][1:]+ref['t'][:-1])]
    return ref, cdf, times


def calculate(pool, ratio, ell, level, groups, direct, n, seed):
    if ratio < 5 or ell <= 0 or level < 1 or groups < 2:
        raise ValueError("Use R>=5, positive length, level>=1 and multiple groups")
    ref,cdf,times = inputs(ratio,n)
    p0 = ref['P']+ref['prompt']
    k0 = terminal_kinetic(ref)
    total,table = clock()
    def run(i):
        return batch(seed+i,BATCH,ell,ratio,total,table,cdf,times,level,direct)
    draws = np.array(list(pool.map(run,range(groups))))
    if not direct:
        draws[:,0] = p0-draws[:,0]
        draws[:,1] = k0-draws[:,1]
    assert np.all(draws>=-1.e-9) and np.all(draws[:,1]>=draws[:,2])
    row = dict(R=ratio,length_m=ell,level=level,method="birth" if direct else "restart",
               angular_nodes=n,seed=seed,paths=BATCH*groups,batches=groups,
               P_instant_total=p0,K_instant=k0,initial_cap=ref['prompt'])
    def add(key, data):
        row[key] = data.mean()
        row[key+"_se"] = data.std(ddof=1)/np.sqrt(groups)
    for j,name in enumerate(('P_exit','K','K_parallel','P_born','K_born','K_parallel_born')):
        add(name,draws[:,j])
    add("P_other",draws[:,0]-draws[:,3])
    add("K_other",draws[:,1]-draws[:,4])
    add("K_parallel_other",draws[:,2]-draws[:,5])
    row['P_reduction'] = p0-row['P_exit']
    row['K_reduction'] = k0-row['K']
    row['parallel_ratio_other'] = row['K_parallel_other']/row['K_other']
    u,kappa = table.T
    for key,weight in [('P',1.),('K',u-D)]:
        a = 1-D/u
        row[key+'_free_count'] = simpson(weight*a/(2*ratio*kappa*ell),dx=total/(len(u)-1))
        row[key+'_leading'] = simpson(2*weight*a/(a*np.log(ratio)+4*ratio*kappa*ell),
                                      dx=total/(len(u)-1))
    return row


def run_cases(config):
    start = perf_counter()
    OUT.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(config.workers) as pool:
        total, table = clock()
        batch(999,5,10.,50,total,table,np.ones(2),np.zeros(2),1,True)
        rows = []
        for j,case in enumerate(config.case):
            r,ell,level,groups,method = case.split(',')
            if method not in ('birth','restart'):
                raise ValueError("method must be birth or restart")
            item = calculate(pool,float(r),float(ell),int(level),int(groups),
                             method=='birth',config.nodes,config.seed+100000*j)
            rows.append(item)
            print(case, "P K, K_se, K_deficit, Kparallel of initially trapped / K of same",
                  *[round(item[k],8) for k in ('P_exit','K','K_se','K_reduction','parallel_ratio_other')],
                  'elapsed', round(perf_counter()-start,2), flush=True)
    if config.output:
        with (OUT/config.output).open('w',encoding='utf8',newline='') as file:
            w = csv.DictWriter(file,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--nodes',type=int,default=8192)
    parser.add_argument('--seed',type=int,default=7020191)
    parser.add_argument('--output')
    parser.add_argument('case',nargs='+',help='R,full_length_m,level,batches,birth_or_restart')
    run_cases(parser.parse_args())
