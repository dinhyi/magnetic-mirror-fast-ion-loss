"""Independent path simulation of pitch-angle diffusion for the Table 1 DT case.

The only input to the path generator is (xa, R), or an exact eigenmode for
the fixed-wall self-test. P0 files are read by the comparison script only.
"""
import os
import csv
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import asin, exp, sqrt, tan
from pathlib import Path
from time import perf_counter

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from numba import njit
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"data"/"p1"
CASES = ((.1, 5), (.1, 50), (.1, 40), (.3, 5), (.16, 6), (.5, 20))
SEED = 20261214
REFINE_SEED = 483071
REFINE_CASES = (2,3,4)
CHUNK = 8192
QMAX = 16.
METHODS = ("bridge_coarse", "bridge_mid", "bridge_fine",
           "node_coarse", "node_mid", "node_fine")


def clock(q, xa):
    """Integrate ds/dq on q=-log((x^2-xa^2)/(1-xa^2))."""
    y,w = np.polynomial.legendre.leggauss(8)
    u = q[:-1,None]+.5*np.diff(q)[:,None]*(1+y)
    gap = (1-xa**2)*np.exp(-u)
    x = np.sqrt(xa**2+gap)
    ds = .25*gap*(140.14+16.369*x-.5/x**2)/(x*x*(233.33+3819.5*x**3))
    return np.r_[0.,np.cumsum(.5*np.diff(q)*(ds@w))]


def grid(xa, ratio, steps, fixed):
    """The angular step variance shrinks with the squared polar distance."""
    q = np.linspace(0.,QMAX,steps+1)
    s = clock(q,xa)
    gap = (1-xa**2)*np.exp(-q)
    width = np.arccos(np.sqrt(gap/((gap+xa**2)*ratio)))
    if fixed:
        width.fill(np.arcsin(1/np.sqrt(3.)))
    # All levels observe the same fine Brownian increments. The coarse
    # walls are straight lines in scattering time between coarse nodes.
    walls = np.stack([np.interp(s, s[::d], width[::d]) for d in (4,2,1)],axis=1)
    if np.any(np.diff(s) <= 0):
        raise ArithmeticError("Non-increasing scattering time")
    return s, walls


@njit(inline="always")
def crossing_fraction(a,b,h,z,selector):
    """Sample t/h conditional on crossing a single linear wall.

    The odds t/(h-t) have inverse Gaussian law with mean a/|b| and
    shape a^2/(2h), for positive start distance a and signed end b.
    The rationalized formula is well conditioned even for b=0.
    """
    ab = a*abs(b)
    hz = h*z*z
    den = ab+hz+sqrt(hz*(2*ab+hz))
    if selector*(den+ab) <= den:
        return a*a/(a*a+den)
    return den/(den+b*b)


@njit(nogil=True)
def batch(seed,count,s,walls,fixed):
    """Return first-hit times on three coupled levels, plus endpoint checks.

    On each level the angular drift is frozen over one level step. The
    Brownian bridge correction is applied on the common fine subintervals
    conditional on both endpoints, even when the drift is frozen longer.
    """
    np.random.seed(seed)
    times = np.full((count,6),-1.)
    increments = np.diff(s)
    sigma = np.sqrt(2*increments)
    state = np.empty(3)
    velocity = np.empty(3)
    b0 = 1/sqrt(3.) if fixed else np.sin(walls[0,0])
    for particle in range(count):
        u = np.random.random()
        # For the fixed test f(mu) is proportional to 1-3mu^2 on [0,b0].
        if fixed:
            u = 2*np.sin(asin(u)/3)
        state[:] = asin(b0*u)
        remaining = 3
        for i in range(len(increments)):
            h = increments[i]
            dw = sigma[i]*np.random.normal()
            coin = np.random.random()
            need_draw = True
            z, selector = 0.,0.
            for k in range(3):
                if times[particle,k+3] >= 0:
                    continue
                stride = 4 >> k
                alpha = state[k]
                if i%stride == 0:
                    velocity[k] = -tan(alpha)
                new = alpha+velocity[k]*h+dw
                state[k] = new
                b1 = walls[i+1,k]
                if times[particle,k] < 0:
                    b = walls[i,k]
                    a_plus, e_plus = b-alpha, b1-new
                    a_minus, e_minus = b+alpha, b1+new
                    # Disjoint tails of a common uniform. The chance of
                    # visiting both distant walls within one substep is
                    # bounded separately. exp(-40) is below double precision.
                    if e_plus<=0 or (a_plus*e_plus < 40*h and
                                     coin < exp(-a_plus*e_plus/h)):
                        a,e = a_plus,e_plus
                    elif e_minus<=0 or (a_minus*e_minus < 40*h and
                                         1-coin < exp(-a_minus*e_minus/h)):
                        a,e = a_minus,e_minus
                    else:
                        continue
                    if need_draw:
                        z = np.random.normal()
                        selector = np.random.random()
                        need_draw = False
                    times[particle,k] = s[i]+h*crossing_fraction(a,e,h,z,selector)
                if (i+1)%stride == 0 and abs(new)>=b1:
                    times[particle,k+3] = s[i+1]
                    remaining -= 1
            if remaining == 0:
                break
    return times


def simulate(case, case_id, samples, steps, workers, seed=SEED):
    xa,ratio = case
    fixed = case_id == 0
    s,walls = grid(xa,ratio,steps,fixed)
    seeds = np.random.SeedSequence([seed,case_id]).generate_state(samples//CHUNK)
    if samples%CHUNK or len(np.unique(seeds))!=len(seeds):
        raise ValueError("Use complete batches with distinct seeds")
    paths = np.empty((samples,6))
    def work(i):
        paths[i*CHUNK:(i+1)*CHUNK] = batch(int(seeds[i]),CHUNK,s,walls,fixed)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(work,range(len(seeds))))
    if not np.isfinite(paths).all() or np.any(paths>s[-1]+1e-12):
        raise ArithmeticError("Invalid first hits")
    endpoints = paths[:,3:]>=0
    if np.any((paths[:,:3]<0) & endpoints) or np.any((paths[:,:3]>paths[:,3:])&endpoints):
        raise ArithmeticError("Endpoint-only hit precedes the bridge hit")
    return s,paths


def records(case,case_id,s,paths,seed=SEED):
    """Reduce independent batches to sufficient statistics, before reading P0."""
    xa,ratio = case
    q = np.linspace(0.,QMAX,65537)
    x2 = xa**2+(1-xa**2)*np.exp(-q)
    inverse = PchipInterpolator(clock(q,xa),x2)
    mass = 1. if case_id==0 else np.sqrt(1-(1-xa**2)/ratio)
    edges = xa+(1-xa)*np.cos(np.pi*np.arange(9)/16)**2
    for j,method in enumerate(METHODS):
        values = paths[:,j]
        hit = values>=0
        e = np.zeros_like(values)
        e[hit] = inverse(values[hit])
        t = (2114.3/(3*3819.5))*np.log((233.33+3819.5)/(233.33+3819.5*e**1.5))
        bins = np.searchsorted(-edges**2,-e,side="right")-1
        if not np.all((bins[hit]>=0)&(bins[hit]<8)):
            raise ArithmeticError("Invalid hit energy")
        for i in range(len(values)//CHUNK):
            part = slice(i*CHUNK,(i+1)*CHUNK)
            mask = hit[part]
            p = mass*mask.mean()
            w = mass*e[part].mean()
            mt = mass*t[part][mask].sum()/CHUNK
            counts = mass*np.bincount(bins[part][mask],minlength=8)/CHUNK
            if abs(counts.sum()-p)>1e-12:
                raise ArithmeticError("Bin masses do not sum to P")
            yield dict(case=case_id, xa=xa, R=ratio, fixed=int(case_id==0),
                       seed=seed, batch=i, size=CHUNK, method=method,
                       steps=(len(s)-1)//(4>>(j%3)), qmax=QMAX, s_end=s[-1],
                       P=p,W=w,Mt=mt,**{f"bin{k}":v for k,v in enumerate(counts)})


def main(refine):
    OUT.mkdir(parents=True,exist_ok=True)
    start = perf_counter()
    batch(1,1,*grid(.1,5,32,False),False)
    filename = "mc_refine_batches.csv" if refine else "mc_batches.csv"
    seed = REFINE_SEED if refine else SEED
    with (OUT/filename).open("w",encoding="utf8",newline="") as f:
        writer = None
        for idx,case in enumerate(((.1,5),)+CASES):
            if refine and idx not in REFINE_CASES:
                continue
            samples = 2**21 if not refine and idx in (1,2,3) else 2**20
            s,paths = simulate(case,idx,samples,8192 if refine else 4096,12,seed)
            for row in records(case,idx,s,paths,seed):
                if writer is None:
                    writer = csv.DictWriter(f,fieldnames=row.keys())
                    writer.writeheader()
                writer.writerow(row)
            f.flush()
            mass = 1. if idx==0 else np.sqrt(1-(1-case[0]**2)/case[1])
            print(idx,case,samples,mass*np.mean(paths>=0,axis=0),
                  round(perf_counter()-start,1),"seconds",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine",action="store_true")
    main(parser.parse_args().refine)
