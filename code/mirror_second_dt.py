"""Short-spacing finite part for B and direct high-R test with the DT clock.

The length expansion is an independent approximation, not an exact finite-l bound.
All sampling here is conditional on a free crossing, without a Volterra calculation.
"""
import argparse
import csv
import math
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter
from pathlib import Path

import numpy as np
from numba import njit
from scipy.integrate import cumulative_simpson
from scipy.special import roots_legendre

from mirror_volterra import slowing_clock

OUT = Path(__file__).resolve().parents[1]/"data"/"flight"
V0 = 12990000.
D = .01
TAU = 2114.3
T,energy = slowing_clock(.1)
BATCH = 1024


def coeff(s,dt):
    if dt:
        u = energy(np.clip(s,0,T))
        x = np.sqrt(u)
        k = (140.14+16.369*x-.5/u)/(2*TAU*V0*u**2)
    else:
        u = 1-1.98*s
        k = np.ones_like(s)
    return (1-D/u)/k, u-D, k


def two_h(h):
    # 2 H(h) = sum over the full sphere plus its antipodal image.
    # S^2 heat-kernel small-time expansion. The first omitted power is h^3.
    h = np.asarray(h)
    out = 1/h+1/3+h/15+4*h*h/315
    mask = h > .001
    j = np.arange(0,200,2,dtype=float)
    ha = h[mask]
    for i in range(0,len(ha),4096):
        a = slice(i,i+4096)
        out.flat[np.flatnonzero(mask)[a]] = np.exp(-ha[a,None]*(j*(j+1)))@(2*(2*j+1))
    return out


def finite_part(n,dt,ell):
    # s/T = 1-y^2, h/(T-s)=x^2 clusters near the diagonal & the endpoint.
    b,c = roots_legendre(n)
    x = (1+b)*.5
    tmax = T if dt else .5
    s = tmax*(1-x**2)
    ds = tmax*x*c
    h = (tmax-s[:,None])*x[None,:]**2
    dh = (tmax-s[:,None])*x[None,:]*c[None,:]
    a,w,k = coeff(s,dt)
    a1,w1,_ = coeff(s[:,None]+h,dt)
    f = a*w
    regular = (two_h(h)*a1*w1-f[:,None]/h)*dh
    logpart = a*f*(np.log((tmax-s)/(k*ell))+np.euler_gamma)
    c1 = ds@f/(2*ell)
    slope = ds@(a*f)/8
    b2 = ds@(logpart + a*regular.sum(1))/(8*ell**2)
    assert b2>0 or not dt
    return dict(model='DT' if dt else 'linear',T=tmax,length=ell,nodes=n,
                C=c1,log_slope=slope,B_short=b2,B_over_C=b2/c1)


def initial(ell):
    times=np.linspace(0.,T,262145)
    a,w,k=coeff(times,True)
    cdf = cumulative_simpson(a*w,x=times,initial=0)/(2*ell)
    return np.stack([energy(times),k],axis=-1),cdf


@njit(inline="always")
def params(t,table):
    z=min(max(t/T,0.)*(len(table)-1),len(table)-1.000000001)
    i=int(z)
    return (table[i,0]+(z-i)*(table[i+1,0]-table[i,0]),
            table[i,1]+(z-i)*(table[i+1,1]-table[i,1]))


@njit(inline="always")
def turn(mu,h):
    x,y=np.random.normal(),np.random.normal()
    r=math.sqrt(x*x+y*y+1e-90)
    angle=math.sqrt(2*h*(1-h/3))*r
    return min(1.,max(-1.,mu*math.cos(angle)+math.sqrt(max(0.,(1-mu)*(1+mu)))*math.sin(angle)*x/r))


@njit(nogil=True)
def batch(seed,table,cdf,R,ell,level):
    # Select the later crossing with density proportional to w(t)*A(t).
    # The polar sign is immaterial by reflection. Time runs BACKWARDS.
    np.random.seed(seed)
    matched=0
    pairs=0
    safety=2*(5.+.6*level)**2
    for j in range(BATCH):
        mass=cdf[-1]*(j+np.random.random())/BATCH
        i=max(1,np.searchsorted(cdf,mass))
        t=T*(i-1+(mass-cdf[i-1])/(cdf[i]-cdf[i-1]))/(len(table)-1)
        u,k=params(t,table)
        mu=math.sqrt(1.-(1.-D/u)*np.random.random()/R)
        phase=0.
        seen=False
        while t>0:
            m=abs(mu)
            gap=max(0.,math.sqrt((1-mu)*(1+mu))-1/math.sqrt(R))
            safe=gap*gap/safety
            cap=min(.001,.0001+.02*t)/level
            if m<.5 or safe>k*ell/m:
                h=min(safe,cap)
                if t<=h:
                    break
                half=turn(mu,h*.5)
                new=turn(half,h*.5)
                _,kmid=params(t-.5*h,table)
                _,kend=params(t-h,table)
                phase+=h*(mu/k+4*half/kmid+new/kend)/(6*ell)
                phase-=math.floor(phase)
                mu=new
                k=kend
                t-=h
            else:
                dist=1.-phase if mu>0 else phase
                if dist<=0.:
                    dist=1.
                frac=min(dist,1./level,cap*m/(k*ell))
                if t<=table[0,1]*ell*frac:
                    break
                h=frac*k*ell/m
                new=turn(mu,h)
                if abs(new)<.15 or mu*new<=0.:
                    raise ValueError("reversal near face")
                _,kend=params(t-h,table)
                t-=.5*(h+frac*kend*ell/abs(new))
                if t<=0:
                    break
                u,k=params(t,table)
                mu=new
                if dist==frac:
                    phase=0.
                    if R*(1-mu)*(1+mu)<1.-D/u:
                        pairs+=1
                        if not seen:
                            matched+=1
                            seen=True
                else:
                    phase+=math.copysign(frac,mu)
                    phase-=math.floor(phase)
    return matched,pairs


def write(name,rows):
    with (OUT/name).open("w",encoding="utf8",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--batches',type=int,default=256)
    p.add_argument('--level',type=int,default=2)
    p.add_argument('--seed',type=int,default=137250)
    p.add_argument('--ratios',type=float,nargs='*',default=[1e8,3e8,1e9,3e9,1e10])
    p.add_argument('--output',default='second_dt.csv')
    args=p.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    estimates=[finite_part(n,dt,l) for n in (80,144,240) for dt,l in
               [(False,x) for x in (.0025,.005,.01,.02,.04,.08)]+[(True,1.),(True,100.),(True,10.)]]
    write("second_small_length.csv",estimates)
    print(estimates[-5:],flush=True)
    if not args.ratios:
        raise SystemExit()
    ell=10.
    table,cdf=initial(ell)
    assert abs(cdf[-1]/estimates[-1]['C']-1)<1e-7
    start=perf_counter()
    batch(45,table,cdf,1e9,ell,1)
    rows=[]
    with ThreadPoolExecutor(args.workers) as pool:
        for j,R in enumerate(args.ratios):
            seed=args.seed+j*100000
            def sample(i):
                return batch(seed+i,table,cdf,R,ell,args.level)
            counts=np.array(list(pool.map(sample,range(args.batches))))
            result=counts*(R*cdf[-1]/BATCH)
            means=result.mean(axis=0)
            se=result.std(axis=0,ddof=1)/math.sqrt(args.batches)
            rows.append(dict(R=R,length=ell,level=args.level,batches=args.batches,paths=args.batches*BATCH,
                             seed=seed,C=cdf[-1],B_short=estimates[-1]['B_short'],deficit=means[0],
                             deficit_se=se[0],pair=means[1],pair_se=se[1],
                             K=cdf[-1]/R-means[0]/R**2,K_se=se[0]/R**2))
            print(R,means/estimates[-1]['B_short'],se[0]/estimates[-1]['B_short'],perf_counter()-start,flush=True)
    write(args.output,rows)
