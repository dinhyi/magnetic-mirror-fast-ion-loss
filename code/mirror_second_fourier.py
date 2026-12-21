"""Independent deterministic pole-to-pole crossing calculation for the linear slowing test.

The axis is periodic with period ell.  Each Fourier mode uses the
orthonormal Legendre basis on the signed pitch cosine with measure dx/2.
Only positive lags are used.  Never integrate a single mode down to zero.
"""
from pathlib import Path
from time import perf_counter
import argparse
import csv
import math
from functools import lru_cache

import numpy as np
from scipy.linalg import eig
from scipy.special import roots_legendre
from scipy.integrate import quad

OUT = Path(__file__).resolve().parents[1] / "data" / "flight"
T = 0.5
D = 0.01
SLOPE = (1-D)/T
LENGTHS = (0.1, 0.25, 0.6)


def cap(s):
    return 1-D/(1-SLOPE*s)


def first(ell):
    return [quad(lambda s:cap(s)*(1-D-SLOPE*s)**j,0,T,epsabs=1e-14)[0]/(2*ell)
            for j in [0,1]]


@lru_cache(None)
def weights(lag0, panels, nodes):
    """Time integral over h>=lag0. Columns 0/1 give counts/energy.
    Column 2 has one extra factor zeta(s)+zeta(t) for the first
    derivative of the exact two-cap integral in 1/R.
    """
    y,w = roots_legendre(14)
    x,wx = roots_legendre(nodes)
    h = lag0+(T-lag0)*((np.arange(panels)[:,None]+(y+1)*.5)/panels).ravel()
    wh = np.tile(w,panels)*(.5*(T-lag0)/panels)
    g = np.empty((h.size,3))
    for i in range(0,len(h),512):
        j = slice(i,i+512)
        s = (T-h[j,None])*(1+x)*.5
        t = s+h[j,None]
        zs,zt = cap(s),cap(t)
        mass = zs*zt*wx*((T-h[j,None])*.5)
        energy = mass*(1-D-SLOPE*t)
        g[j] = np.stack([mass.sum(1),energy.sum(1),(energy*(zs+zt)).sum(1)],axis=-1)
    return h, wh[:,None]*g


def angular(q,n,lag0):
    j = np.arange(n)
    d = j*(j+1.)
    e = np.sqrt(2*j+1.)
    if q:
        off = 1j*q*j[1:]/np.sqrt(4*j[1:]**2-1.)
        lam,v = eig(np.diag(d)+np.diag(off,1)+np.diag(off,-1),check_finite=False)
    else:
        lam,v = d.astype(complex),np.eye(n,dtype=complex)
    mask = lam.real*lag0<51.
    lam,v = lam[mask],v[:,mask]
    # Complex symmetric matrix: transpose, NOT Hermitian transpose.
    norm = (v*v).sum(0)
    if min(abs(norm))<1e-10:
        raise RuntimeError("Near defective eigenmode")
    ce = e*(j%2==0)
    co = e*(j%2==1)
    even = ce@v
    odd = co@v
    return lam,np.stack([even**2,odd**2,-even*((d*ce)@v)/8],axis=-1)/norm[:,None]


def evaluate(ell,lag0,qmax,angular_scale,nodes):
    if not 0 < lag0 < min(T,ell):
        raise ValueError("Need positive cutoff smaller than a nonzero winding time")
    start=perf_counter()
    terms=[]
    M=int(qmax*ell/(2*np.pi))
    for k in range(M+1):
        q=2*np.pi*k/ell
        n=max(34,int(np.ceil(angular_scale*max(1.,q)**.25)))
        lam,coef=angular(q,n,lag0)
        # <=12 radians per 14-point Gauss panel; share time weights by dyadic band.
        panels=2**max(4,int(math.ceil(math.log2(max(1.,q*(T-lag0)/12)))))
        h,g=weights(lag0,panels,nodes)
        modes=np.exp(-lam[:,None]*h[None,:])@g
        count,energy,asym=(modes[:,0]@coef[:,0],modes[:,1]@coef[:,0],modes[:,1]@coef[:,1])
        pair_derivative=modes[:,2]@coef[:,2]
        terms.append(np.real([count,energy,asym,pair_derivative])*(1 if k==0 else 2))
    terms=np.array(terms)/(4*ell**2)
    P,B,odd,derivative=(math.fsum(v) for v in terms.T)
    CP,C=first(ell)
    print(f"ell={ell} h0={lag0} modes={M} B={B:.12g} BP={P:.12g} slope={derivative:.9g} time={perf_counter()-start:.2f}s",flush=True)
    return dict(length=ell,T=T,d=D,lag_min=lag0,q_max=qmax,harmonics=M,angular_scale=angular_scale,
                legendre_max=n,inner_nodes=nodes,C_number=CP,C_energy=C,B_number=P,B_energy=B,
                B_same=(B+odd)*.5,B_reverse=(B-odd)*.5,pair_slope_energy=derivative)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",default="second_fourier.csv")
    parser.add_argument("--quick",action="store_true")
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    rows=[]
    levels=[(.09,25000,5.,40),(.08,60000,6.2,64),(.07,95000,7.2,96)]
    if args.quick:
        levels=levels[:1]
    for lag0,qmax,scale,nodes in levels:
        for ell in LENGTHS:
            rows.append(evaluate(ell,lag0,qmax,scale,nodes))
        weights.cache_clear()
    if not args.quick:
        for a,b in zip(rows[-6:-3],rows[-3:]):
            for k in ["B_energy","B_number","B_same","B_reverse"]:
                assert abs(a[k]-b[k])<2e-6,(k,a,b)
    with (OUT/args.output).open('w',encoding='utf8',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
