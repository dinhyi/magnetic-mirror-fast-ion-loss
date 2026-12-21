"""Uniform-phase upper bound after first cone entry in the 10 m DT model.

The accumulated path length r dominates the length of the set of initial
phases which can have escaped by then. The stopped speed semigroup P_r has
generator Q=L_x/(tau*v0*x). For H=H_b from Appendix M the bound is
   U_l = E[(1/l) integral_0^l P_r H(Y_entry) dr].
Compute the reduction from M3 instead of subtracting two nearly equal values.
The four input first-entry spectra are fixed at n=1200. All outputs are
floating-point estimates, not directed-rounding certificates.

Run: python code/checks/mirror_phase_bound.py
"""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import solve_banded
from scipy.sparse import bmat, csr_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply
from scipy.special import roots_legendre

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_joint import D, OUT, TAU, V0, XMAX, collision_rates
from mirror_return_bounds import constants, excess, slope

ENTRY_GRID = 1200


def envelope(x, stop):
    y = x*x
    return y-D+excess(y,stop)


def operator(stop,n):
    """Fit positive jumps to scale S(x^2) and local second moment 2B dr/(tau v).
    x=stop is killed, x=XMAX is reflected. The scale fit preserves the harmonic
    branch of H and the sign of its drift, up to roundoff.
    """
    x = np.arange(round(stop*n),round(XMAX*n)+1)/n
    assert x[0]==stop and x[-1]==XMAX
    h = 1./n
    z,w = roots_legendre(6)
    xx = x[:-1,None]+.5*h*(1+z)
    ds = h*((xx*slope(xx*xx))@w)
    assert np.all(ds>0)
    B,_,_ = collision_rates(x[1:],1)
    total = 2*B/(TAU*V0*x[1:]*h*h)
    up = np.r_[total[:-1]*ds[:-1]/(ds[1:]+ds[:-1]),0.]
    down = total-up
    assert np.all(down>0) and np.min(up)>=0
    Q = diags([down[1:],-total,up[:-1]],[-1,0,1],format="csr")
    H = envelope(x,stop)
    assert abs(H[0])<1.e-14
    g = down*(H[1:]-H[:-1])+up*np.r_[H[1:-1]-H[2:],0.]
    assert g.min()>-2.e-14
    return x,Q,g


def reduction(Q,g,length,steps):
    """z(r)=H-P_r H solves z'=Qz+g, g=-QH, z(0)=0. Integrate z and its
    running integral by the same L-stable two-stage SDIRK method of order 2.
    """
    gamma = 1.-1./np.sqrt(2.)
    h = length/steps
    A = np.zeros((3,len(g)))
    A[1] = 1.-gamma*h*Q.diagonal()
    A[0,1:] = -gamma*h*Q.diagonal(1)
    A[2,:-1] = -gamma*h*Q.diagonal(-1)
    z = np.zeros_like(g)
    avg = np.zeros_like(g)
    src = gamma*h*g
    for _ in range(steps):
        first = solve_banded((1,1),A,z+src,check_finite=False)
        second = solve_banded((1,1),A,z+((1-gamma)/gamma)*(first-z)+src,
                              check_finite=False)
        avg += (1-gamma)*first+gamma*second
        z = second
    return np.r_[0.,avg/steps]


def exponential_check(Q,g,length):
    """Independent time integration on the same spatial grid."""
    n = len(g)
    zero = csr_matrix((n,n))
    last = csr_matrix((1,1))
    M = bmat([[length*Q,None,csr_matrix(length*g[:,None])],
              [eye(n),zero,None],[None,None,last]],format="csr")
    out = expm_multiply(M,np.r_[np.zeros(2*n),1.])
    return np.r_[0.,out[n:2*n]]


def spectrum(stop,R):
    path = OUT/'return_flux'/f'return_R{R}_n{ENTRY_GRID}_s{stop:g}.npz'
    with np.load(path) as f:
        x = np.r_[f["x_hit"],1.]
        mass = np.r_[f["masses"],float(f["prompt"].item())]
    assert np.min(x)>.099999999 and np.max(x)<=XMAX+1.e-12
    _,c,_ = constants(stop)
    B,dr,_ = collision_rates(x,1)
    point_drain = np.where(x*x>c,-2*(x*dr+B)/(TAU*V0*x),0.)
    return x,mass,mass@envelope(x,stop),.5*(mass@point_drain)


def main():
    rows=[]
    with (OUT/"return_bounds.csv").open(encoding="utf8") as f:
        reference = {(float(r["x_stop"]),float(r["R"])):r for r in csv.DictReader(f)
                     if int(r["grid"])==ENTRY_GRID}
    for stop in (.075,.05):
        spectra = {R:spectrum(stop,R) for R in (40,41)}
        for n,steps in [(1200,64),(2400,128),(4800,256),(9600,512),(9600,1024)]:
            x,Q,g = operator(stop,n)
            prev = {R:0. for R in spectra}
            for length in (10.,1000.,10000.):
                dec = reduction(Q,g,length,steps)
                assert np.min(dec)>-1.e-12
                direct = exponential_check(Q,g,length) if n==1200 and length<=1000 else None
                for R,(start,prob,base,slope0) in spectra.items():
                    assert abs(base-float(reference[stop,R]["K_upper"]))<1.e-12
                    delta = prob@np.interp(start,x,dec)
                    assert prev[R]<delta<base
                    prev[R]=delta
                    if length==10.:
                        # Check order of magnitude against the derivative at zero.
                        assert .95<delta/(length*slope0)<1.05
                        assert base-delta>float(reference[stop,R]["K"])
                    err=""
                    if direct is not None:
                        err = delta-prob@np.interp(start,x,direct)
                        assert abs(err)<1.e-4*delta
                    rows.append(dict(R=R,x_stop=stop,stop_keV=3500*stop**2,length_m=length,
                               entry_grid=ENTRY_GRID,speed_grid=n,steps=steps,
                               K_upper=base,K_phase=base-delta,reduction=delta,
                               reduction_pp=100*delta,linear=length*slope0,
                               sdirk_minus_expm=err))
                    if steps==1024:
                        print(R,stop,length,'upper %.10g -> %.10g, reduction %.7g pp'%
                              (base,base-delta,100*delta))
    with (OUT/'phase_bound.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for n,steps in [(4800,256),(9600,512)]:
        errors=[]
        for r in rows:
            if r['speed_grid']!=n or r['steps']!=steps:
                continue
            other=next(t for t in rows if t['steps']==1024 and
                       all(t[k]==r[k] for k in ('R','x_stop','length_m')))
            errors.append(abs(r['reduction']/other['reduction']-1))
        print(n,steps,'max relative change in reduction',max(errors))
        assert max(errors)<1.e-3


if __name__=='__main__':
    main()
