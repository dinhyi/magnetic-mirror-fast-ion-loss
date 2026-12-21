"""Short-spacing positive kernel for Eq. (22), DT, 10 m, d=.01.

An approximation, not an identity for the true flight. Match the logarithm,
constant and linear term of 8*l^2*B_l as l -> 0 *after* extracting the
fixed-l, R -> infinity coefficient. The periodic correction is a separate
inner approximation at finite q. No Monte Carlo quantities enter the solve.
All reported errors against MC are point comparisons, not certified bounds.

Run python code/checks/mirror_dt_smooth.py from the repository root.
"""
import csv
from functools import lru_cache
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.integrate import simpson, quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import exp1, zeta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_second_dt import T, OUT, coeff, two_h
from periodic_cone import eta, direct

ELL = 10.
RATIOS = (1.e6, 3.e6, 1.e7, 3.e7, 1.e8, 3.e8)
ALPHA = brentq(lambda a: (1.-a)*np.exp(a)-.5, 0., 1., xtol=1.e-15)
GAMMA = np.euler_gamma


@lru_cache(None)
def regular_heat():
    # Smooth function h * 2H(h) including the antipodal image.
    h = np.linspace(0., T, 16385)
    return CubicSpline(h, np.r_[1., h[1:]*two_h(h[1:])])


@lru_cache(None)
def position():
    # X(t) is total path length. Its slope is beta = 1/kappa.
    t = T*np.linspace(0., 1., 32769)**2
    return CubicSpline(t, 1./coeff(t, True)[2]).antiderivative()


@lru_cache(None)
def offset_table():
    q = np.geomspace(.11, 1000., 385)
    c = [eta(z, 24, 2) + np.log(z) - 2*GAMMA - z for z in q]
    return CubicSpline(np.log(q), c)


def offset(q):
    """Difference eta(q) - [q-log(q)+2*gamma], evaluated without cancellation."""
    assert np.all(q >= .11)
    return np.where(q > 1000., -zeta(2.)/q + (5*zeta(3.)/6)/(q*q),
                    offset_table()(np.log(np.minimum(1000.,q))))


def primitives(y):
    # A(y)=integral_0^y psi(u)/u du, J(y)=integral_0^y psi(u) du.
    # psi(u)=1-exp(-u)+alpha*u*exp(-u). All y>0. At zero both integrals
    # vanish. Their last zero is imposed separately to avoid a log at zero.
    a = np.log(y) + (GAMMA+ALPHA)
    j = y + (ALPHA-1.)
    near = y < 40
    if np.any(near):
        z = y[near]
        e = np.exp(-z)
        a[near] += exp1(z)-ALPHA*e
        j[near] += (1.-ALPHA-ALPHA*z)*e
    small = y < .005
    if np.any(small):
        z = y[small]
        a[small] = (z*(1+z*(-1/4+z*(1/18+z*(-1/96+z*(1/600-z/4320)))))
                    - ALPHA*np.expm1(-z))
        j[small] = z+(1.-ALPHA)*np.expm1(-z)-ALPHA*z*np.exp(-z)
    return a,j


def solve(ratio, nodes, periodic, power=3., length=ELL, linear=False):
    """Solve 2=q(t)f(t)+integral_0^t 2H(t-s)psi(lambda(t)r/l)f(s) ds.

    With r=X(t)-X(s) and y=lambda(t)*r/l, use linear interpolation in y
    on the *smooth* factor [2H(t-s)*r/beta(s)]*f(s); at s=t the bracket
    equals 1. Use analytic moments of psi(y)/y for the two linear bases,
    switching to Gauss integration for very close nonzero endpoints.
    A single panel may span the narrow turn-on of psi without losing its mass.
    """
    end = .5 if linear else T
    t = end*np.linspace(0., 1., nodes+1)**power
    if linear:
        u=np.linspace(0., 1., nodes+1)
        t=end*(u**power/(u**power+(1.-u)**2))
    x = t if linear else position()(t)
    a,w,k = coeff(t, not linear)
    q = 4.*length*ratio/a[:-1]   # f(T)=0 at closure
    lam = np.exp(-ALPHA-k[:-1]*length/6 + (offset(q) if periodic else 0.))
    f = np.zeros_like(t)
    f[0] = 2./q[0]
    heat = linear_heat() if linear else regular_heat()
    assert np.all(np.diff(x)>0)
    for i in range(1,nodes):
        h = t[i]-t[:i]
        r = x[i]-x[:i]
        y = (lam[i]/length)*r       # decreasing in s, ends at y_i = 0
        smooth = (heat(h)*(r/h)*k[:i])*f[:i]
        A,J = primitives(y)
        # Within panel j, left weight = int[(y-y_{j+1})/dy]psi(y)/y dy.
        mass = A[:-1]-A[1:]
        left = ((J[:-1]-J[1:])-y[1:]*mass)/(y[:-1]-y[1:])

        # When endpoints are nearly equal their primitive differences
        # cancel. In this smooth regime integrate the two basis functions
        # by a local, positive two-node Gauss rule instead.
        near = y[:-1]-y[1:] < 1.e-4*y[1:]
        right = mass-left
        if np.any(near):
            y1 = y[1:][near]
            delta = y[:-1][near]-y1
            z = .5*(1-1/np.sqrt(3.))
            def integrand(a):
                v = y1+a*delta
                return (.5*delta)*(-np.expm1(-v)/v+ALPHA*np.exp(-v))
            g0,g1 = integrand(z),integrand(1-z)
            left[near] = z*g0+(1-z)*g1
            right[near] = (1-z)*g0+z*g1
        last_left = J[-1]/y[-1]
        last_right = A[-1]-last_left
        if (last_left < 0 or last_right < 0 or np.any(left<0) or np.any(right<0)):
            raise ArithmeticError("negative product integration weight")
        hist = smooth[:-1]@left + smooth[1:]@right + last_left*smooth[-1]
        f[i] = (2.-hist)/(q[i]+last_right)
    assert np.all(f >= 0) and np.all(q*f[:-1] <= 2.+1e-12)
    return dict(R=ratio, length=length, nodes=nodes, power=power, periodic=int(periodic),
                alpha=ALPHA, q0=q[0], first_step=t[1], first_y=lam[0]*x[1]/length,
                K=simpson(w*f,x=t), P=simpson(f,x=t))


@lru_cache(None)
def linear_heat():
    h = np.linspace(0., .5, 16385)
    return CubicSpline(h,np.r_[1.,h[1:]*two_h(h[1:])])


def kernel_checks():
    # The log and finite first moment match before any data are read.
    c = np.exp(-ALPHA)
    assert abs((1.-ALPHA)/c-.5) < 1.e-14
    def psi(x):
        return -np.expm1(-x)+ALPHA*x*np.exp(-x)
    pts = np.array([1.e-9, 1.e-5, .004, .006, .1, 1., 10., 100.])
    A,J = primitives(pts)
    a0 = [quad(lambda v: psi(v)/v, 0., y, epsrel=1e-12,epsabs=1e-15)[0] for y in pts]
    j0 = [quad(psi,0.,y,epsrel=1e-12,epsabs=1e-15)[0] for y in pts]
    assert np.allclose(A, a0, rtol=1.e-10, atol=1.e-19)
    assert np.allclose(J, j0, rtol=1.e-10, atol=1.e-22)
    assert abs(A[-1]-np.log(pts[-1]/c)-GAMMA)<1e-12
    assert abs((pts[-1]-J[-1])/c-.5)<1e-12
    for v in (.1147542274, .21, .5, 2., 20., 100.):
        value = offset(np.array([v]))[0]+2*GAMMA+v-np.log(v)
        assert abs(value-direct(v,9.,160)) < 1.e-7
    h = np.linspace(T/1001.,T,501)
    assert np.max(abs(regular_heat()(h)-h*two_h(h)))<1.e-10
    assert np.max(abs(position().derivative()(h)*coeff(h,True)[2]-1)) < 1.e-9


def main():
    start = perf_counter()
    kernel_checks()
    rows=[]
    for ratio in RATIOS:
        for periodic in (False,True):
            for n,power in [(800,3.5),(1600,3.5),(3200,3.5),(3200,3.)]:
                rows.append(solve(ratio,n,periodic,power))
    with (OUT/"dt_transition_mc.csv").open(encoding="utf8") as fp:
        mc={float(r["R"]):r for r in csv.DictReader(fp) if int(r["level"])==4}
    for row in rows:
        ratio=row["R"]
        k,se=(float(mc[ratio][name]) for name in ("K","K_se"))
        row.update(K_mc=k, K_mc_se=se, rel_pct=100*(row["K"]/k-1), z=(row["K"]-k)/se)
    for tag in (0,1):
        def grid(n,p):
            return [r for r in rows if r["periodic"]==tag and r["nodes"]==n and r["power"]==p]
        def K(n,p):
            return np.array([r["K"] for r in grid(n,p)])
        fine=grid(3200,3.5)
        delta=abs(K(1600,3.5)-K(3200,3.5))
        cross=abs(K(3200,3.)-K(3200,3.5))
        print("periodic",tag,"1600 to 3200 abs",max(delta),"power 3 to 3.5 abs",max(cross))
        print("R, K, relative deviation %, standard errors from MC")
        for r in fine:
            print(r["R"],r["K"],r["rel_pct"],r["z"])
        assert np.all(np.maximum(delta,cross)<0.01*np.array([r["K_mc_se"] for r in fine]))
        print("mean absolute relative deviation, %",np.mean([abs(r["rel_pct"]) for r in fine]))
    with (OUT/"dt_smooth.csv").open("w",newline="",encoding="utf8") as fp:
        writer=csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print("elapsed s",perf_counter()-start)


if __name__=="__main__":
    main()
