"""An independent Laplace/Legendre calculation of the fixed-length pair term.

Run: python code/checks/mirror_second_laplace.py
Add --small for the independent short-length finite-part calculation only.
Columns ending _finite_part are 8*l^2*coefficient/W(0)-ln(1/l); _slope
is the secant slope of 8*l^2*coefficient/W(0) in ln(1/l) from l to 2*l.
No first-passage solver or path data required.  T=1/2, d=.01, kappa=1,
u=1-(1-d)s/T.  In the output K=C/R-B/R^2+o(R^-2) for kinetic energy;
P=P1/R-P2/R^2+o(R^-2) for all particles.  Directions are in the unfolded
frame. "same_section" means zero *net* displacement, not every return to
the same physical end.  Lengths are full spacings, not half-lengths.

With e_j(mu)=sqrt(2j+1) P_j(mu) orthonormal in dmu/2, Fourier in axial
position and Laplace in h give (D + i k M)^(-1), where D_j=p+j(j+1)
and M is multiplication by mu.  For real p>0, A=D^(-1/2) M D^(-1/2)
is symmetric.  Each positive eigenvalue beta with normalized eigenvector v
contributes lambda exp(-lambda*x) g(mu_0) g(mu_h) for x>0, lambda=1/beta,
g=e^t D^(-1/2) v.  Negative x swaps both polar signs by reflection.
At x=0 take the upstream trace, e.g. x->0- for an initial north pole,
so the initial h=0 contact is excluded.  This is essential for a finite
return density.  The finite matrix at complex p uses a transpose, not an
adjoint.  Refinements and internal checks below are numerical, not certified
error bounds.  They are intentionally independent of the particle estimates.
"""
import argparse
import csv
from math import comb, factorial
import os
from pathlib import Path

# Small dense matrices are faster without nested threading.
for env_var in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[env_var] = '1'

import numpy as np
from scipy.linalg import eig
from scipy.special import betainc, roots_legendre

OUT = Path(__file__).resolve().parents[2] / 'data' / 'flight' / 'second_laplace.csv'
T = .5
D = .01
A = (1-D)/T
LENGTHS = np.array((.1, .25, .6))


def weights(h, order):
    """Columns: integral from h to T of w(t) zeta(t) zeta(t-h) dt.
    At the later crossing w is u(t)-d (column 0) or 1 (column 1).
    """
    x, b = roots_legendre(order)
    duration = T-h
    z = A*duration[:,None]*(x+1)/2  # z=u(t)-d
    z_earlier = z+A*h[:,None]
    both = (z/(D+z))*(z_earlier/(D+z_earlier))
    return np.column_stack(((z*both)@b, both@b))*(duration/2)[:,None]


def projection(p, n, keep):
    """Return the positive spatial exponents and g at the two poles."""
    j = np.arange(n)
    e = np.sqrt(2*j+1)
    d = 1/np.sqrt(p+j*(j+1))
    off = j[1:]*d[:-1]*d[1:]/(e[:-1]*e[1:])
    vals, v = eig(np.diag(off,-1)+np.diag(off,1), overwrite_a=True,
                  check_finite=False)
    pos = np.flatnonzero(vals.real>0)
    assert len(pos)==n//2
    ii = pos[np.argsort(-np.abs(vals[pos]))[:keep]]
    v = v[:,ii]
    v /= np.sqrt((v*v).sum(axis=0))
    return 1/vals[ii], (e*d)@v, (e*d*(-1.)**j)@v


def transform(p, n, keep):
    lam, north, south = projection(p,n,keep)
    # Entries 0,1 are same and opposite sign (unfolded). Average over
    # source and arrival signs separately, both uniform. For x!=0 combine
    # x=+m*l and x=-m*l. Finite propagation forbids m*l>=T.
    zero = np.array([np.sum(lam*south**2), np.sum(lam*north*south)])*.5
    pair = np.column_stack((north**2+south**2,2*north*south))*(lam/2)[:,None]
    # For l=.1 use m=1,...,4; for .25 use m=1; .6 has no other section.
    geometric = np.zeros((len(LENGTHS),keep),complex)
    for m in range(1,5):
        x = m*LENGTHS
        mask = x<T
        geometric[mask] += np.exp(-np.outer(x[mask],lam))
    return zero,geometric@pair


def calculation(n, keep, period, sigma, nfreq, nh, nt):
    """Bromwich quadrature of the integrated kernel. Sum conjugate pairs.

    h<.1 cannot reach a different section. Smoothly taper that part of W
    there to remove an endpoint discontinuity in its Fourier transform.
    The h=0 contact has already been removed in the upstream trace, so use
    all ages for returns to x=0. Their transform is negligible above 300.
    """
    p = sigma + 2j*np.pi*np.arange(nfreq)/period
    x,b = roots_legendre(nh)
    h = T*(x+1)/2
    w = weights(h,nt)*(b*T/(2*period))[:,None]
    taper = betainc(10,10,np.minimum(h/LENGTHS.min(),1.))
    weighted = np.exp(np.outer(p,h)) @ np.hstack((w,w*taper[:,None]))
    weighted[1:] *= 2
    window = betainc(8,8,np.minimum(2*(1-np.arange(nfreq)/nfreq),1.))
    ret = np.zeros((2,2))
    other = np.zeros((len(LENGTHS),2,2))
    unfiltered = np.zeros_like(other)
    for i,z in enumerate(p):
        at_zero, at_multiple = transform(z,n,keep)
        if z.imag<300:
            ret += np.outer(weighted[i,:2],at_zero).real
        term = (weighted[i,None,2:,None]*at_multiple[:,None,:]).real
        other += window[i]*term
        unfiltered += term
    return ret,other,unfiltered


def rows(grid):
    n,k,period,sigma,nfreq,nh,nt = grid
    ret,other,unfiltered = calculation(*grid)
    x,b = roots_legendre(nt)
    z = (1-D)*(x+1)/2
    first = (b*(z/(D+z))) @ np.column_stack((z, np.ones_like(z)))*T/4
    for i,ell in enumerate(LENGTHS):
        zero = ret/(4*ell)
        values = (other[i]+ret)/(4*ell)
        raw = (unfiltered[i]+ret)/(4*ell)
        row = dict(length=ell, T=T, d=D, kappa=1, legendre=n, modes=k,
                   period=period, sigma=sigma, frequencies=nfreq, h_order=nh,
                   t_order=nt, C=first[0]/ell, P1=first[1]/ell)
        for index,name,prefix in ((0,'B',''), (1,'P2','P_')):
            v = values[index]
            u = zero[index]
            row[name] = v.sum()
            row[name+'_raw'] = raw[index].sum()
            row[prefix+'same_sign'] = v[0]
            row[prefix+'opposite_sign'] = v[1]
            row[prefix+'same_section'] = u.sum()
            row[prefix+'same_section_same_sign'] = u[0]
            row[prefix+'same_section_opposite_sign'] = u[1]
            assert np.all(v>=-1.e-10) and np.all(v>=u-1.e-10)
            if ell>=T:
                assert np.all(v==u)
        assert 0<row['B']<(1-D)*row['P2']
        yield row


def extension(p, terms, damping, nt):
    """Laplace pairing on h<0 with an analytic, exponentially damped
    extension.  Exact continuous-time kernels have support at h>=0, so the
    extension adds zero to the final integral. This keeps the Fourier grid
    from having to resolve a sharp cutoff on the shortest flight length.
    """
    x,b = roots_legendre(nt)
    u = 1-A*(x+1)*T/2
    zeta = 1-D/u
    integrand = np.column_stack(((u-D)*zeta,zeta))

    def dz(j,v):
        return (j==0)-D*factorial(j)*A**j/v**(j+1)

    def product_at_zero(j):
        return np.array([(1-D)*dz(j,1)-(j*A*dz(j-1,1) if j else 0),dz(j,1)])

    # For h<0 use exp(damping*h) times the Taylor polynomial of
    # exp(-damping*h) W(h) at the origin. Compute derivatives of W by
    # differentiating under the t integral including its moving lower end.
    derivatives = []
    result = np.zeros((len(p),2),complex)
    for j in range(terms):
        v = ((T*b/2*dz(j,u))@integrand)*(-1)**j
        for i in range(j):
            v -= (-1)**i*product_at_zero(j-1-i)*dz(i,1)
        derivatives.append(v)
        cj = sum(comb(j,i)*(-damping)**(j-i)*derivatives[i] for i in range(j+1))
        result += ((-1)**j/(p[:,None]+damping)**(j+1))*cj[None,:]
    return result


def finite_part(nt):
    """Independent prediction from the angular heat kernel at zero lag
    subtracted before integration.  It is never used to compute B or P2.
    """
    amp = weights(np.array([0.]),nt)[0]
    x,b = roots_legendre(nt)
    h = T*(x+1)/2
    j = np.arange(0,int(np.ceil(8/np.sqrt(h.min())))+1,2)
    phi = np.exp(-np.outer(h,j*(j+1))) @ (2*j+1)
    reg = weights(h,nt)*phi[:,None]-amp[None,:]/(2*h[:,None])
    return amp,np.euler_gamma+np.log(T)+T*(b@reg)/amp


def short_rows(grid, lengths=None):
    n,k,sigma,period,nfreq,nh,nt,terms,damping = grid
    if lengths is None:
        lengths = .0025*2.**np.arange(6)
    else:
        lengths = np.asarray(lengths, dtype=float)
        if not np.all((lengths>0)&(lengths<T)) or np.any(np.diff(lengths)<=0):
            raise ValueError("Lengths must increase strictly inside (0,T)")
    x,g = roots_legendre(nh)
    h = (x+1)*T/2
    p = sigma+2j*np.pi*np.arange(nfreq)/period
    integral = np.exp(np.outer(p,h))@(weights(h,nt)*g[:,None]*(T/2))
    eta = (integral + extension(p,terms,damping,nt))/period
    eta[1:] *= 2
    window = betainc(8,8,np.minimum(2*(1-np.arange(nfreq)/nfreq),1.))
    acc = np.zeros((len(lengths),2))
    count = np.ceil(T/lengths)-1
    for i,z in enumerate(p):
        lam,north,south = projection(z,n,k)
        e = np.exp(-np.outer(lengths,lam))
        series = e*(-np.expm1(-np.outer(count*lengths,lam)))/(1-e)
        value = series @ (lam*(north+south)**2/2)
        if z.imag<300:
            # Upstream traces converge much faster than the other sections.
            value += lam[:12]@(south[:12]*(north[:12]+south[:12])/2)
        acc += window[i]*(value[:,None]*eta[i,None,:]).real
    coefs = acc/(4*lengths[:,None])
    amp, predicted = finite_part(nt)
    scaled = 8*lengths[:,None]**2*coefs/amp
    const = scaled+np.log(lengths[:,None])
    slope = (scaled[:-1]-scaled[1:])/np.log(lengths[1:]/lengths[:-1])[:,None]
    for i,l in enumerate(lengths):
        row = dict(length=l,T=T,d=D,kappa=1,legendre=n,modes=k,period=period,
                   sigma=sigma,frequencies=nfreq,h_order=nh,t_order=nt,
                   extension_terms=terms,extension_decay=damping)
        for idx,key in enumerate(('B','P2')):
            row[key] = coefs[i,idx]
            row[key+'_amplitude'] = amp[idx]
            row[key+'_finite_part'] = const[i,idx]
            row[key+'_predicted_limit'] = predicted[idx]
            row[key+'_slope'] = slope[i,idx] if i<len(slope) else ''
            assert row[key]>0
        yield row


def short_check():
    tables = []
    for grid in [(120,32,10.,2.,880,850,140,5,100),
                 (140,39,11.,2.,1080,1024,168,6,120)]:
        table = list(short_rows(grid))
        for row in table:
            print('N=%d l=%.4f B=%.12g P2=%.12g finite K=%.9g finite P=%.9g'
                  % (grid[0],row['length'],row['B'],row['P2'],
                     row['B_finite_part'],row['P2_finite_part']),flush=True)
        tables.append(table)
    for a,b in zip(*tables):
        for key in ('B','P2'):
            assert np.isclose(a[key],b[key],atol=1.e-10,rtol=1.e-6)
            assert abs(a[key+'_finite_part']-b[key+'_finite_part'])<2.e-6
    OUT.parent.mkdir(exist_ok=True,parents=True)
    with OUT.with_name('second_laplace_small.csv').open('w',encoding='utf8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(tables[0][0]))
        writer.writeheader()
        for table in tables:
            writer.writerows(table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--small',action='store_true',help='Write only second_laplace_small.csv')
    if parser.parse_args().small:
        return short_check()
    tables = []
    for grid in [(64,10,2.,12.,1100,840,100),
                 (80,12,1.8,15.,1100,960,140),
                 (88,13,2.,14.,1500,1200,180)]:
        table = list(rows(grid))
        for row in table:
            print('N=%d l=%.2f B=%.12g P2=%.12g same_sign=%.12g opposite_sign=%.12g'
                  % (grid[0],row['length'],row['B'],row['P2'],
                     row['same_sign'],row['opposite_sign']),flush=True)
        tables.append(table)
    for a,b in zip(tables[-2],tables[-1]):
        for key in ['B','P2','same_sign','opposite_sign','same_section']:
            assert np.isclose(a[key],b[key],atol=5.e-10,rtol=5.e-8)
    OUT.parent.mkdir(exist_ok=True,parents=True)
    with OUT.open('w',encoding='utf8',newline='') as file:
        writer = csv.DictWriter(file,fieldnames=list(tables[0][0]))
        writer.writeheader()
        for table in tables:
            writer.writerows(table)


if __name__=='__main__':
    main()
