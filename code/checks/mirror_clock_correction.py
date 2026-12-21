"""Compare the two crossing rules (full pair terms), then sample local bridges.
Run from the repository root with python code/checks/mirror_clock_correction.py.
"""
import csv
import math
from mirror_second_laplace import weights, short_rows, OUT, T
import numpy as np
from scipy.special import zeta
from scipy.interpolate import CubicSpline

LENGTHS = np.array([.000625, .0009375, .00125, .001875, .0025, .00375, .005, .0075, .01, .02, .04, .08])
GRIDS = [(236,76,12.,2.,1850,1720,236,7,140), (266,88,11.,2.,2070,1920,252,8,160)]
LABELS = ('energy','number')


def write(rows, filename):
    OUT.parent.mkdir(exist_ok=True, parents=True)
    with OUT.with_name(filename).open('w', encoding='utf-8',newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def regular(length, order):
    h = length*np.arange(1,math.ceil(T/length))
    j = np.arange(0,2+math.ceil(math.sqrt(46/length)),2)
    heat = np.exp(-np.outer(h,j*(j+1)))@(2*j+1)
    return heat @ weights(h,order)/(4*length)


def flight():
    results = []
    for grid in GRIDS:
        D = weights(np.zeros(1),grid[6])[0]
        for row in short_rows(grid,LENGTHS):
            length = row['length']
            reg = regular(length,grid[6])
            for i,key in enumerate(('B','P2')):
                b = row[key]
                results.append(dict(length=length,weight=LABELS[i],legendre=grid[0],
                    frequencies=grid[4],D=D[i],B=b,B_regular=reg[i],difference=b-reg[i],
                    scaled=-48*length*(b-reg[i])/D[i],
                    finite_slope=(row[key+'_finite_part']-row[key+'_predicted_limit'])/length))
            print(grid[0],length, *(round(r['scaled'],9) for r in results[-2:]), flush=True)
    write(results,'clock_pairs.csv')
    return results


def paired_bridges(paths=262144, steps=256, batch=1024, seed=731043):
    """Two-dimensional Brownian bridges, paired at 64, 128 and 256 intervals.
    Cap kill at .8 rad.  Root h=x/mean(cos(theta)) is evaluated by Newton.
    V=(1+csc(theta)^2-1/theta^2)/4 is analytic inside the cap.
    """
    assert paths%batch==0 and steps%4==0
    xs = np.array([.01,.005,.0025,.00125,.000625])
    cap = .8
    h_max = xs/np.cos(cap)
    times = np.linspace(0,h_max.max(),501)
    W = CubicSpline(times,weights(times,180))
    D = W(0.)
    rng = np.random.default_rng(seed)
    u = np.arange(1,steps+1)/steps
    j = np.arange(11)
    coscoef = np.array([(-2.)**i/math.factorial(2*i) for i in j])
    vcoef = 2.**j*(2*j+1)*zeta(2*j+2,1)/(2*np.pi**(2*j+2))
    vcoef[0] += .25
    def evalpoly(c,h):
        v = c[-1,:,None]
        for x in c[-2::-1]:
            v = v*h+x[:,None]
        return v
    # Additional test with beta=1.5-s. Uniform start times, independent of bridges.
    from scipy.special import roots_legendre
    rng_s = np.random.default_rng(seed+1)
    def gap(s):
        return np.maximum(0.,1.-1.98*s-.01)
    def g(s):
        z = gap(s)
        return z*z/(z+.01)
    def a(s):
        z = gap(s)
        return (1.5-s)*z/(z+.01)
    points, wg = roots_legendre(256)
    s_grid = T*(points+1)/2
    D_star = T/2*(wg@(a(s_grid)*g(s_grid)))
    totals = []
    for _ in range(paths//batch):
        b = rng.standard_normal((2,batch,steps)).cumsum(axis=2)/math.sqrt(steps)
        b -= u*b[:,:,-1:]
        b2 = (b*b).sum(axis=0)
        s = T*rng_s.random((batch,1))
        beta = 1.5-s
        h0 = 2*xs/(beta+np.sqrt(beta**2-2*xs))
        meshes = []
        for stride in (4,2,1):
            radii = b2[:,stride-1::stride]
            # All sampled paths used here lie on the monotone branch.
            assert np.max(2.04*h_max.max()*radii)<cap**2
            powers = np.empty((len(j),batch))
            tilted = np.empty_like(powers)
            power = np.ones_like(radii)
            for k in j:
                powers[k] = power.mean(axis=1)
                tilted[k] = power@u[stride-1::stride]/radii.shape[1] if k else .5
                power *= radii
            m = coscoef[:,None]*powers
            c = (j+1)[:,None]*m
            v = vcoef[:,None]*powers
            h = xs.copy()
            for _ in range(5):
                h = h-(h*evalpoly(m,h)-xs)/evalpoly(c,h)
            assert np.max(np.abs(h*evalpoly(m,h)-xs))<1e-15
            assert (h<=h_max).all()
            real = W(h)*(np.exp(h*evalpoly(v,h))/(h*evalpoly(c,h)))[:,:,None]
            regular_part = W(xs)*(np.exp(xs*evalpoly(v,xs))/xs)[:,:,None]
            # At fixed bridge, x=h integral (beta-h*t) cos(theta(t)) dt.
            pol = np.zeros((len(j)+1,batch))
            pol[:-1] = beta.T*m
            pol[1:] -= coscoef[:,None]*tilted
            deriv = np.arange(1,len(j)+2)[:,None]*pol
            hv = h0
            for _ in range(5):
                hv = hv-(hv*evalpoly(pol,hv)-xs)/evalpoly(deriv,hv)
            assert np.max(np.abs(hv*evalpoly(pol,hv)-xs))<1e-15
            assert (hv<=1.02*h_max).all()
            p = (beta-hv)*g(s+hv)*np.exp(hv*evalpoly(v,hv))/(hv*evalpoly(deriv,hv))
            p0 = g(s+h0)*np.exp(h0*evalpoly(v,h0))/h0
            variable = 3*T*a(s)*(p-p0)/D_star
            meshes.append(np.dstack((3*(real-regular_part)/D,variable)))
        totals.append(np.stack(meshes,axis=1))
    samples = np.concatenate(totals)
    averages = samples.mean(axis=0)
    errors = samples.std(axis=0,ddof=1)/math.sqrt(paths)
    paired = (samples-samples[:,-1:]).std(axis=0,ddof=1)/math.sqrt(paths)
    rows = []
    for k,stride in enumerate((4,2,1)):
        for i,x in enumerate(xs):
            for d,key in enumerate((*LABELS,"variable_energy")):
                rows.append(dict(x=x,weight=key,paths=paths,steps=steps//stride,
                    seed=seed,D_star=(*D,D_star)[d],scaled=averages[k,i,d],se=errors[k,i,d],
                    difference_to_fine=averages[k,i,d]-averages[-1,i,d],
                    paired_se=paired[k,i,d]))
    write(rows,'clock_bridges.csv')
    print('Bridge: means at smallest x, standard errors, matched coarse minus fine')
    print(averages[:,-1,:], errors[-1,-1,:], paired[:,-1,:])
    assert np.max(abs(averages[-1,-1,:]-1)) < 4*errors[-1,-1,:].max()+.003
    return rows


def dt_scale():
    """Evaluate only the first length correction, not the full pair term at 10 m."""
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from mirror_second_dt import coeff, T as T_dt, finite_part
    from scipy.special import roots_legendre
    rows = []
    for n in (96,192,384):
        x,b = roots_legendre(n)
        s = T_dt*(1+x)/2
        a,w,k = coeff(s,True)
        lead = T_dt/2*(b@(a*a*k*w))
        base = finite_part(n,True,10.)
        delta = -lead/480
        rows.append(dict(nodes=n,D_star=lead,change=delta,B_short=base['B_short'],
                         relative=delta/base['B_short']))
    print(rows[-1])
    write(rows,'clock_dt.csv')


if __name__=='__main__':
    flight()
    paired_bridges()
    dt_scale()
