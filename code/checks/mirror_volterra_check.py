"""Two continuous benchmarks independent of the DT grid solutions."""
import sys
from pathlib import Path

import numpy as np
from scipy.special import legendre_p_all

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_volterra import first_hit, uniform_moments, write_csv


def quadratic_moments(ell, b):
    """Initial density proportional to (2 - 3m²) on [0, sqrt(2/3)].

    Integrate L(2-3m²) = 6(1-(2-3m²)) against P_l by parts.
    The resonant integral l=2 is evaluated directly.
    """
    integrals = uniform_moments(ell, b)
    values = legendre_p_all(int(ell[-1]), b)[0, ::2]
    out = -6*(integrals+b*(1-b*b)*values)
    valid = ell != 2
    out[valid] /= ell[valid]*(ell[valid]+1)-6
    out[~valid] = (3*b**3-2*b-9*b**5/5)/2
    return out/(2*b**3)


def moving(n):
    total = np.log(2.)/6
    times = total*np.sin(np.pi*np.arange(n)/(2*n))**2
    mid_times = (times[1:]+times[:-1])/2
    def boundary(t):
        return np.sqrt((1+np.exp(6*t))/3)
    edges = boundary(times)
    losses, _ = first_hit(times, edges, boundary(mid_times), initial=quadratic_moments)
    u = 2*np.exp(-6*times)
    norm = 2*edges[0]**3
    f = 1-u*edges**3/norm
    def primitive(z):
        return ((z-1)*np.sqrt(z*(z+2))-3*np.arccosh(z+1))/(2*np.sqrt(3.))
    w = (primitive(2.)-primitive(u))/(6*norm)
    return dict(max_abs_F=np.max(abs(losses.cumsum()-f[1:])),
                max_abs_W=np.max(abs((losses*np.exp(-6*mid_times)).cumsum()-w[1:])),
                max_abs_bin=np.max(abs(losses-np.diff(f))),
                sum_abs_bin=np.sum(abs(losses-np.diff(f))))


def fixed(n):
    """Uniform density and a fixed cap. Min-max bounds the unretained modes."""
    b = 1/np.sqrt(3.)
    times = 0.5*(np.arange(n+1)/n)**2
    losses, _ = first_hit(times, np.full(n+1, b), np.full(n, b))
    s = times[-1]
    principal = (5*b/6)*np.exp(-6*s)
    remainder = (b/6)*np.exp(-9*np.pi**2*s/2)
    return dict(fixed_abs_P_upper=abs(b-losses.sum()-principal)+remainder)


if __name__ == "__main__":
    rows = []
    for n in (512, 1024, 2048, 4096):
        row = dict(n=n, **moving(n), **fixed(n))
        rows.append(row)
        print(row)
    for key in list(rows[0])[1:]:
        if not rows[-1][key] < rows[0][key]:
            raise ArithmeticError(f"No refinement improvement in {key}")
    write_csv("mirror_volterra_check.csv", rows)
