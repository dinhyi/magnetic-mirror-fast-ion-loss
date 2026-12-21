"""Moving angular finite volumes for the two printed stochastic models.

Independent variable r in [0,1], x=xa+(1-xa)*cos(pi*r/2)**2. The cell
variable is probability mass per initial birth. The angle alpha is measured
from the equator. For u=alpha/width the conservative flux is
    D f_u + (u width'/width + sphere * D width tan(u width)) f.
The sphere flag can also be -1 for the drift-free xi control in Li (2026).
This is the equation used in mirror_operator.evolve, with nonuniform cells,
a nonsingular clock at closure and second-order, L-stable time stepping.
"""
from functools import lru_cache
from math import tan

import numpy as np
from numba import njit

from mirror_ratio_check import scattering_per_log_speed

GAMMA = 1-1/np.sqrt(2.)


@lru_cache(maxsize=8)
def time_grid(n):
    # Subcycle near birth: there is an integrable inverse-square-root flux.
    repeats = np.maximum(1, np.rint(64./(1+np.arange(n))).astype(int))
    indices = repeats.cumsum()
    intervals = np.repeat(1/(n*repeats), repeats)
    right = intervals.cumsum()
    right[-1] = 1.
    return intervals, np.column_stack((right-(1-GAMMA)*intervals,right)), indices


def coefficients(xa, ratio, stages):
    cosine = np.cos(np.pi*stages/2)
    cosine[-1,-1] = 0.
    sine = np.sin(np.pi*stages/2)
    x = xa+(1-xa)*cosine**2
    # sin(h) = cosine*scale. Cancel cosine analytically in width'.
    scale = np.sqrt((1-xa)*(x+xa)/ratio)/x
    sh = cosine*scale
    width = np.arccos(sh)
    wp = (np.pi*(1-xa)*sine*xa**2 /
          (ratio*x**3*np.sqrt(1-sh**2)*scale))
    ds = np.pi*(1-xa)*sine*cosine*scattering_per_log_speed(x)/x
    return width, wp/width, ds/(width*width)


@njit(nogil=True)
def integrate(mass, face, intervals, angles, motion, diffusion, sphere):
    # The two stage equations are tridiagonal conservative M-matrices.
    n = len(mass)
    du = np.diff(face)
    loss = np.empty(len(intervals))
    rhs = np.empty(n)
    diag = np.empty(n)
    upper = np.empty(n)
    lower = np.empty(n)
    previous = np.empty(n)
    min_mass = mass.min()
    for i in range(len(intervals)):
        h = intervals[i]
        previous[:] = mass
        rhs[:] = mass
        exit1 = 0.
        for stage in range(2):
            width = angles[i,stage]
            drift = motion[i,stage]
            d = diffusion[i,stage]
            diag[:] = 1.
            for k in range(n-1):
                u = face[k+1]
                c = drift*u
                if sphere:
                    c += sphere*(d*width*tan(u*width))
                span = du[k]+du[k+1]
                # Linear face value. For convection-dominated faces enforce
                # nonnegative transition rates, preserving constant flux c*f.
                conduct = 2*d/span
                outward = max(0., -c, conduct-c*du[k+1]/span)
                inward = outward+c
                lo = GAMMA*h*outward/du[k]
                up = GAMMA*h*inward/du[k+1]
                diag[k] += lo
                diag[k+1] += up
                lower[k] = -lo
                upper[k] = -up
            escape = 2*d/du[-1]**2
            diag[-1] += GAMMA*h*escape
            for k in range(1,n):
                factor = lower[k-1]/diag[k-1]
                diag[k] -= factor*upper[k-1]
                rhs[k] -= factor*rhs[k-1]
            mass[-1] = rhs[-1]/diag[-1]
            for k in range(n-2,-1,-1):
                mass[k] = (rhs[k]-upper[k]*mass[k+1])/diag[k]
            min_mass = min(min_mass,mass.min())
            if stage == 0:
                exit1 = escape*mass[-1]
                for k in range(n):
                    rhs[k] = previous[k]+((1-GAMMA)/GAMMA)*(mass[k]-previous[k])
            else:
                loss[i] = h*((1-GAMMA)*exit1+GAMMA*escape*mass[-1])
    return loss, mass.sum(), min_mass


def solve_angles(xa,ratio,n,m):
    """Return cumulative survival at n+1 nodes in sphere, flat order."""
    h, stages, indices = time_grid(n)
    width,motion,diffusion = coefficients(xa,ratio,stages)
    b0 = np.sqrt(1-(1-xa**2)/ratio)
    z = np.linspace(0,1,m+1)
    faces = z*(1.99-0.99*z)
    faces[-1] = 1.
    initial = np.diff(np.sin(np.arcsin(b0)*faces))
    out = []
    for sphere in (True,False):
        loss, remaining, minimum = integrate(initial.copy(),faces,h,width,motion,diffusion,sphere)
        balance = abs(loss.sum()+remaining-b0)
        if (not np.isfinite(balance) or balance>5e-8 or
                loss.min() < -1e-11 or minimum < -1e-9):
            raise ArithmeticError((xa,ratio,n,m,sphere,balance,loss.min(),minimum))
        out.append(b0-np.r_[0.,np.cumsum(loss)[indices-1]])
    return np.array(out)
