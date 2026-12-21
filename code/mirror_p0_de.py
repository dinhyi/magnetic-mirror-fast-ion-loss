"""Unclipped survival from Mesa Dame, Ochs & Fisch (2025), Eq. (36).

The odd-mode expansion is evaluated by Poisson summation near birth and
directly elsewhere. The return value is normalized by *all* births, so its
first element already excludes particles born inside the two loss cones.
"""

from functools import lru_cache
from operator import index

import numpy as np
from scipy.special import erfi

from mirror_ratio_check import scattering_per_log_speed


@lru_cache(maxsize=4)
def _quadrature_grid(n):
    """Time variable t in [0,pi/2], with four substeps per output interval."""
    t = np.pi * np.arange(4*n + 1) / (8*n)
    cosine = np.cos(t)
    speed = np.sin(2*t)
    cosine[-1] = speed[-1] = 0.
    cosine.setflags(write=False)
    speed.setflags(write=False)
    return cosine, speed


def _mode_sum(I, h, a):
    """Normalized survival. a=2 arcsin(b)/pi, h=arccos(b), I=attenuation.

    With a held fixed *during summation* the sum is
        F(I) = (4a tan(h)/pi) sum_{j positive odd} exp(-j^2 I)/(j^2-a^2).
    Hence F(0)=1 and F' + a^2 F = -(4a tan(h)/pi) sum exp(-j^2 I).
    The odd theta sum is sqrt(pi)/(4 sqrt(I)) times
        1 + 2 sum_{k>=1} (-1)^k exp(-pi^2 k^2/(4I)).
    Below I=0.05 the first omitted image is less than 8e-22 relative to
    the leading term. At larger I the odd modes through j=29 suffice
    because the positive undamped coefficients sum to one.
    """
    split = np.searchsorted(I, 0.05)
    values = np.empty_like(I)
    z = a[:split]*np.sqrt(I[:split])
    values[:split] = np.exp(-z*z)*(1. - np.tan(h[:split])*erfi(z))
    if split < len(I):
        t = I[split:]
        angle = h[split:]
        width = a[split:]
        # Stable j=1 coefficient, including the removable limit at h=0.
        first = (2*width/(1+width))*np.sinc(angle/np.pi)/np.cos(angle)
        tail = np.zeros_like(t)
        width2 = width*width
        for j in range(29, 1, -2):
            tail += np.exp(-(j*j)*t)/(j*j-width2)
        values[split:] = first*np.exp(-t) + (4/np.pi)*width*np.tan(angle)*tail
    return values


def de_survival(xa, ratio, n):
    """Return n+1 values at x=xa+(1-xa)cos^2(pi*i/(2n)), i=0,...,n.

    The nonphysical endpoint rise in the printed approximation is kept
    intact for comparison with monotone postprocessing by the caller.
    """
    n = index(n)
    if n < 1 or not np.isfinite(ratio) or ratio <= 1:
        raise ValueError("Require a positive number of intervals and finite R > 1.")
    if not 0 < xa < 1 or scattering_per_log_speed(xa) <= 0:
        raise ValueError("Require 0 < xa < 1 and positive scattering on [xa,1].")
    cosine, speed = _quadrature_grid(n)
    x = xa + (1-xa)*cosine**2
    x[0], x[-1] = 1., xa
    # Factoring x^2 - xa^2 retains the small cone width near closure.
    h = np.arcsin(cosine*np.sqrt((1-xa)*(x+xa)/ratio)/x)
    a = 1. - (2/np.pi)*h
    integrand = (1-xa)*speed*scattering_per_log_speed(x)/(x*a*a)
    # Composite Boole quadrature, one panel per output interval.
    increments = (np.pi/(180*n))*(
        7*(integrand[:-1:4] + integrand[4::4])
        + 32*(integrand[1::4] + integrand[3::4])
        + 12*integrand[2::4])
    I = np.empty(n+1)
    I[0] = 0.
    np.cumsum(increments, out=I[1:])
    b0 = np.sqrt(1. - (1.-xa*xa)/ratio)
    survival = b0*_mode_sum(I, h[::4], a[::4])
    survival[0] = b0
    survival[-1] = b0*np.exp(-I[-1])
    return survival
