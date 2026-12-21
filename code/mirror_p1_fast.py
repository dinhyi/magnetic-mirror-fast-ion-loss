"""First escape from a moving DT mirror loss cone, compiled Volterra solver.

solve(xa, ratio, n) is compatible with mirror_volterra.solve. For repeated
mirror ratios at the same xa, use grid = prepare(xa, n), grid.solve(ratio).
The t array is the scattering clock. Physical seconds are in t_s.
Per-cell losses use all births as denominator and exclude prompt losses.
"""
from dataclasses import dataclass
from math import exp
from operator import index

import numpy as np
from numba import njit
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from mirror_ratio_check import scattering_per_log_speed
from mirror_volterra import mode_count, slowing_clock

E0 = 3500.  # keV
TAU_I, ZI, ZE = 2114.3, 233.33, 3819.5


def seconds(u):
    """Physical time for E/E0=u. Table 1, DT parameters."""
    return TAU_I/(3*ZE)*np.log((ZI+ZE)/(ZI+ZE*u**1.5))


@njit(nogil=True)
def _coefficients(k_max):
    # Rows k=1,...,k_max-1 advance l=2k to l+2. H_l=2P'_l/(l(l+1)).
    coeff = np.empty((k_max, 4))
    coeff[0, :] = 0.
    for k in range(1, k_max):
        l = 2.*k
        a = (2*l+3)/((l+1)*(l+2))
        c = (2*l+3)/((l+2)*(l+3))
        coeff[k, 0] = a*(2*l+1)
        coeff[k, 1] = a*l*(l-1)/(2*l-1)
        coeff[k, 2] = c*(2*l+1)
        coeff[k, 3] = c*(l-1)*(l-2)/(2*l-1)
    return coeff


@njit(nogil=True)
def _integrate(steps, edges, mids, counts, coeff, initial):
    """Advance even surviving moments, with in-place, per-call scratch arrays."""
    size = len(coeff)
    losses = np.empty(len(steps))
    diagonal = np.empty(len(steps))
    moments = np.empty(size)
    source = np.empty(size)
    b = edges[0]
    if len(initial):
        moments[:] = initial
    else:
        # The integral of P_l on [0,b] equals -(1-b²)H_l(b)/2 for l>=2 even.
        gap = (1.-b)*(1.+b)
        moments[0] = b
        slope, delta_slope = b, 0.
        for k in range(1, size):
            moments[k] = -0.5*gap*slope
            delta_slope = coeff[k, 3]*delta_slope - coeff[k, 2]*gap*slope
            slope += delta_slope
    mass = moments[0]
    previous = size
    for i in range(len(steps)):
        step = steps[i]
        b, mid = edges[i+1], mids[i]
        gap = (1.-b)*(1.+b)
        mid_gap = (1.-mid)*(1.+mid)
        count = counts[i]
        for k in range(previous, count):
            moments[k] = 0.
        previous = count
        # Start at l=2. Keep the increment itself to avoid subtracting two
        # close values of P_l near b=1. H_2=b and its first multiplier is 0.
        delta_value = -1.5*mid_gap
        value = 1.+delta_value
        slope, delta_slope = b, 0.
        numerator, denominator = moments[0], 1.
        source[0] = 1.
        # e_{l+2}/e_l = exp[-step*(2l+3)], and its successive ratios
        # are exp(-4*step). Restart every 32 terms to limit roundoff.
        ratio_step = exp(-4.*step)
        for k in range(1, count):
            l = 2.*k
            if k % 32 == 1:
                damp = exp(-0.5*step*l*(l+1.))
                ratio = exp(-step*(2*l+3.))
            else:
                damp *= ratio
                ratio *= ratio_step
            weight = (0.5*(1.+b))*(2*l+1)*slope
            moments[k] *= damp*damp
            source[k] = value*damp
            numerator += weight*moments[k]
            denominator += weight*source[k]
            delta_value = coeff[k, 1]*delta_value - coeff[k, 0]*mid_gap*value
            value += delta_value
            delta_slope = coeff[k, 3]*delta_slope - coeff[k, 2]*gap*slope
            slope += delta_slope
        diagonal[i] = (1.-b)*denominator
        if not diagonal[i] > 0.:
            raise ArithmeticError("Non-positive Volterra diagonal")
        loss = numerator/denominator
        losses[i] = loss
        for k in range(count):
            moments[k] -= loss*source[k]
    return losses, diagonal, mass-moments[0], moments[0]


def _setup(times, tol):
    steps = np.diff(times)
    if (len(steps) == 0 or not np.isfinite(steps).all() or steps.min() <= 0.
            or not 0. < tol < 1. or tol*steps.max() >= 32.):
        raise ValueError("Require increasing finite times and a valid heat-kernel tolerance")
    counts = mode_count(steps, tol)
    return steps, counts, _coefficients(int(counts.max()))


def _first_hit(steps, edges, mids, counts, coeff, initial=None):
    if (not np.all((edges > 0.) & (edges < 1.))
            or not np.all((mids > 0.) & (mids < 1.))):
        raise ValueError("Require 0 < b < 1, including the final collocation node")
    mass = np.empty(0)
    if initial is not None:
        mass = np.ascontiguousarray(initial(2*np.arange(len(coeff)), edges[0]), dtype=float)
        if mass.shape != (len(coeff),) or not np.all(np.isfinite(mass)):
            raise ValueError("Initial moments must be one finite value per even degree")
    p, diag, loss, survivor = _integrate(steps, edges, mids, counts, coeff, mass)
    if (not np.all(np.isfinite(p)) or p.min() < -1e-13 or survivor < -1e-13
            or not np.all(np.isfinite(diag)) or abs(loss-p.sum()) > 1e-12):
        raise ArithmeticError(("Invalid probabilities", p.min(), survivor, loss-p.sum()))
    return p, diag


def first_hit(times, edges, mids, tol=1e-12, initial=None):
    """User-supplied geometry. Optional initial(ell,b) returns even moments."""
    t, b, c = [np.ascontiguousarray(v, dtype=float) for v in (times, edges, mids)]
    if t.ndim != 1 or t.shape != b.shape or c.shape != (t.size-1,):
        raise ValueError("Require one edge per time and one midpoint per interval")
    steps, counts, coeff = _setup(t, tol)
    return _first_hit(steps, b, c, counts, coeff, initial)


def terminal_kinetic(result):
    """K per initial energy, including prompt escape and subtracting the barrier."""
    d = result["xa"]**2
    return (1. - d)*result["prompt"] + result["W"] - d*result["P"]


@dataclass(frozen=True)
class Grid:
    xa: float
    total: float
    times: np.ndarray
    u: np.ndarray
    mid_u: np.ndarray
    t_s: np.ndarray
    mid_t_s: np.ndarray
    cuts: dict
    steps: np.ndarray
    counts: np.ndarray
    coeff: np.ndarray

    def ratio_for_kinetic(self, target, lower, upper):
        """Invert K(R) within a supplied bracket. Refine n to test grid error."""
        if not 0. < target < 1. - self.xa**2:
            raise ValueError("Use a fraction strictly between 0 and 1 - xa**2")
        if not 1. < lower < upper or not np.isfinite(upper):
            raise ValueError("Require finite bounds 1 < lower < upper")

        def difference(ratio):
            return terminal_kinetic(self.solve(ratio)) - target

        left, right = difference(lower), difference(upper)
        if left < 0. or right > 0.:
            raise ValueError(f"Target {target} outside bracket: K({lower})={left+target}, "
                             f"K({upper})={right+target}. Change bounds or refine n.")
        return brentq(difference, lower, upper, xtol=1.e-8)

    def solve(self, ratio):
        """Solve at one mirror ratio. Scratch space is local to each call."""
        if not np.isfinite(ratio) or ratio <= 1.:
            raise ValueError("Require finite R > 1")
        edges = np.sqrt(1.-(1.-self.xa**2/self.u)/ratio)
        mids = np.sqrt(1.-(1.-self.xa**2/self.mid_u)/ratio)
        p, diagonal = _first_hit(self.steps, edges, mids, self.counts, self.coeff)
        w = self.mid_u*p
        mt = self.mid_t_s*p
        P, W = p.sum(), w.sum()
        if P <= 0.:
            raise ArithmeticError("No resolved loss mass")
        b = edges[-1]
        delta = self.total-self.times[-1]
        tail = 2*(b*delta+np.sqrt((b*delta)**2+(1-b*b)*delta))
        return dict(xa=self.xa, R=ratio, T=self.total, t=self.times.copy(), u=self.u.copy(),
                    cuts=self.cuts.copy(), prompt=1-edges[0], p=p, w=w,
                    tail_P=tail, tail_W=self.u[-1]*tail, min_diagonal=diagonal.min(),
                    min_mass=p.min(), negative_mass=np.maximum(-p, 0.).sum(),
                    t_s=self.t_s.copy(), mt_s=mt, P=P, W=W, mean_E_keV=E0*W/P,
                    mean_time_s=mt.sum()/P)


def prepare(xa, n=4096, tol=1e-12, cuts_keV=()):
    """Build one reusable scattering grid. The last zero-area cap is omitted."""
    n = index(n)
    if n < 4:
        raise ValueError("Require at least four time nodes")
    xa = float(xa)
    total, energy = slowing_clock(xa)
    times = total*np.sin(np.pi*np.arange(n)/(2*n))**2
    cuts = {0: E0, n-1: E0*xa**2}
    for value in cuts_keV:
        if not np.isfinite(value):
            raise ValueError("Energy cuts must be finite")
        if not E0*xa**2 < value < E0:
            continue
        speed = np.sqrt(value/E0)
        target = quad(lambda x: scattering_per_log_speed(x)/x, speed, 1.,
                      epsabs=1e-14, epsrel=1e-13)[0]
        i = int(np.argmin(abs(times-target)))
        if i in cuts:
            raise ValueError("Energy cuts too close together. Increase n.")
        times[i] = target
        cuts[i] = value
    u = energy(times)
    mid_u = energy(0.5*(times[1:]+times[:-1]))
    steps, counts, coeff = _setup(times, tol)
    return Grid(xa, total, times, u, mid_u, seconds(u), seconds(mid_u),
                cuts, steps, counts, coeff)


def solve(xa, ratio, n=4096, tol=1e-12, cuts_keV=()):
    """One DT calculation, including all grid setup. No global result cache."""
    return prepare(xa, n, tol, cuts_keV).solve(ratio)


def spectrum(result, bins=128):
    """Compare to P0 on common energy and physical-time edges.

    Interpolate cumulative mass on the cosine speed grid. Stop at the final
    computed cumulative mass, without assigning any invented tail mass.
    """
    bins = index(bins)
    xa = result["xa"]
    x = np.sqrt(result["u"])
    r = (2/np.pi)*np.arccos(np.sqrt(np.clip((x-xa)/(1-xa), 0., 1.)))
    if bins < 1 or r[-1] < 1.-1./bins:
        raise ValueError("Increase n or use fewer bins to resolve the final interior edge")
    edges = np.arange(bins+1)/bins
    u = (xa+(1.-xa)*np.cos(np.pi*edges/2)**2)**2
    u[0], u[-1] = 1., xa**2
    time = seconds(u)
    cumulative = np.r_[0., np.cumsum(result["p"])]
    interp = PchipInterpolator(r, cumulative, extrapolate=False)
    F = np.r_[interp(edges[:-1]), result["P"]]
    dp = np.diff(F)
    if not np.isfinite(dp).all() or dp.min() < -1e-12:
        raise ArithmeticError("Invalid bin mass")
    return dict(E_edges_keV=E0*u, t_edges_s=time, F=F, dP=dp,
                conditional_per_keV=dp/(-E0*np.diff(u)*result["P"]),
                conditional_per_s=dp/(np.diff(time)*result["P"]))
