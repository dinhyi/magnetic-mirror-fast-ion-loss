"""Independent cumulative first-passage benchmarks for the Table 1 DT model.

All fractions refer to all births. The density at birth is uniform in |mu|
up to b0. Exclude prompt losses, including at the first sample.

The sphere uses the conservative atanh mesh of mirror_large_ratio, clustered
towards the loss cone. The flat angular update uses a Gaussian first-passage
integral equation. Neither solver reconstructs a spectrum by differentiation.
"""
import csv
import os
from pathlib import Path

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import ndtr

from mirror_large_ratio import GAMMA, step_matrix, trajectory
from mirror_ratio_check import scattering_per_log_speed

ROOT = Path(__file__).resolve().parents[2]
CASES = ((.1, 2), (.1, 5), (.1, 10), (.1, 50), (.1, 100),
         (.16, 6), (.3, 5), (.5, 20), (.9, 2))
SAMPLES = np.arange(129) / 128.
LEVELS = (1024, 2048, 4096)


def speeds(xa):
    x = xa + (1-xa)*np.cos(np.pi*SAMPLES/2)**2
    x[0], x[-1] = 1., xa
    return x


def align(grid, targets):
    """Include output abscissae as mesh edges to avoid interpolation bias."""
    index = np.searchsorted(0.5*(grid[:-1]+grid[1:]), targets)
    if np.any(np.diff(index) <= 0):
        raise ValueError("Increase n to resolve all requested samples")
    grid[index] = targets
    if np.any(np.diff(grid) <= 0):
        raise ValueError("Invalid grid")
    return grid, index


def sphere(xa, ratio, n, qmax=34.):
    """Conserve cell masses using the two-stage L-stable SDIRK method.

    q=-log((x^2-xa^2)/(1-xa^2)). Use the outward mass flux to compute
    losses and independently check them against the remaining mass.
    """
    x = speeds(xa)
    q = np.empty_like(x)
    q[0], q[-1] = 0., qmax
    q[1:-1] = -np.log((x[1:-1]**2-xa**2)/(1-xa**2))
    grid, take = align(qmax*np.linspace(0., 1., 2*n+1)**4, q)
    h = np.diff(grid)
    stages = np.column_stack((grid[:-1]+GAMMA*h, grid[1:]))
    _, rate, a, ell_rate = trajectory(stages, xa, "DT")
    z = 1-np.linspace(1., 0., n+1)**1.6
    L = np.log(ratio)
    b0 = np.sqrt(1.-(1.-xa**2)/ratio)
    mass = step_matrix(z, L, 1-xa**2, 0., 0., 0.)[1]
    loss = np.zeros_like(grid)
    balance = 0.
    min_f = 1.
    for i, dq in enumerate(h):
        rhs = mass
        loss[i+1] = loss[i]
        for j, weight in enumerate((1-GAMMA, GAMMA)):
            mat, volume, flux = step_matrix(z, L, a[i,j], ell_rate[i,j],
                                            rate[i,j], GAMMA*dq)
            density = solve_banded((1, 1), mat, rhs, check_finite=False)
            min_f = min(min_f, density.min())
            stage_mass = volume*density
            loss[i+1] += weight*dq*flux*density[-1]
            if j == 0:
                rhs = mass + ((1-GAMMA)/GAMMA)*(stage_mass-mass)
        mass = stage_mass
        balance = max(balance, abs(mass.sum()+loss[i+1]-b0))
    if not np.isfinite(loss).all() or balance > 2e-8 or min_f < -1e-9:
        raise ArithmeticError((xa, ratio, n, balance, min_f))
    # The last grid point approximates closure. For the DT coefficients,
    # ds/d(-log x) <= (140.14+16.369)/(2*233.33). The remaining loss is
    # bounded by the fixed-cone short-interval estimate with density <= 1.
    gap = (1-xa**2)*np.exp(-qmax)/xa**2
    remaining = .5*np.log1p(gap)*(140.14+16.369)/(2*233.33)
    cap = gap/((1+gap)*ratio)
    tail = 2*(remaining+np.sqrt(remaining**2+cap*remaining))
    return loss[take], dict(balance=balance, min_f=min_f, tail_bound=tail)


def gauss(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    return (nodes+1)/2, weights/2


def boundary(u, xa, ratio):
    """Angle alpha=|theta-pi/2| at the absorbing boundary."""
    gap = (1-xa)*np.sin(np.pi*(1-u)/2)**2
    x = xa+gap
    return np.pi/2 - np.arcsin(np.sqrt(gap*(x+xa)/ratio)/x)


def clock_increment(left, right, xa):
    """Integrate ds/du on [left,right] without subtracting close clocks."""
    nodes, weights = gauss(6)
    width = right-left
    u = left[...,None]+width[...,None]*nodes
    x = xa+(1-xa)*np.cos(np.pi*u/2)**2
    speed = (1-xa)*np.pi/2*np.sin(np.pi*u)
    return width*np.sum(speed*scattering_per_log_speed(x)/x*weights, axis=-1)


def free_exterior(b, start, time):
    """Free probability outside [-b,b] at time s, for all initial survivors.

    The unfolded density is cos(z)/2 on [-start,start]. Symmetry cancels
    the half when both exterior tails are added. Scale by sqrt(2s) before
    quadrature so the initial layer is resolved even for tiny time steps.
    """
    sigma = np.sqrt(2*time)
    lower = (b-start)/sigma
    upper = np.minimum(13., (b+start)/sigma)
    nodes, weights = gauss(48)
    y = lower[:,None]+(upper-lower)[:,None]*nodes
    value = np.cos(b[:,None]-sigma[:,None]*y)*ndtr(-y)
    return sigma*(upper-lower)*(value@weights)


def flat(xa, ratio, n, fixed=False):
    """Fortet equation for a reflecting Brownian motion of variance 2s.

    If a hit occurs at v then the free probability of being outside at u is
    Q((B(u)-B(v))/sqrt(2 ds)) + Q((B(u)+B(v))/sqrt(2 ds)).
    Use constant hit density per u panel with two-point Gauss quadrature
    in the history and a square-root substitution on the latest panels.
    """
    # u determines x=xa+(1-xa)*cos(pi*u/2)^2. Grade u quadratically at
    # closure and keep all 129 output abscissae as exact panel boundaries.
    r = np.linspace(0., 1., n+1)
    u, take = align(r+r*r*(1-r), SAMPLES)
    B = boundary(u, xa, ratio)
    if fixed:
        B.fill(B[0])
    ds = clock_increment(u[:-1], u[1:], xa)
    s = np.r_[0., np.cumsum(ds)]
    rem = np.r_[np.cumsum(ds[::-1])[::-1], 0.]
    exterior = free_exterior(B[1:], B[0], s[1:])
    if np.any(ds <= 0):
        raise ArithmeticError("The scattering clock must increase")

    def panels(order, square_root):
        nodes, weights = gauss(order)
        if square_root:
            nodes, weights = 1-nodes**2, 2*nodes*weights
        v = u[:-1,None]+np.diff(u)[:,None]*nodes
        bv = np.full_like(v, B[0]) if fixed else boundary(v, xa, ratio)
        # Use the remaining clock near closure, where s(u)-s(v) is tiny.
        from_start = s[:-1,None]+clock_increment(u[:-1,None], v, xa)
        to_end = rem[1:,None]+clock_increment(v, u[1:,None], xa)
        return bv, from_start, to_end, weights

    history = panels(2, False)
    recent = panels(10, True)
    losses = np.zeros(n)
    min_diagonal = 1.
    for i in range(1, n+1):
        def kernel(data, section):
            bv, start, end, weights = data
            delta = s[i]-start[section] if s[i] <= rem[i] else end[section]-rem[i]
            inv = 1/np.sqrt(2*delta)
            values = ndtr((bv[section]-B[i])*inv)+ndtr((-bv[section]-B[i])*inv)
            return values@weights

        first = max(0, i-8)
        tail = kernel(recent, slice(first, i))
        residual = exterior[i-1]-np.dot(tail[:-1], losses[first:i-1])
        if first:
            residual -= np.dot(kernel(history, slice(0, first)), losses[:first])
        min_diagonal = min(min_diagonal, tail[-1])
        losses[i-1] = residual/tail[-1]
    if not np.isfinite(losses).all() or min_diagonal <= 0:
        raise ArithmeticError((xa, ratio, n, min_diagonal))
    return np.r_[0., np.cumsum(losses)][take], dict(min_diagonal=min_diagonal,
                                                    min_panel=losses.min())


def check_fixed_flat():
    """Compare Fortet against the exact cosine series for a stationary wall."""
    for xa, ratio in ((.1, 2), (.9, 2), (.1, 100)):
        B = boundary(0., xa, ratio)
        times = np.cumsum(clock_increment(SAMPLES[:-1], SAMPLES[1:], xa))
        omega = (np.arange(8192)+.5)*np.pi/B
        # Project cos(alpha) onto modes with reflection at 0, absorption at B.
        weights = 2*np.cos(B)/(B*(omega**2-1))
        exact = np.sin(B)-np.exp(-times[:,None]*omega**2)@weights
        result, _ = flat(xa, ratio, LEVELS[-1], fixed=True)
        error = max(abs(result[1:]-exact))
        print(f"fixed flat xa={xa:g} R={ratio} max_error={error:.3e}")
        if error > 2e-9:
            raise ArithmeticError("Stationary-wall test failed")


def audit():
    """Use raw F for bin masses. Extrapolants estimate error only.

    At high barriers tiny terminal losses can be smaller than the errors
    in the Richardson combination, so its increments need not stay positive.
    """
    rows = []
    for xa, ratio in CASES:
        x = speeds(xa)
        b0 = np.sqrt(1-(1-xa**2)/ratio)
        for solver in (sphere, flat):
            previous = previous_extrap = None
            for n in LEVELS:
                values, diagnostic = solver(xa, ratio, n)
                if (values[0] != 0 or values[-1] > b0 or
                    np.diff(values).min() < -1e-12 or
                    diagnostic.get("min_panel", 0.) < -1e-12 or
                    diagnostic.get("tail_bound", 0.) > 1e-12):
                    raise ArithmeticError((xa, ratio, solver.__name__, n, diagnostic))
                extrap = None
                detail = ""
                if previous is not None:
                    extrap = (4*values-previous)/3
                    change = np.abs(values-previous)
                    detail = f" change={change.max():.3e} at i={change.argmax()}"
                if previous_extrap is not None:
                    detail += f" extrap_change={max(abs(extrap-previous_extrap)):.3e}"
                print(f"{solver.__name__:6s} xa={xa:g} R={ratio:3d} n={n} "
                      f"P={values[-1]:.12f}{detail} {diagnostic}", flush=True)
                for i, value in enumerate(values):
                    rows.append(dict(xa=xa, R=ratio, model=solver.__name__, n=n,
                                     i=i, F=value, x=x[i],
                                     F_extrapolated="" if extrap is None else extrap[i],
                                     **diagnostic))
                previous, previous_extrap = values, extrap
    fields = ["xa", "R", "model", "n", "i", "F", "x", "F_extrapolated",
              "balance", "min_f", "tail_bound", "min_diagonal", "min_panel"]
    with (ROOT/"data"/"mirror_p0_reference.csv").open(
            "w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    check_fixed_flat()
    audit()
