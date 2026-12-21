"""Independent finite-volume audit of the second large-R term.

Use L = log(R) and y = atanh(|mu|). No Legendre approximation or asymptotic
coefficient enters the PDE solver. The boundary can move or remain fixed at
birth. In both cases the clock and stopping time are the same.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.linalg import solve_banded

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code"))
from mirror_ratio_check import scattering_per_log_speed

GAMMA = 1 - 1/np.sqrt(2.)
LOG2 = np.log(2.)


def trajectory(q, xa, model):
    """q = -log[(E-Phi)/(E0-Phi)]. Return E/E0, ds/dq, a, d(-log a)/dq."""
    gap = (1.-xa*xa)*np.exp(-q)
    energy = xa*xa + gap
    a = gap/energy
    if model == "linear":
        # a(s)=a0*(1-s/T), T=1. The closing history gives a known log integral.
        rate = a*xa**2/energy/(1-xa**2)
    elif model == "DT":
        rate = 0.5*a*scattering_per_log_speed(np.sqrt(energy))
    else:
        raise ValueError("unknown slowing trajectory")
    return energy, rate, a, xa**2/energy


def step_matrix(z, L, a, ell_rate, rate, dt):
    """Implicit stage matrix for masses, in a moving finite volume mesh.

    Cell faces are at sinh(z*asinh(Y)), z in [0,1]. Widths are evaluated
    directly in m=|mu| to avoid subtracting two numbers close to one.
    """
    b = np.sqrt(1.-a*np.exp(-L))
    Y = 0.5*(L-np.log(a))+np.log1p(b)
    y = np.sinh(np.arcsinh(Y)*z)
    dy = np.diff(y)
    exp_y = np.exp(-2*y)
    inv = 1/(1+exp_y)
    mass_weight = 2*exp_y[:-1]*(-np.expm1(-2*dy))*inv[1:]*inv[:-1]
    # Flux at face k: rate*f_y + y'_k*sech(y_k)^2*f. Use centered values.
    speed = z[1:-1]*np.sqrt(1+y[1:-1]**2)*ell_rate/(2*b*np.hypot(1,Y))
    advect = dt*speed*2*exp_y[1:-1]*inv[1:-1]**2
    conduct = (2*rate*dt)/(dy[:-1]+dy[1:])
    left, right = conduct-advect, conduct+advect
    matrix = np.zeros((3, len(dy)))
    matrix[0, 1:] = -right
    matrix[2, :-1] = -left
    matrix[1] = mass_weight
    matrix[1, :-1] += left
    matrix[1, 1:] += right
    matrix[1, -1] += 2*rate*dt/dy[-1]
    return matrix, mass_weight, 2*rate/dy[-1]


def solve(L, xa, model="DT", fixed=False, n=512, steps=None, qmax=32.,
          log_shift=0.):
    """Second-order L-stable diagonally implicit Runge-Kutta, in q."""
    if steps is None:
        steps = 2*n
    z = np.linspace(0., 1., n+1)
    grid = qmax*np.linspace(0., 1., steps+1)**4
    h = np.diff(grid)
    stages = np.column_stack((grid[:-1]+GAMMA*h, grid[1:]))
    energy, rate, a, ell_rate = trajectory(stages, xa, model)
    a0 = 1.-xa**2
    b0 = np.sqrt(1-a0*np.exp(-L))
    if log_shift < 0 or (log_shift and not fixed):
        raise ValueError("Use a nonnegative shift only for a fixed cone.")
    if fixed:
        a.fill(a0)
        ell_rate.fill(0.)
    # All comparisons keep the same initial loss and initial trapped density.
    # The extra interval between b0 and the narrower cone starts empty.
    L = L+log_shift
    mass = step_matrix(z,L,a0,0.,0.,0.)[1]
    if log_shift:
        left_mass = np.r_[0., np.cumsum(mass[:-1])]
        mass = np.minimum(mass, np.maximum(0., b0-left_mass))
    cumulative = np.zeros((2, steps+1))
    max_balance, min_density = 0., 1.
    for i, dq in enumerate(h):
        increments = []
        rhs = mass
        for j in range(2):
            mat, volumes, flux = step_matrix(z,L,a[i,j],ell_rate[i,j],rate[i,j],GAMMA*dq)
            density = solve_banded((1,1), mat, rhs, check_finite=False)
            min_density = min(min_density, density.min())
            mass_stage = volumes*density
            increments.append(flux*density[-1])
            if j == 0:
                rhs = mass + ((1-GAMMA)/GAMMA)*(mass_stage-mass)
        mass = mass_stage
        p1, p2 = (1-GAMMA)*dq*increments[0], GAMMA*dq*increments[1]
        cumulative[0, i+1] = cumulative[0,i]+p1+p2
        cumulative[1, i+1] = cumulative[1,i]+energy[i,0]*p1+energy[i,1]*p2
        max_balance = max(max_balance, abs(mass.sum()+cumulative[0,i+1]-b0))
    if not np.isfinite(cumulative).all() or min_density < -1e-6 or max_balance>2e-8:
        raise ArithmeticError((L,xa,model,n,steps,min_density,max_balance))
    return grid, cumulative, max_balance, min_density


def integrated_heat(s):
    """Integral of K_h(1) for h in (0,s), including the exact infinite tail.

    Sum of (2l+1)/(l(l+1))^2 over positive even l is 1-pi^2/12.
    For tiny s the exponential sum is expensive, so bound the omitted tail
    by 2/(l_max+1)^2, independently of s.
    """
    values = np.zeros_like(s)
    for i, time in enumerate(s):
        if time == 0:
            continue
        upper = min(200000, int(np.sqrt(36/time))+2)
        ell = np.arange(2.,upper+1,2.)
        lam = ell*(ell+1)
        decaying = np.sum((2*ell+1)*np.exp(-lam*time)/lam**2)
        values[i] = (2-2*LOG2)*time + 2*(1-np.pi**2/12-decaying)
    return values


def expansion(grid, xa, model, fixed):
    """Return s, the first and second coefficients of both P and W."""
    u = np.linspace(0.,1.,len(grid))
    jacobian = 4*grid[-1]*u**3
    e = xa*xa+(1.-xa*xa)*np.exp(-grid)
    # Positive local Gauss quadrature also resolves the first O(n^-4) step.
    nodes, weights = np.polynomial.legendre.leggauss(5)
    dq = np.diff(grid)
    points = grid[:-1,None]+0.5*dq[:,None]*(1.+nodes)
    local_e, rate, a, _ = trajectory(points, xa, model)
    if fixed:
        a.fill(1-xa**2)
    def integrate(values):
        return np.r_[0., np.cumsum(0.5*dq*(values@weights))]
    s = integrate(rate)
    B = 2*(integrated_heat(s)-s*s+integrate(rate*np.log(a)))
    BW = e*B+cumulative_simpson(B*(1-xa**2)*np.exp(-grid)*jacobian, x=u, initial=0.)
    A = np.array([2*s, 2*integrate(rate*local_e)])
    return s, A, np.array([B, BW])


def save(name, rows):
    with (ROOT/"data"/(name+".csv")).open("w", encoding="utf8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def audit():
    raw, summary, profiles = [], [], []
    levels = (256, 512, 1024)
    grid = 32*np.linspace(0., 1., 2*levels[0]+1)**4
    for model, xa in [("DT", 0.1), ("DT", 0.3), ("linear", 0.5)]:
        s, A, B = expansion(grid, xa, model, False)
        Bfixed = expansion(grid, xa, model, True)[2]
        test_grid = 32*np.linspace(0., 1., 4097)**4
        _, A2, B2 = expansion(test_grid, xa, model, False)
        if np.abs(A-A2[:,::8]).max()>2e-11 or np.abs(B-B2[:,::8]).max()>2e-8:
            raise ArithmeticError("Check integration of analytic coefficients")
        if model == "linear":
            assert abs(Bfixed[0,-1]-B[0,-1]-2)<1e-10
        logs = [8., 16., 32., 64., 128., 256., 512.]
        if model == "DT":
            logs = [np.log(r) for r in (5., 50.)]+logs
        for L in logs:
            base = dict(model=model, xa=xa, log_R=L)
            values = []
            for n in levels:
                arrays = []
                for case, log_ratio, fixed in [("moving",L,False), ("twice", L+LOG2,False),
                                               ("fixed",L,True)]:
                    q, curve, err, min_f = solve(log_ratio, xa, model, fixed, n=n)
                    if np.min(np.diff(curve,axis=1)) < -1e-13:
                        raise ArithmeticError("Negative integrated flux")
                    arrays.append(curve[:,::n//levels[0]])
                    raw.append(dict(**base, case=case, actual_log_R=log_ratio, n=n,
                                    steps=len(q)-1, P=curve[0,-1], W=curve[1,-1],
                                    balance=err, min_f=min_f))
                values.append(np.array(arrays))
            # Extrapolate only the numerical mesh, never L or the theoretical coefficient.
            low, high = [(4*fine-coarse)/3 for coarse, fine in zip(values, values[1:])]
            moving, twice, fixed = high
            for k, name in enumerate(("P","W")):
                first, second = A[k], B[k]
                Bhat = L*(L*moving[k]-first)
                Bhat_low = L*(L*low[0,k]-first)
                scaled_gain = L*L*(moving[k]-twice[k])/LOG2
                fixed_gap = L*L*(fixed[k]-moving[k])
                summary.append(dict(**base, kind=name, T=s[-1], A=first[-1], B=second[-1],
                    moving=moving[k,-1], twice=twice[k,-1], fixed=fixed[k,-1],
                    B_est=Bhat[-1], B_error_max=max(abs(Bhat-second)),
                    B_mesh_change=max(abs(Bhat-Bhat_low)),
                    C_est=L*(Bhat[-1]-second[-1]),
                    scaled_gain=scaled_gain[-1], scaled_gain_limit=first[-1],
                    gain_correction=L*(scaled_gain[-1]-first[-1]),
                    gain_correction_limit=2*second[-1]-LOG2*first[-1],
                    scaled_penalty=fixed_gap[-1], penalty_limit=Bfixed[k,-1]-second[-1]))
                for i in range(len(s)):
                    profiles.append(dict(**base, kind=name, q=grid[i], s=s[i], A=first[i],
                                         B=second[i], B_est=Bhat[i], moving=moving[k,i],
                                         scaled_gain=scaled_gain[i], scaled_penalty=fixed_gap[i]))
            print(f"{model} xa={xa} L={L:9.5f} P={moving[0,-1]:.9g} W={moving[1,-1]:.9g}",
                  flush=True)
    save("mirror_large_ratio_mesh", raw)
    save("mirror_large_ratio", summary)
    save("mirror_large_ratio_profiles", profiles)


if __name__ == "__main__":
    audit()
