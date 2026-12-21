"""Exploratory speed-diffusion test. Run from the research project with Python 3 + NumPy 2 + SciPy.

Solve a stationary backward boundary-value problem for the first hit. Uniform
square well, two symmetric ends, isotropic monoenergetic 3.5 MeV alphas, 35 keV
positive potential barrier. No spatial transit, heating feedback, finite gyroradius,
background evolution or post-thermalization escape. Collisions are with Maxwellian
D,T,e at 15 keV; use the masses, densities and Coulomb logarithms of the Li_table
case in mirror_li_comparison.py. Ignore alpha-alpha collisions. Angular operator
in latitude a=asin(abs(mu)) is nu*(d_aa - tan(a)*d_a) or nu*d_aa for the flat control.

Stopping: success at first entry into the loss cone; failure at first downward
hit of x=x_stop. x_stop=.1 is first arrival at E=Phi, not an equilibrium
thermalization criterion. Additional lower cutoffs allow re-entry after the
first E=Phi. Speed is reflected at x_max; check its influence independently.
P excludes prompt loss. K includes it, and uses the actual hit energy minus
the barrier. No deterministic-energy balance or monotone clock is assumed.

Reference: Mesa Dame, Ochs & Fisch (2025) Eq. (7), https://doi.org/10.1016/j.physleta.2025.130631
written in backward form against the volume element x^2 dx dmu. For equal bath
temperatures the radial divergence-form diffusivity B is A/(2*x*E0/Tbath),
where A is the retarding drift in -dx/dt when diffusion is shut off. Backward
drift is -A + B' + 2B/x. Common time normalization cancels in hit probabilities.
This is a diagnostic finite-difference calculation, not a certified error bound.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "data" / "manuscript" / "referee_speed.csv"
BARRIER = 35./3500.
THERMAL_RATIO = 3500./15.


def collision_rates(x, diffusion):
    """Return B, backward drift and angular diffusion in Li time units."""
    masses = np.array([3.34e-24, 5.0e-24, 9.11e-28]) / 6.64e-24
    density_log = np.array([.485, .485, 1.03])*np.array([24.686, 24.934, 20.355])
    parallel = density_log/masses
    weights = parallel/parallel.sum()
    z_perp = 0.5*THERMAL_RATIO*density_log.sum()/parallel.sum()
    y = x[..., None]*np.sqrt(masses*THERMAL_RATIO)
    error = erf(y)
    slow = error - 2/np.sqrt(np.pi)*y*np.exp(-y*y)
    average = np.sum(slow*weights, axis=-1)
    derivative = np.sum(4/np.sqrt(np.pi)*y**3*np.exp(-y*y)*weights, axis=-1)/x
    retarding = THERMAL_RATIO*average/x**2
    diffusivity = diffusion*average/(2*x**3)
    drift = -retarding + diffusion*(derivative-average/x)/(2*x**3)
    nu = (z_perp*np.sum(error*density_log/density_log.sum(), axis=-1)-0.25*average/x**2)/x**3
    return diffusivity, drift, nu


def jump_rates(diffusivity, drift, left, right):
    """Fit the two jump rates to linear and local harmonic exponential functions.

    The distance to an absorbing boundary replaces the grid spacing on a cut
    edge. For zero radial diffusion the velocity is strictly negative. The
    one-sided rule in that limit is first order in the speed-grid spacing.
    """
    if np.all(diffusivity == 0.):
        assert np.max(drift) < 0.
        return -drift/left, np.zeros_like(drift)
    ratio = drift/diffusivity
    centered = np.abs(ratio*(left+right)) < 1e-5
    fitted = ~centered
    down = np.empty_like(drift)
    up = np.empty_like(drift)
    q = -np.expm1(ratio[fitted]*left[fitted])/np.expm1(-ratio[fitted]*right[fitted])
    down[fitted] = drift[fitted]/(q*right[fitted]-left[fitted])
    up[fitted] = q*down[fitted]
    d, v = diffusivity[centered], drift[centered]
    l, r = left[centered], right[centered]
    down[centered] = (2*d-v*r)/(l*(l+r))
    up[centered] = (2*d+v*l)/(r*(l+r))
    assert (down >= 0).all() and (up >= 0).all()
    return down, up


def solve(ratio, n, diffusion, geometry, x_stop=.1, x_max=1.2):
    """Uniform x,a grid. P and K are separate right-hand sides of one linear system."""
    m = n//2
    dx, da = 1./n, np.pi/(2*m)
    speeds = np.arange(round(x_stop*n), round(x_max*n)+1)*dx
    assert np.allclose(speeds[[0, -1]], [x_stop, x_max])
    angles = np.arange(m)*da
    edge = np.arccos(np.sqrt(np.maximum(0, 1-BARRIER/speeds**2)/ratio))
    inside = angles[None, :] < edge[:, None]-1e-11
    inside[0, :] = False
    i, j = np.where(inside)
    x, a = speeds[i], angles[j]
    size = len(x)
    labels = np.full(inside.shape, -1)
    labels[i, j] = np.arange(size)
    diffusivity, drift, nu = (rate[i] for rate in collision_rates(speeds, diffusion))

    # Boundary at fixed latitude, relevant only if the loss cone can open there.
    denominator = 1-ratio*np.cos(a)**2
    boundary_x = np.sqrt(BARRIER/np.maximum(1e-20, denominator))
    right = np.minimum(dx, boundary_x-x)
    assert right.min() > 0
    lower, higher = jump_rates(diffusivity, drift, np.full_like(x, dx), right)
    angle_drift = -nu*np.tan(a) if geometry == 'sphere' else np.zeros_like(a)
    equator, pole = jump_rates(nu, angle_drift, np.full_like(x, da), np.minimum(edge[i]-a, da))
    # In the optional extension below the barrier the pole is not an absorber.
    # Suppress the last outward edge, approximating zero flux at pi/2-da/2.
    pole[(x <= .1+1e-12) & (j == m-1)] = 0.
    diagonal = lower+higher+equator+pole
    columns = [np.arange(size)]
    rows = [np.arange(size)]
    values = [np.ones(size)]
    rewards = np.zeros((size, 2))
    # Reflection at a=0 and at x_max. Hit rewards (1,x_hit^2-d) on open
    # cone edges and (0,0) at the low speed cutoff.
    for ii, jj, rate, side in [(i-1, j, lower, 'slow'), (i+1, j, higher, 'fast'),
                               (i, abs(j-1), equator, 'equator'), (i, j+1, pole, 'pole')]:
        ii = np.where(ii >= len(speeds), ii-2, ii)
        neighbor = labels[ii, np.minimum(jj, m-1)]
        neighbor[jj >= m] = -1
        ok = neighbor >= 0
        columns.append(neighbor[ok])
        rows.append(np.where(ok)[0])
        values.append(-rate[ok]/diagonal[ok])
        if side in ('fast', 'pole'):
            weight = rate[~ok]/diagonal[~ok]
            hit = boundary_x[~ok] if side == 'fast' else x[~ok]
            rewards[~ok, 0] += weight
            rewards[~ok, 1] += weight*(hit**2-BARRIER)
    matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                        shape=(size, size)).tocsc()
    matrix.eliminate_zeros()
    answer = spsolve(matrix, rewards)
    residual = abs(matrix @ answer-rewards).max()
    assert residual < 1e-10 and answer.min() >= -1e-10 and answer[:, 0].max() <= 1+1e-10
    born = i == round((1-x_stop)*n)
    b0 = np.sqrt(1-(1-BARRIER)/ratio)
    field = np.vstack([answer[born, :], np.array([1., 1-BARRIER])])
    p, k = trapezoid(field, np.r_[np.sin(a[born]), b0], axis=0)
    k += (1-BARRIER)*(1-b0)
    return dict(R=ratio, geometry=geometry, speed_diffusion=diffusion, x_stop=x_stop,
                stop_keV=3500*x_stop*x_stop, x_max=x_max, dx=dx, angle_steps=m,
                unknowns=size, P=p, K=k, K_minus_5pct_pp=(k-.05)*100, residual=residual)


def run():
    rows = []
    for ratio in (5, 40, 50):
        for geometry in ('sphere', 'flat'):
            for diffusion in (0, 1):
                for n in (200, 400, 800):
                    rows.append(solve(ratio, n, diffusion, geometry))
            rows.append(solve(ratio, 400, 1, geometry, x_max=1.4))
    for n in (200, 400, 800):
        for cut in (.05, .075):
            rows.append(solve(50, n, 1, 'sphere', x_stop=cut))
        rows.append(solve(41, n, 1, 'sphere'))
    with (ROOT/'data'/'p1'/'li_comparison.csv').open(encoding='utf8') as source:
        reference = {(float(r['R']), int(r['c'])):r for r in csv.DictReader(source)
                     if r['clock']=='Li_table' and int(r['n'])==4096}
    for row in rows:
        key = (row['R'], 2 if row['geometry']=='sphere' else 1)
        if not row['speed_diffusion'] and key in reference and row['angle_steps']==400:
            assert abs(row['P']-float(reference[key]['P'])) < .001
            assert abs(row['K']-float(reference[key]['K'])) < .0001
    OUTPUT.parent.mkdir(exist_ok=True, parents=True)
    with OUTPUT.open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), 'rows in', OUTPUT)


if __name__ == '__main__':
    run()
