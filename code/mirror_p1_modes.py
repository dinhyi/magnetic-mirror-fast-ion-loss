"""Even spherical modes and counterfactual changes to Eq. (36).

Run from the project root with python -B code/mirror_p1_modes.py.
Only the P0 table of measured values is required. No extra simulation files.
"""
from pathlib import Path
import csv
import math

import numpy as np
from numba import njit
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

from mirror_ratio_check import scattering_per_log_speed

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "p1"
PI = math.pi


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / ("modes_" + name + ".csv")).open("w", encoding="utf8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


@njit
def psi_pair(x):
    """Digamma and trigamma at 1 <= x < 3 by recurrence and Bernoulli series."""
    z = x + 12.
    inv = 1./z
    q = inv*inv
    psi = math.log(z) - inv/2 - q*(1/12-q*(1/120-q*(1/252-q*(1/240-q/132))))
    tri = inv + q/2 + inv*q*(1/6-q*(1/30-q*(1/42-q*(1/30-q*5/66))))
    for _ in range(12):
        z -= 1.
        psi -= 1./z
        tri += 1./(z*z)
    return psi, tri


@njit
def ferrers_seed(v, z, c, d, dc, dd):
    """c P_v(1-2z) + d Q_v(1-2z) and its degree derivative.

    Only the two starting degrees, 0 <= v < 2, are computed by power
    series. In the recurrence below p denotes a term of P, q a term
    of Q including the logarithm. The differentiated recurrence avoids
    division by v-k and is regular at integral degrees.
    """
    psi, tri = psi_pair(1+v)
    p, dp = 1., 0.
    q, dq = -0.57721566490153286-psi-0.5*math.log(z), -tri
    value, deriv = c+d*q, dc+dd*q+d*dq
    for k in range(24):
        g = (k-v)*(k+v+1)
        dg = -2*v-1
        u = z/((k+1)*(k+1))
        a = g/(k+1)-k-.5
        dq = u*(g*dq+dg*q+a*dp+dg*p/(k+1))
        q = u*(g*q+a*p)
        dp = u*(g*dp+dg*p)
        p = u*g*p
        value += c*p+d*q
        deriv += dc*p+dd*q+c*dp+d*dq
    return value, deriv


@njit
def boundary(v, b, z):
    """Even solution at b, degree derivative, and derivative in y=-ln(1-b²)."""
    n = int(v)
    t = v-n
    # Reduce the argument before applying sin/cos for high degrees.
    a = (v % 4.)*(PI/2)
    c, d = math.cos(a), -2/PI*math.sin(a)
    dc, dd = PI**2/4*d, -c
    f, df = ferrers_seed(t, z, c, d, dc, dd)
    g, dg = ferrers_seed(t+1, z, c, d, dc, dd)
    for j in range(1, n+1):
        l = t+j
        h = ((2*l+1)*b*g-l*f)/(l+1)
        dh = ((2*l+1)*b*dg-l*df+2*b*g-f-h)/(l+1)
        f, g = g, h
        df, dg = dg, dh
    return f, df, (v+1)*(b*f-g)/(2*b)


@njit
def spherical_pair(y, k):
    """Eigenvalue and weight via a bracketed Newton iteration in the degree."""
    gap = math.exp(-y)
    b = math.sqrt(1.-gap)
    z = gap/(2*(1+b))
    alpha = PI/2-math.asin(math.sqrt(gap))
    scale = (PI/2)/alpha
    lo = (2*k+0.5)*scale-0.5
    hi = (2*k+1.)*scale-0.5
    orientation = 1. if k % 2 == 0 else -1.
    v = 0.5*(lo+hi)
    for _ in range(60):
        f, df, fy = boundary(v, b, z)
        step = f/df
        if abs(step) < 3.e-14*(1.+v):
            lam = v*(1.+v)
            return lam, 2*(2*v+1)*fy/(df*lam**2)
        if orientation*f > 0:
            lo = v
        else:
            hi = v
        v -= step
        if not lo < v < hi:
            v = (lo+hi)/2
    raise ArithmeticError("Ferrers zero did not converge")


@njit
def spectrum(y, count):
    values = np.empty((len(y), count, 2))
    for i in range(len(y)):
        for k in range(count):
            values[i, k, 0], values[i, k, 1] = spherical_pair(y[i], k)
    return values


def lookup(count=64, spacing=.01):
    """The DT scan only requires y=log(R/(1-xa²/x²)) in (ln 2,25)."""
    y = np.linspace(.65, 25.15, round(24.5/spacing)+1)
    values = spectrum(y, count)
    if np.min(values) <= 0 or np.max(values[:, :, 1].sum(axis=1)) >= 1:
        raise ArithmeticError("Nonpositive eigenvalue, weight or tail mass")
    return CubicSpline(y, values, axis=0, extrapolate=False)


def printed_modes(h, count):
    """h is the loss-cone half-angle, alpha the trapped half-width."""
    alpha = PI/2-h
    phase = PI*(np.arange(count)+.5)
    rates = (phase[None, :]/alpha[:, None])**2
    weights = np.empty_like(rates)
    weights[:, 0] = 2*alpha*np.sinc(h/PI)/(np.cos(h)*(PI-h))
    weights[:, 1:] = ((2*alpha*np.tan(h))[:, None] /
                       (phase[None, 1:]**2-alpha[:, None]**2))
    return rates, weights


def fixed_modes():
    """Static benchmarks: rho=1/(1-b²), not R of a moving-cone run."""
    cases = (2., 5., 10., 50., 100., 1e3, 1e5, 1e8, 1e12)
    count = 12
    exact = spectrum(np.log(cases), count)
    h = np.arcsin(1/np.sqrt(cases))
    rates, weights = printed_modes(h, count)
    x, w = roots_legendre(384)
    rows = []
    for i, rho in enumerate(cases):
        b, alpha = np.cos(h[i]), PI/2-h[i]
        u = alpha*(x+1)/2
        for k in range(count):
            lam, prob = exact[i, k]
            # Physical optics: orthogonal projection in the uniform-mu metric.
            mode = np.cos((k+.5)*PI*u/alpha)
            overlap = (alpha/2) * (w @ (np.sqrt(np.cos(u))*mode))
            po = 2*overlap**2/(alpha*b)
            rows.append(dict(rho=rho, b=b, k=k, lambda_sphere=lam, lambda_GO=rates[i,k],
                             lambda_GO_relative=rates[i,k]/lam-1,
                             weight_sphere=prob, weight_GO=weights[i,k], weight_PO=po,
                             lambda0_logrho_over_2=exact[i,0,0]*math.log(rho)/2))
    return rows


def p0_rows():
    result = {}
    with (ROOT/"data"/"p0"/"scan.csv").open(encoding="utf8") as fp:
        for row in csv.DictReader(fp):
            key = (float(row["xa"]), float(row["R"]))
            result.setdefault(key, {})[row["model"]] = np.array([float(row[v]) for v in ("P","W")])
    return result


def dt_path(xa, ratio, n, moving):
    t = np.linspace(0., PI/2, n+1)
    c = np.cos(t)
    c[-1] = 0.
    x = xa+(1.-xa)*c**2
    x[0], x[-1] = 1., xa
    ds = (1-xa)*np.sin(2*t)*scattering_per_log_speed(x)/x
    ds[-1] = 0.
    h = np.arcsin(c*np.sqrt((1-xa)*(x+xa)/ratio)/x)
    if not moving:
        h.fill(h[0])
    return x, ds, h


def mode_count(table):
    """An integer requests direct root-finding instead of spline interpolation."""
    return table.c.shape[-2] if isinstance(table, CubicSpline) else int(table)


def survival_cases(xa, ratio, table, n, moving=True, tail_rate=3.):
    """Return six paths, matched at birth. Final column collects k>=K.

    Residual mass is assigned a proxy rate tail_rate * lambda_(K-1).
    This is only a quadrature device and its sensitivity is checked
    by changing both the number of retained modes and tail_rate.
    """
    x, ds, h = dt_path(xa,ratio,n,moving)
    K = mode_count(table)
    b0 = math.cos(h[0])
    steps = n if moving else n+1
    y = -2*np.log(np.sin(h[:steps]))
    if not moving:
        y = y[:1]
    if y[0] < .65 or y[-1] > 25.15:
        raise ValueError("y out of interpolation range")
    vals = table(y) if isinstance(table, CubicSpline) else spectrum(y, K)
    le = np.zeros((n+1, K))
    we = np.zeros_like(le)
    le[:steps], we[:steps] = vals[:, :, 0], vals[:, :, 1]
    if moving:
        # At b=1 an initially uniform shell has only the constant mode.
        we[-1, 0] = 1.
    lg, wg = printed_modes(h, K)

    def attenuation(rates):
        return cumulative_simpson(ds[:,None]*rates,dx=PI/(2*n),axis=0,initial=0.)

    def combine(exponents, weights):
        rest = 1.-weights.sum(axis=1)
        if np.min(rest) < -2e-11 or np.min(weights) < -2e-11:
            raise ArithmeticError("Invalid weights")
        return (np.einsum("ij,ij->i", weights, np.exp(-exponents)) +
                rest*np.exp(-tail_rate*exponents[:,-1]))

    eg, ee = attenuation(lg), attenuation(le)
    gg, eg_only = combine(eg,wg), combine(ee,wg)
    ge, both = combine(eg,we), combine(ee,we)
    # Replace only the k=0 rate. Higher rates and all weights stay printed.
    principal = gg + wg[:,0]*(np.exp(-ee[:,0])-np.exp(-eg[:,0]))
    if moving:
        principal[-1] = eg_only[-1]
    # In the orthonormal instantaneous basis each integral of a mode over
    # [0,b] can be chosen positive and equals sqrt(b * weight). Keeping
    # just the diagonal damping transports the birth projections unchanged.
    overlaps = np.sqrt(we*np.cos(h)[:,None])
    residual = np.sqrt(np.maximum(0.,1.-we.sum(axis=1))*np.cos(h))
    diag = ((overlaps*np.exp(-ee))@overlaps[0] +
            residual*residual[0]*np.exp(-tail_rate*ee[:,-1]))
    paths = np.array([gg, principal, eg_only, ge, both, diag/b0])*b0
    paths[:,0] = b0
    if not np.isfinite(paths).all():
        raise ArithmeticError("Nonfinite survival")
    return x, paths


def moments(x, paths):
    dp = -np.diff(paths,axis=1)
    return np.column_stack((dp.sum(axis=1), dp@(.5*(x[1:]**2+x[:-1]**2))))


def decomposition(xa, ratio, table, ref, n=2048, moving=True, tail_rate=3.):
    x, paths = survival_cases(xa,ratio,table,n,moving,tail_rate)
    raw, main, rates, weights, both, diag = moments(x,paths)
    # On a stationary cone the exact rates and weights give the spherical
    # spectral solution, up to truncation. No endpoint postprocessing.
    target = ref["sphere"] if moving else both
    values = dict(raw=raw, principal=main, rates=rates, weights=weights,
                  both=both, diagonal=diag, sphere=target, total=raw-target,
                  rate0=raw-main, rate_higher=main-rates,
                  rate_first=raw-rates, weight_second=rates-both,
                  weight_first=raw-weights, rate_second=weights-both,
                  rate_avg=.5*(raw-rates+weights-both),
                  weight_avg=.5*(rates-both+raw-weights),
                  moving_residual=both-target, projection=both-diag,
                  coupling=diag-target)
    if moving:
        values["raw_check"] = raw-ref["DE_raw"]
    row = dict(xa=xa, R=ratio, K=mode_count(table), n=n)
    for i, name in enumerate(("P", "W")):
        for key, v in values.items():
            row[name+"_"+key] = v[i]
        assert abs(row[name+"_total"] - row[name+"_moving_residual"]
                   - row[name+"_rate_avg"] - row[name+"_weight_avg"]) < 2.e-14
        assert abs(row[name+"_moving_residual"] - row[name+"_projection"]
                   - row[name+"_coupling"]) < 2.e-14
    row["negative_mass_both"] = np.maximum(np.diff(paths[4]),0.).sum()
    row["negative_mass_diagonal"] = np.maximum(np.diff(paths[5]),0.).sum()
    if moving:
        assert abs(row["P_weight_second"]) < 1.e-12
        assert abs(row["P_weight_first"]) < 1.e-12
        assert abs(row["P_rate_higher"]) < 1.e-12
    return row


def main():
    save("fixed_spectrum",fixed_modes())
    reference = p0_rows()
    table = lookup()
    for moving, name in ((True, "moving"), (False, "fixed")):
        rows = []
        for (xa, ratio), ref in reference.items():
            if not moving and (xa not in (.1,.16,.3,.5,.9) or ratio not in (2.,5.,6.,10.,50.,100.)):
                continue
            rows.append(decomposition(xa,ratio,table,ref,moving=moving))
        save(name,rows)
        print(name,len(rows))
        if moving:
            print("max raw reproduction error",
                  max(abs(r["P_raw_check"]) for r in rows),
                  max(abs(r["W_raw_check"]) for r in rows))


if __name__ == "__main__":
    main()
