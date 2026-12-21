"""First passage through a moving mirror loss cone, Table 1 DT model.

Use solve(xa, ratio, n) for one run. xa = sqrt(Phi/E0), E0 = 3500 keV.
python -B code/mirror_volterra.py compares the nine existing PDE cases.
All masses refer to all births. Prompt losses are counted separately.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, quad
from scipy.interpolate import PchipInterpolator
from scipy.special import legendre_p_all

from mirror_ratio_check import scattering_per_log_speed

DATA = Path(__file__).resolve().parents[1] / "data"


def slowing_clock(xa):
    """Invert the scattering clock on q = -log(x)."""
    if not 0 < xa < 1 or scattering_per_log_speed(xa) <= 0:
        raise ValueError("Require 0 < xa < 1 and positive DT scattering on [xa,1].")
    q = np.linspace(0., -np.log(xa), 16385)
    x = np.exp(-q)
    clock = cumulative_simpson(scattering_per_log_speed(x), x=q, initial=0.)
    return clock[-1], PchipInterpolator(clock, x*x, extrapolate=False)


def mode_count(step, tol):
    """Number of even modes incl. l=0. Shortest propagation time is step/2."""
    return 1 + np.ceil(np.sqrt(2*np.log(32/(tol*step))/step)/2).astype(int)


def uniform_moments(ell, b):
    """Integrate each even P_l over [0,b] against unit birth density."""
    polynomials = legendre_p_all(int(ell[-1]+1), b)[0]
    moments = np.empty(len(ell))
    moments[0] = b
    moments[1:] = (polynomials[3::2]-polynomials[1:-2:2])/(2*ell[1:]+1)
    return moments


def first_hit(times, edges, mids, tol=1e-12, initial=uniform_moments):
    """Fortet collocation. Keep the even Legendre moments of survivors.

    edges[i] = b(times[i]), mids[i] = b at the time midpoint of cell i.
    initial returns the moments of the initial density on [0,b(0)].
    """
    steps = np.diff(times)
    counts = mode_count(steps, tol)
    ell = 2*np.arange(counts.max())
    lam = ell*(ell+1.)
    moments = initial(ell, edges[0])
    initial_mass = moments[0]
    # D_l(b)/(1-b) = (1+b)(2l+1)P'_l(b)/(l(l+1)), l>0.
    factor = (2*ell[1:]+1)/lam[1:]
    weights = np.ones(len(ell))
    losses = np.empty(len(steps))
    diagonal = np.empty(len(steps))
    previous = len(ell)
    for i, (h, b, mid, k) in enumerate(zip(steps, edges[1:], mids, counts)):
        if k > previous:
            moments[previous:k] = 0.
        previous = k
        values, slopes = legendre_p_all(int(ell[k-1]), [b, mid], diff_n=1)
        weights[1:k] = (1+b)*factor[:k-1]*slopes[2::2, 0]
        damp = np.exp(-0.5*h*lam[:k])
        free = moments[:k]*damp*damp
        source = values[::2, 1]*damp
        denom = np.sum(weights[:k]*source)
        diagonal[i] = (1-b)*denom
        if not diagonal[i] > 0:
            raise ArithmeticError(f"Non-positive diagonal at step {i}")
        losses[i] = np.sum(weights[:k]*free)/denom
        moments[:k] = free-losses[i]*source
    if not np.all(np.isfinite(losses)) or losses.min() < -1e-13 or moments[0] < -1e-13:
        raise ArithmeticError(f"Invalid probabilities: min={losses.min()}, survival={moments[0]}")
    if abs(moments[0]+losses.sum()-initial_mass) > 1e-12:
        raise ArithmeticError("Probability balance failed")
    return losses, diagonal


def solve(xa, ratio, n=4096, tol=1e-12, cuts_keV=()):
    """Return per-cell mass and energy, together with the uncomputed tail bound."""
    if not np.isfinite(ratio) or ratio <= 1 or n < 4:
        raise ValueError("Require finite R > 1 and n >= 4")
    total, energy = slowing_clock(xa)
    # Omit t=T where the exterior cap has zero measure.
    times = total*np.sin(np.pi*np.arange(n)/(2*n))**2
    cuts = {0: 3500., len(times)-1: 3500*xa**2}
    for energy_keV in cuts_keV:
        speed = np.sqrt(energy_keV/3500.)
        if not xa < speed < 1.:
            continue
        target = quad(lambda x: scattering_per_log_speed(x)/x, speed, 1.,
                      epsabs=1e-14, epsrel=1e-13)[0]
        i = int(np.argmin(abs(times-target)))
        if i in cuts:
            raise ValueError("Energy cuts too close together. Increase n.")
        times[i] = target
        cuts[i] = energy_keV
    u = energy(times)
    mid_u = energy(0.5*(times[1:]+times[:-1]))
    def boundary(e):
        return np.sqrt(1.-(1.-xa*xa/e)/ratio)
    edges = boundary(u)
    p, diagonal = first_hit(times, edges, boundary(mid_u), tol)
    b = edges[-1]
    delta = total-times[-1]
    tail = 2*(b*delta+np.sqrt((b*delta)**2+(1-b*b)*delta))
    return dict(T=total, t=times, u=u, cuts=cuts, prompt=1-edges[0], p=p, w=mid_u*p,
                min_diagonal=diagonal.min(), tail_P=tail, tail_W=u[-1]*tail)


def write_csv(name, rows):
    with (DATA/name).open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def compare():
    with (DATA/"mirror_ratio_check.csv").open(encoding="utf-8") as fp:
        cases = [row for row in csv.DictReader(fp) if row["n"] == "960"]
    summary, spectrum, bands = [], [], []
    for row in cases:
        xa, ratio = float(row["xa"]), int(row["R"])
        for n in (1024, 2048, 4096):
            result = solve(xa, ratio, n, cuts_keV=(1000., 350., 140.))
            p, w = result["p"], result["w"]
            record = dict(xa=xa, R=ratio, n=n, T=result["T"], prompt=result["prompt"],
                          P=p.sum(), W=w.sum(), mean_keV=3500*w.sum()/p.sum(),
                          tail_P=result["tail_P"], tail_W=result["tail_W"],
                          min_mass=p.min(), min_diagonal=result["min_diagonal"])
            for label in ("P", "W"):
                for method in ("sphere", "log_mu"):
                    record[f"{label}_minus_{method}"] = record[label]-float(row[f"{label}_{method}"])
            summary.append(record)
            cuts = sorted(result["cuts"].items())
            for (i, high), (j, low) in zip(cuts, cuts[1:]):
                bands.append(dict(xa=xa, R=ratio, n=n, E_high_keV=high,
                                  E_low_keV=low, P=p[i:j].sum(), W=w[i:j].sum(),
                                  tail_P=result["tail_P"] if j == len(p) else 0.,
                                  tail_W=result["tail_W"] if j == len(p) else 0.))
        print(f"xa={xa:g} R={ratio:2} P={p.sum():.8f} W={w.sum():.8f}", flush=True)
        e = result["u"]*3500
        for i, (dp, dw) in enumerate(zip(p, w)):
            spectrum.append(dict(xa=xa, R=ratio, n=n, E_high_keV=e[i], E_low_keV=e[i+1],
                                 dP=dp, dW=dw, J_per_keV=dp/(e[i]-e[i+1])))
    write_csv("mirror_volterra.csv", summary)
    write_csv("mirror_volterra_bands.csv", bands)
    write_csv("mirror_volterra_spectrum.csv", spectrum)


if __name__ == "__main__":
    compare()
