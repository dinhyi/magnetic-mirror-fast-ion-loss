"""Compare the printed PDE, the scalar angular update, and the DE formula.

Run with python -B mirror_ratio_check.py. Reuses mirror_operator.evolve.
Inputs follow Mesa Dame et al., Phys. Lett. A 552, 130631 (2025),
Table 1, DT, isotropic births at x=1. No energy diffusion or transit delay.
Fractions use all births in the denominator and exclude prompt losses in
the numerator. W is measured at the midplane when the cone is first hit.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, quad, simpson
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import hyperu

from mirror_operator import evolve


def scattering_per_log_speed(x):
    return (140.14 + 16.369*x - 0.5/x**2) / (2*(233.33 + 3819.5*x**3))


def de_model(xa, ratio, intervals):
    """Unclipped Eqs. (35)-(36). Use x=xa+(1-xa)cos²(t) for both endpoints."""
    t = np.linspace(0, np.pi/2, intervals + 1)
    x = xa + (1-xa)*np.cos(t)**2
    speed = (1-xa)*np.sin(2*t)
    h = np.arcsin(np.sqrt(np.maximum(0., 1-(xa/x)**2)/ratio))
    width = np.pi/2 - h
    b0 = np.cos(h[0])
    attenuation = cumulative_simpson(
        speed * (np.pi/(2*width))**2 * scattering_per_log_speed(x)/x,
        x=t, initial=0.)
    # Leading coefficient with the removable limit at h=0 taken explicitly.
    amplitude = 2*width*np.sinc(h/np.pi)/(np.cos(h)*(np.pi-h))
    survival = amplitude*np.exp(-attenuation)
    for m in range(3, 1000, 2):
        survival += 2*width*np.tan(h)*np.exp(-m*m*attenuation)/((m*np.pi/2)**2-width**2)
    survival *= b0
    survival[0] = b0
    energy = b0 - xa**2*survival[-1] - simpson(2*x*survival*speed, x=t)
    return b0 - survival[-1], energy, survival[-1] - survival.min()


def angular_budget(xa, ratio, n, model):
    """Original finite-volume solver in angle. Cell faces track the moving boundary."""
    t = np.linspace(0, np.pi/2, n + 1)
    x = xa + (1-xa)*np.cos(t)**2
    x[0], x[-1] = 1., xa
    survival = evolve(xa, ratio, model, n, x[1:])
    integral = simpson(2*x*survival*(1-xa)*np.sin(2*t), x=t)
    return survival[0]-survival[-1], survival[0]-xa**2*survival[-1]-integral


def log_mu_check(xa, ratio, n):
    """Independent Eq. (10) check with a moving logarithmic |mu| mesh.

    q=-log((E-Phi)/(E0-Phi)), Y=-log(1-b), u=1+log(1-|mu|)/Y.
    The density is per unit |mu|. Dirichlet at u=0, reflection at u=1.
    Accumulate moments from masses, independently evaluate the boundary flux.
    """
    u = np.arange(1, n+1) / n
    q_end = np.log((1/xa**2 - 1)*1e7)
    v = np.linspace(0, np.sqrt(q_end), 6*n+1)
    q = v**2
    x2 = xa**2 + (1-xa**2)*np.exp(-q)
    gap = (1/xa**2 - 1)*np.exp(-q)
    f = np.ones(n)
    mass, flux = [], []
    for i, (energy, relative_gap) in enumerate(zip(x2, gap)):
        y = 1 / (1 + relative_gap)
        b = np.sqrt(1 - relative_gap*y/ratio)
        width = -np.log(relative_gap*y/(ratio*(1+b)))
        rate = (1+b)*y/(2*b)
        r = np.exp((u-1)*width)
        scatter = scattering_per_log_speed(np.sqrt(energy)) * relative_gap*y/2
        second = scatter*(2/r-1)*(n/width)**2
        first = -(scatter+rate*(1-u))*n/(2*width)
        band = np.zeros((3,n))
        band[0,1:] = second[:-1]+first[:-1]
        band[1] = -2*second
        band[2,:-1] = second[1:]-first[1:]
        band[2,-2] = 2*second[-1]
        if i:
            step = q[i]-q[i-1]
            weight = 1. if i <= 6 else 0.5
            lhs = -weight*step*band
            lhs[1] += 1
            explicit = (1-weight)*step
            rhs = f + explicit*previous[1]*f
            rhs[:-1] += explicit*previous[0,1:]*f[1:]
            rhs[1:] += explicit*previous[2,:-1]*f[:-1]
            f = solve_banded((1,1), lhs, rhs)
        previous = band
        mass.append(simpson(np.r_[0.,f*width*r], dx=1/n) if i else b)
        flux.append(scatter*(1+b)*n/width*(2*f[0]-0.5*f[1])/relative_gap)
    mass = np.asarray(mass)
    flux = np.asarray(flux)
    if np.min(flux) <= 0 or not np.isfinite(mass).all():
        raise ArithmeticError("Invalid flux or mass")
    energy = mass[0]-x2[-1]*mass[-1]-simpson(2*v*(1-xa**2)*np.exp(-q)*mass, x=v)
    # Relative gaps 0.1, ..., 1e-6; the very last mesh point is at 1e-7.
    chosen = np.log((1/xa**2-1)*10.**np.arange(1,7))
    # Integrate the positive flux on each tail. Subtracting two nearly equal
    # masses is unreliable here, since the grid stretches at late times.
    tails = []
    for start in chosen:
        use = q > start
        nodes = np.r_[start, q[use]]
        values = np.r_[np.exp(np.interp(start, q, np.log(flux))), flux[use]]
        tails.append(simpson(values*(1/xa**2-1)*np.exp(-nodes), x=nodes))
    slopes = -np.diff(np.interp(chosen, q, np.log10(flux)))
    if not np.all(np.diff(tails) < 0) or tails[-1] <= 0.:
        raise ArithmeticError("Invalid tail integral")
    return mass[0]-mass[-1], energy, np.asarray(tails), slopes


def row(xa, ratio, n):
    t_total = quad(lambda z: scattering_per_log_speed(z)/z, xa, 1.)[0]
    a = 1/(2*ratio*scattering_per_log_speed(xa))
    # In all cases used here, 0<a<2+sqrt(2) and the first root is below 3.
    grid = np.arange(0., 5.01, 0.05)
    upper = next(g for g in grid if hyperu(-g,1.,a) <= 0)
    gamma = brentq(lambda g: hyperu(-g,1.,a), 0., upper)
    p_de, w_de, rebound = de_model(xa, ratio, 4*n)
    p_s, w_s = angular_budget(xa, ratio, n, "spherical")
    p_f, w_f = angular_budget(xa, ratio, n, "flat")
    p_mu, w_mu, tail, slopes = log_mu_check(xa, ratio, n)
    result = dict(xa=xa, R=ratio, n=n, T=t_total, prompt=1-np.sqrt(1-(1-xa**2)/ratio),
                  P_DE=p_de, P_sphere=p_s, P_flat=p_f, P_log_mu=p_mu,
                  W_DE=w_de, W_sphere=w_s, W_flat=w_f, W_log_mu=w_mu,
                  DE_rebound=rebound, a=a, gamma=gamma)
    result.update({f"P_gap_1e_{j+1}":p for j,p in enumerate(tail)})
    result.update({f"slope_1e_{j+1}_to_1e_{j+2}":s for j,s in enumerate(slopes)})
    return result


if __name__ == "__main__":
    cases = [(0.1,2), (0.1,5), (0.1,10), (0.1,20), (0.1,50),
             (0.16,6), (0.3,2), (0.3,5), (0.3,50)]
    rows = []
    for n in (240,480,960):
        for xa, ratio in cases:
            data = row(xa, ratio, n)
            rows.append(data)
            print(" ".join(f"{key}={value:.6g}" for key,value in data.items()
                           if key in ("xa","R","n","P_DE","P_sphere","P_flat","P_log_mu",
                                      "W_DE","W_sphere","W_flat","W_log_mu","P_gap_1e_1")),
                  flush=True)
    with (Path(__file__).resolve().parents[1] / "data" / "mirror_ratio_check.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
