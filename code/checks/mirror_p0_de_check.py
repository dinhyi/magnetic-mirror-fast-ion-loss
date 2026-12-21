"""Independent checks of Eq. (36) survival, including the first and last cells.

Use the variable v = sqrt(1-xa^2/x^2) for independent adaptive integration.
Sum the positive odd series directly even at the first post-birth node.
Both W calculations retain the signed contribution of the endpoint rise.
All fractions refer to all births and omit prompt loss in the numerator.
"""
import csv
from math import asin, cos, exp, pi, sin, sqrt, tan
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, simpson
from scipy.optimize import minimize_scalar
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
from mirror_p0_de import de_survival
from mirror_ratio_check import de_model, scattering_per_log_speed


class DirectSeries:
    """Reference without either the Poisson formula or the production quadrature."""

    def __init__(self, xa, ratio):
        self.xa = xa
        self.root_r = sqrt(ratio)
        self.v0 = sqrt(1-xa**2)
        self.b0 = sqrt(1-(1-xa**2)/ratio)

    def integrand(self, v):
        x = self.xa/sqrt(1-v*v)
        width = pi/2 - asin(v/self.root_r)
        return scattering_per_log_speed(x)*v/(1-v*v)*(pi/(2*width))**2

    def at_v(self, v, distance):
        # Supplying v0-v separately avoids cancellation in the first cell.
        I = quad(lambda z: self.integrand(self.v0-z), 0., distance,
                 epsabs=1e-14*distance, epsrel=5e-14)[0]
        if v == 0:
            return self.b0*exp(-I), 0., 1
        h = asin(v/self.root_r)
        width = pi/2-h
        # All undamped coefficients are positive and their sum equals b0.
        # The omitted mass at this node is at most b0*exp(-42).
        count = max(500, int(np.ceil(0.5*sqrt(42/I))))
        odd = np.arange(1., 2*count, 2.)
        denominator = (odd*pi/2)**2-width**2
        denominator[0] = h*(pi-h)
        terms = 2*self.b0*width*tan(h)*np.exp(-I*odd**2)/denominator
        return terms.sum(), terms[500:].sum(), count

    def sample(self, fraction):
        if fraction == 1.:
            return self.at_v(0., self.v0)
        t = fraction*pi/2
        x = self.xa+(1-self.xa)*cos(t)**2
        v = cos(t)*sqrt((1-self.xa)*(x+self.xa))/x
        distance = self.xa**2*(1-self.xa)*sin(t)**2*(1+x)/(x*x*(self.v0+v))
        return self.at_v(v, distance)

    def energy(self, order):
        # z=sqrt((v0-v)/v0), so E/E0=xa^2/(1-v^2).
        nodes, weights = roots_legendre(order)
        z = (nodes+1)/2
        v = self.v0*(1-z*z)
        survival = [self.at_v(y, self.v0*t*t)[0] for y, t in zip(v, z)]
        jacobian = 4*self.xa**2*self.v0*z*v/(1-v*v)**2
        integral = 0.5*np.dot(weights, survival*jacobian)
        return self.b0 - self.xa**2*self.sample(1.)[0] - integral


def check_case(xa, ratio):
    ref = DirectSeries(xa, ratio)
    reference = np.array([ref.sample(j/128)[0] for j in range(1, 129)])
    p_ref = ref.b0-reference[-1]
    w_ref = ref.energy(144)
    w_quad_change = abs(w_ref-ref.energy(96))
    minimum = minimize_scalar(lambda u: ref.sample(u)[0], bounds=(0., 1.),
                              method="bounded", options={"xatol": 1e-12})
    if not minimum.success:
        raise ArithmeticError("Reference minimum search failed")
    rebound_ref = reference[-1]-minimum.fun
    fine = de_survival(xa, ratio, 8192)
    for n in (2048, 4096, 8192):
        s = de_survival(xa, ratio, n)
        t = np.pi*np.arange(n+1)/(2*n)
        x = xa+(1-xa)*np.cos(t)**2
        x[0], x[-1] = 1., xa
        p = s[0]-s[-1]
        w = s[0]-xa**2*s[-1]-simpson(2*x*s*(1-xa)*np.sin(2*t), x=t)
        p_old, w_old, rebound_old = de_model(xa, ratio, n)
        first, missed, count = ref.sample(1/n)
        jmin = s.argmin()
        indices = (1, 2, 3, jmin, n-2, n-1, n)
        direct_error = max(abs(s[j]-ref.sample(j/n)[0]) for j in indices)
        sample_error = max(direct_error, np.max(abs(s[n//128::n//128]-reference)))
        nested_error = np.max(abs(s-fine[::8192//n]))
        rebound = s[-1]-s[jmin]
        if not (s.shape == (n+1,) and s[0] == ref.b0 and np.isfinite(s).all()
                and 0 < jmin < n and s[-1] > s[-2] and rebound > 0
                and max(sample_error, nested_error, abs(p-p_ref)) < 5e-12
                and max(abs(w-w_ref), w_quad_change) < 5e-11):
            raise ArithmeticError((xa, ratio, n, jmin, sample_error, nested_error,
                                   abs(p-p_ref), abs(w-w_ref), w_quad_change))
        yield dict(xa=xa, R=ratio, n=n, P=p, W=w, P_direct=p_ref, W_direct=w_ref,
                   abs_P_error=abs(p-p_ref), abs_W_error=abs(w-w_ref),
                   W_direct_quadrature_change=w_quad_change,
                   max_abs_S_direct=sample_error, max_abs_S_vs_8192=nested_error,
                   first_loss=s[0]-s[1], first_loss_direct=ref.b0-first,
                   first_direct_modes=count, first_loss_500=ref.b0-first+missed,
                   first_500_abs_error=missed, first_500_relative_error=missed/(ref.b0-first),
                   first_abs_error=abs(s[1]-first),
                   last_increment=s[-1]-s[-2], rebound=rebound, rebound_direct=rebound_ref,
                   rebound_grid_error=abs(rebound-rebound_ref),
                   min_fraction=jmin/n, min_fraction_direct=minimum.x,
                   P_old=p_old, W_old=w_old, rebound_old=rebound_old,
                   P_minus_old=p-p_old, W_minus_old=w-w_old)


if __name__ == "__main__":
    cases = ((.1, 2), (.1, 5), (.1, 10), (.1, 20), (.1, 50), (.1, 100),
             (.16, 6), (.3, 2), (.3, 5), (.3, 50), (.5, 20), (.9, 2), (.9, 100))
    rows = [row for xa, ratio in cases for row in check_case(xa, ratio)]
    with (ROOT/"data"/"mirror_p0_de_check.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for key in ("max_abs_S_direct", "max_abs_S_vs_8192", "abs_W_error",
                "P_minus_old", "W_minus_old", "first_abs_error", "first_500_abs_error"):
        print(f"{key}: max absolute value {max(abs(r[key]) for r in rows):.5g}")
