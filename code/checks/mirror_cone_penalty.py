"""Angularly constrained comparison for the mirror loss cone.

Run from the repository root:
    python code/checks/mirror_cone_penalty.py

The column lambda_cone uses an analytic comparison for the slope Q, not
a numerical solution of an elliptic problem. The two other variants use
both comparison slopes or the actual slope from an auxiliary ODE. All
reported numbers are floating point, not certified enclosures.
"""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_return_bounds import F, THETA, constants, slope
from mirror_joint import D, OUT, MASS, WEIGHT, collision_rates

E0 = 3500.
BETA = THETA - 1.5/D
# The weights in mirror_joint omit the common alpha mass in the denominator.
Q_COLL = WEIGHT @ MASS/(6.64e-24*WEIGHT.sum())


def radial(y):
    """Generator A*d_yy - m*d_y + nu*Delta_S2 for y=x^2."""
    x = np.sqrt(np.asarray(y))
    B, drift, nu = collision_rates(x, 1)
    return 4*y*B, -2*(B+x*drift), nu


def harmonic_slope(b, lam, tol):
    """Solve in the physical y coordinate. The terminal P_s(1)=lam*P_y(d)."""
    def rhs(y, u):
        A, m, nu = radial(y)
        return u[1], (m*u[1]+6*nu*u[0])/A
    sol = solve_ivp(rhs, [b, D], [0., 1.], rtol=tol, atol=tol*1.e-3,
                    method="DOP853")
    assert sol.success
    return lam*sol.y[1, -1]/sol.y[0, -1]


def compare(xstop, R):
    b = xstop**2
    lam = constants(xstop)[0]
    assert 1/(2*THETA) <= b < D and 0 < lam <= D and R > 1
    y = np.linspace(b, D, 513)
    A, m, nu = radial(y)
    a = A/nu*(slope(y)/lam)**2
    assert np.all(np.diff(a) > 0)
    w = np.sqrt(6./a[[-1, 0]])
    qlo, qhi = w/np.tanh(w)
    q = harmonic_slope(b, lam, 1.e-12)
    q2 = harmonic_slope(b, lam, 1.e-9)
    assert qlo <= q <= qhi and abs(q2-q) < 1.e-8
    J = 1+THETA*Q_COLL/(2*BETA*F(D))+2/(BETA*R*D)
    def benefit(p):
        return max(0., (2*(p-1)/3-lam/(R*D))/(p*J))
    reduction = benefit(qlo)
    # Starting at the speed-only bound is also valid if the linear correction
    # gives no improvement. This grid uses mirror ratios where it does improve.
    assert reduction > 0
    weaker = reduction*qlo/((2*qlo+qhi)/3)
    strong = lam*(1-reduction)
    k = lam/(q*J)
    M = q/lam
    assert k <= strong and M*D >= 1 and k*M < 1
    # Lower minus upper normal derivative at y=d. The positive-part kink
    # at z=r(y) is treated separately by Tanaka's formula.
    for z in (0.,1.):
        jump = ((strong-lam)/lam
                + k*((2/3)*(q-1)/lam - z*q/lam + M*z-1/(R*D)))
        assert jump > -1.e-11
    # Secondary numerical check of the generator on the non-exit side.
    # The analytic proof uses y*nu/m <= Theta*Q_COLL/(4*beta*F(d)).
    yy = np.geomspace(D, 10., 4097)
    A, m, nu = radial(yy)
    r = (1-D/yy)/R
    rp = D/(R*yy**2)
    f = 1+M*(yy-D)
    assert np.all(m >= A*BETA)
    assert np.all(yy*nu/m <= THETA*Q_COLL/(4*BETA*F(D)))
    for z in (r, 1.):
        L = -m*M*(z-r) + f*(nu*(4-6*z)+m*rp) + 2*A*rp*(1-M*D)/yy
        assert np.max((-m-k*L)/m) <= 1.e-12
    return dict(x_stop=xstop, stop_keV=E0*b, R_min=R, a_min=a[0], a_max=a[-1],
                Q_lower=qlo, Q_upper=qhi, Q_ode=q, Q_ode_change=abs(q-q2), J=J,
                lambda_speed=lam, lambda_cone=strong, speed_keV=E0*lam,
                cone_keV=E0*strong, reduction_pct=100*reduction,
                two_slope_keV=E0*lam*(1-weaker), ode_keV=E0*lam*(1-benefit(q)))


def main():
    rows = [compare(bottom, R) for bottom in (.075,.05)
            for R in (10., 20., 40., 50., 100.)]
    path = OUT/"cone_penalty.csv"
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for row in rows:
        if row["R_min"]==40:
            print(row)


if __name__=="__main__":
    main()
