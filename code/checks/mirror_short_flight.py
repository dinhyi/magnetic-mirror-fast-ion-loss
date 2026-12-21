"""Leading short-flight correction with speed diffusion and a reopened cone.

Run python code/checks/mirror_short_flight.py.  The coefficients are obtained
from the first-entry problem only.  The final comparison uses the previously
saved 10 m flights, independently of the choice of grid for the coefficients.
This is a finite-length check, not an estimate of the rate of the remainder.
"""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.linalg import splu
from scipy.special import zeta

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_joint import D, OUT, TAU, V0, XMAX, collision_rates
from mirror_return_bounds import constants
from mirror_return_flux import _operator

BETA = -zeta(.5) / np.sqrt(2*np.pi)
LABELS = ("G", "K", "joint", "parallel")


def gamma(x, ratio):
    """Normal volatility of w=d-x^2[1-R(1-xi^2)] per sqrt(metre) at w=0."""
    B, _, nu = collision_rates(x, 1)
    mu2 = 1-(1-D/x**2)/ratio
    assert np.all((mu2 > 0) & (mu2 <= 1))
    radial = 4*B*(D/x)**2
    angular = 4*nu*x**4*ratio**2*mu2*(1-mu2)
    return np.sqrt(2*(radial+angular)/(V0*TAU*x*np.sqrt(mu2)))


def geometry(ratio, n, stop):
    # Reconstruct the row ordering used by mirror_return_flux._operator.
    x = np.arange(round(stop*n), round(XMAX*n)+1)*(1./n)
    edge = np.arccos(np.sqrt(np.maximum(0., 1-D/x**2)/ratio))
    lat = np.arange(n//2)*(np.pi/n)
    interior = lat[None, :] < edge[:, None]-1.e-11
    interior[0, :] = False
    i, j = np.where(interior)
    ids = np.full(interior.shape, -1, dtype=np.int32)
    ids[i, j] = np.arange(len(i))
    w = D-x[i]**2*(1-ratio*np.cos(lat[j])**2)
    assert w.min() > 0
    return x[i], w, ids, i, j


def coefficient(ratio, n, stop):
    # Factorize once.  Forward visits and backward rewards use transposes.
    A, source, endpoint, prompt, cuts = _operator(ratio, n, stop, XMAX)
    x, w, ids, i, j = geometry(ratio, n, stop)
    assert len(x) == len(source)
    lu = splu(A, permc_spec="MMD_AT_PLUS_A")
    visits = lu.solve(source)
    rhs = np.zeros((len(x), 2))
    for direction in (1, 3):
        idx, prob, y = cuts[direction]
        rhs[idx, 0] += prob
        rhs[idx, 1] += prob*(y*y-D)
    entry = lu.solve(rhs, trans="T")
    residual = max(np.abs(A@visits-source).max(), np.abs(A.T@entry-rhs).max())
    assert residual < 1.e-9 and visits.min() > -1.e-10
    total = source@entry+(endpoint+prompt)*np.array([1., 1.-D])
    assert np.max(np.abs(total-visits@rhs-(endpoint+prompt)*np.array([1., 1.-D]))) < 1.e-10
    # Smooth extensions of the two boundary rewards minus their harmonic
    # extensions.  The joint normal derivative is q_K + lambda*q_G.  Below
    # d the affine extension still has the correct first jet at the pole.
    h = np.column_stack((1-entry[:, 0], x*x-D-entry[:, 1]))
    lam = constants(stop)[0]
    result = np.zeros((2, 4))
    check = prompt*np.array([1., 1.-D])
    for direction in (1, 3):
        idx, prob, y = cuts[direction]
        valid = prob > 0  # excludes suppressed polar jumps below the barrier
        idx, prob, y = idx[valid], prob[valid], y[valid]
        mass = visits[idx]*prob
        if direction == 3:
            # The trapezoidal endpoint is a quadrature weight on the trapped
            # side of the birth cone.  It is distinct from the prompt mass.
            birth = np.isclose(y, 1., atol=1.e-13, rtol=0)
            assert birth.sum() == 1
            mass[birth] += endpoint
        check += [mass.sum(), mass@(y*y-D)]
        prev = ids[i[idx]-(direction == 1), j[idx]-(direction == 3)]
        assert prev.min() >= 0 and np.all(w[prev] > w[idx])
        # Estimate lim h/w at the cut.  Keep the one-point estimate as a
        # check, then linearly extrapolate h/w from the two interior points.
        single = h[idx]/w[idx, None]
        old = h[prev]/w[prev, None]
        limit = single+(single-old)*w[idx, None]/(w[prev, None]-w[idx, None])
        weights = BETA*mass*gamma(y, ratio)
        for row, derivative in zip(result, (single, limit)):
            row[:2] += weights@derivative
            row[3] += weights.sum()
    assert np.max(np.abs(check-total)) < 1.e-10
    result[:, 2] = result[:, 1]+lam*result[:, 0]
    assert result.min() > 0  # specific to these comparisons; K has no general sign
    return result, total, residual


def reference(ratio, stop):
    """Use the finest existing flight simulation for each pair."""
    tag = {40:"fine", 41:"detail", 50:"base"}[ratio]
    with (OUT/f"return_{tag}.csv").open(encoding="utf8") as f:
        r = max((row for row in csv.DictReader(f)
                 if float(row["R"]) == ratio and float(row["x_stop"]) == stop),
                key=lambda row: int(row["grid"]))
    mc = {k:float(v) for k, v in r.items() if k != "method"}
    m = np.sqrt(1-(1-D)/ratio)
    prompt_parallel = ratio*(1-m)**2*(1+2*m)/3
    G = mc["P_instant"]-mc["P"]
    K = mc["K_instant"]-mc["K"]
    J = K+constants(stop)[0]*G
    return tag, mc, prompt_parallel, np.array([G, K, J, mc["K_parallel"]-prompt_parallel])


def main():
    assert abs(BETA-.582597157939) < 1.e-12
    rows = []
    for R in (40, 41, 50):
        for a in (.05, .075):
            tag, mc, parallel0, observed = reference(R, a)
            length = mc["length_m"]
            previous = None
            for n in (400, 800, 1200):
                (single, extrap), entry, residual = coefficient(R, n, a)
                if n == mc["grid"]:
                    assert np.max(np.abs(entry-[mc["P_instant"], mc["K_instant"]])) < 1.e-10
                pred = extrap*np.sqrt(length)
                row = dict(R=R, x_stop=a, grid=n, length_m=length, source=tag,
                           mc_grid=int(mc["grid"]), mc_level=int(mc["level"]),
                           G_entry=entry[0], K_entry=entry[1], parallel_prompt=parallel0,
                           G_se=mc["P_se"], K_se=mc["K_se"], parallel_se=mc["K_parallel_se"],
                           residual=residual)
                for k, key in enumerate(LABELS):
                    row[f"{key}_single"] = single[k]
                    row[f"{key}_coef"] = extrap[k]
                    row[f"{key}_pred"] = pred[k]
                    row[f"{key}_obs"] = observed[k]
                    row[f"{key}_relative"] = pred[k]/observed[k]-1
                rows.append(row)
                print(R, a, n, "pred", pred, "flight", observed,
                      "relative", pred/observed-1, flush=True)
                if n == 1200:
                    assert np.max(np.abs(extrap/previous-1)) < .03
                    assert np.max(np.abs(single/extrap-1)) < .05
                previous = extrap
    with (OUT/"short_flight.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
