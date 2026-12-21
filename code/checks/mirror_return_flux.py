"""Spherical first-entry measure with the speed permitted to recross the barrier.

The exit threshold stays at x=.1 when the stopping speed is reduced. Use the
transpose of the jump chain and record each cut-edge reward separately. See
mirror_hit_flux.py for the barrier-stopped case and mirror_referee_speed.py
for the two backward moment solves.

Run python code/checks/mirror_return_flux.py from the project root.
"""
import csv
from pathlib import Path
from mirror_referee_speed import solve

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from mirror_referee_speed import BARRIER, collision_rates, jump_rates

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "flight"
THRESHOLD = np.sqrt(BARRIER)
SPECTRA = OUT / 'return_flux'


def _operator(ratio, n, stop, xmax=1.2):
    """Return I-P^T, initial interior masses, cone endpoint mass and open edges."""
    if not (ratio > 1 and n >= 20 and n % 10 == 0 and 0.<stop<THRESHOLD and abs(n*stop-round(n*stop)) < 1.e-9
            and xmax > 1 and abs(n*xmax-round(n*xmax)) < 1.e-9):
        raise ValueError("Use R>1, n a multiple of 10, lower and upper speeds on grid")
    m = n//2
    dx, da = 1./n, np.pi/(2*m)
    speeds = np.arange(round(stop*n), round(xmax*n)+1)*dx
    angles = np.arange(m)*da
    edge = np.arccos(np.sqrt(np.maximum(0., 1-BARRIER/speeds**2)/ratio))
    inside = angles[None,:] < edge[:,None]-1.e-11
    inside[0,:] = False
    i, j = np.where(inside)
    i, j = i.astype(np.int32), j.astype(np.int32)
    x, a = speeds[i], angles[j]
    ids = np.arange(len(x), dtype=np.int32)
    labels = np.full(inside.shape, -1, dtype=np.int32)
    labels[i,j] = ids

    # Linear functionals in |mu| match backward quadrature including the last
    # half-cell. Its known endpoint value corresponds to a hit at speed one.
    born = i == round((1-stop)*n)
    b0 = np.sqrt(1-(1-BARRIER)/ratio)
    gaps = np.diff(np.r_[np.sin(a[born]), b0])
    injection = np.zeros(len(x))
    injection[born] = .5*(np.r_[0., gaps[:-1]] + gaps)
    endpoint = .5*gaps[-1]
    assert injection.min() >= 0. and abs(injection.sum()+endpoint-b0) < 1.e-13

    D, drift, nu = (z[i] for z in collision_rates(speeds, 1))
    boundary_x = np.sqrt(BARRIER/np.maximum(1.e-20, 1-ratio*np.cos(a)**2))
    right = np.minimum(dx, boundary_x-x)
    assert right.min() > 0
    down, up = jump_rates(D, drift, np.full_like(x,dx), right)
    left, pole = jump_rates(nu, -nu*np.tan(a), np.full_like(x,da),
                            np.minimum(edge[i]-a,da))
    # For x <= sqrt(d), the cone is closed even at the pole. Suppress the
    # last polar jump as in the backward solver. Upward speed jumps remain
    # active, including those whose destination lies across the cone boundary.
    pole[(x <= THRESHOLD+1.e-12) & (j == m-1)] = 0.
    total = down+up+left+pole
    rows, cols, values = [ids], [ids], [np.ones(len(x))]
    cuts = {}
    # Assemble the transpose directly. Incoming probabilities are in columns.
    for direction, rate in enumerate((down, up, left, pole)):
        if direction == 0:
            nxt = labels[i-1, j]
        elif direction == 1:
            nxt = labels[np.where(i==len(speeds)-1, i-1, i+1), j]
        elif direction == 2:
            nxt = labels[i, np.abs(j-1)]
        else:
            nxt = labels[i, np.minimum(j+1,m-1)]
            nxt[j==m-1] = -1
        ok = nxt >= 0
        prob = rate/total
        rows.append(nxt[ok])
        cols.append(ids[ok])
        values.append(-prob[ok])
        if direction == 2:
            assert ok.all()
        else:
            hit = boundary_x[~ok] if direction == 1 else x[~ok]
            cuts[direction] = ids[~ok], prob[~ok], hit
    operator = coo_matrix((np.concatenate(values), (np.concatenate(rows),
                         np.concatenate(cols))), shape=(len(x),len(x))).tocsc()
    operator.eliminate_zeros()
    return operator, injection, endpoint, 1-b0, cuts


def _distribution(ratio, n, stop, xmax=1.2):
    operator, injection, endpoint, prompt, cuts = _operator(ratio,n,stop,xmax)
    visits = spsolve(operator, injection, permc_spec="MMD_AT_PLUS_A")
    residual = abs(operator@visits-injection).max()
    assert residual < 1.e-9 and visits.min() >= -1.e-10
    idx, prob, _ = cuts[0]
    stopped = visits[idx] @ prob
    hits, weights = [np.array([1.])], [np.array([endpoint])]
    for direction in (1,3):
        idx, prob, speed = cuts[direction]
        hits.append(speed)
        weights.append(prob*visits[idx])
    speed, inverse = np.unique(np.concatenate(hits), return_inverse=True)
    mass = np.bincount(inverse, weights=np.concatenate(weights))
    assert mass.min() >= -1.e-11
    keep = mass > 0.
    speed, mass = speed[keep], mass[keep]
    assert speed.min() > THRESHOLD and speed.max() <= xmax+1.e-10
    balance = abs(stopped+prompt+mass.sum()-1.)
    assert balance < 1.e-9
    info = dict(R=ratio,n=n,diffusion=1,x_stop=stop,stop_keV=3500*stop**2,xmax=xmax,states=len(visits),
                hit_nodes=len(speed),prompt=prompt,trapezoid_endpoint=endpoint,
                P=mass.sum(),P_total=mass.sum()+prompt,K=mass@(speed**2-BARRIER)
                +prompt*(1-BARRIER),stopped=stopped,balance=balance,residual=residual)
    return speed, mass, prompt, info


def run():
    SPECTRA.mkdir(exist_ok=True, parents=True)
    grids = [(40,800),(40,400),(40,1200),(41,800),(50,800),
             (40.2,800),(40.4,800),(40.6,800)]
    rows = []
    for ratio, n in grids:
        for stop in (.075,.05):
            x,m,p,row = _distribution(ratio,n,stop)
            target = SPECTRA/f"return_R{ratio:g}_n{n}_s{stop:g}.npz"
            np.savez_compressed(target, x_hit=x, masses=m, prompt=p)
            print(target.name, "P_total=%.10f K=%.10f balance=%.2g" %
                  (row["P_total"],row["K"],row["balance"]), flush=True)
            rows.append(row)

    # Compare P excluding prompt births and K including prompt births. This
    # verifies assembly and bookkeeping on the same grid, not continuum error.
    with (OUT/"return_flux.csv").open("w",newline="",encoding="utf8") as fp:
        writer = csv.DictWriter(fp,fieldnames=list(rows[0])+["adj_minus_back_P","adj_minus_back_K"])
        writer.writeheader()
        for row in rows:
            ref = solve(row["R"],row["n"],1,"sphere",x_stop=row["x_stop"],x_max=1.2)
            for key in ("P","K"):
                err = row[key] - ref[key]
                assert abs(err)<1.e-10, (row["R"],row["n"],row["x_stop"],key,err)
                row["adj_minus_back_"+key] = err
            writer.writerow(row)
            fp.flush()
            print("backward", row["R"], row["n"], row["x_stop"],
                  row["adj_minus_back_P"], row["adj_minus_back_K"], flush=True)


if __name__ == "__main__":
    run()
