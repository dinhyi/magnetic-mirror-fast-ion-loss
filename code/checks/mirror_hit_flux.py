"""Distribution of first entry into the loss cone for a stochastic speed.

Use the spherical backward jump rates, cut-cell geometry and injection
quadrature of mirror_referee_speed.py. The transpose solution counts visits
of the jump chain. Each absorbing edge has its own first-hit speed, so this
recovers the whole measure in one solve instead of sweeping reward bins.
The lower boundary is first arrival at E=35 keV. The upper speed reflects.

Run python code/checks/mirror_hit_flux.py from the project root.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from mirror_referee_speed import BARRIER, collision_rates, jump_rates

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "flight"
STOP = 0.1


def _operator(ratio, n, diffusion, xmax):
    """Return I-P^T, initial interior masses, cone endpoint mass and open edges."""
    if not (ratio > 1 and n >= 20 and n % 10 == 0 and diffusion in (0, 1)
            and xmax > 1 and abs(n*xmax-round(n*xmax)) < 1.e-9):
        raise ValueError("Use R>1, n a multiple of 10, diffusion 0/1 and xmax>1 on grid")
    m = n//2
    dx, da = 1./n, np.pi/(2*m)
    speeds = np.arange(round(STOP*n), round(xmax*n)+1)*dx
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
    born = i == round((1-STOP)*n)
    b0 = np.sqrt(1-(1-BARRIER)/ratio)
    gaps = np.diff(np.r_[np.sin(a[born]), b0])
    injection = np.zeros(len(x))
    injection[born] = .5*(np.r_[0., gaps[:-1]] + gaps)
    endpoint = .5*gaps[-1]
    assert injection.min() >= 0. and abs(injection.sum()+endpoint-b0) < 1.e-13

    D, drift, nu = (z[i] for z in collision_rates(speeds, diffusion))
    boundary_x = np.sqrt(BARRIER/np.maximum(1.e-20, 1-ratio*np.cos(a)**2))
    right = np.minimum(dx, boundary_x-x)
    assert right.min() > 0
    down, up = jump_rates(D, drift, np.full_like(x,dx), right)
    left, pole = jump_rates(nu, -nu*np.tan(a), np.full_like(x,da),
                            np.minimum(edge[i]-a,da))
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


def _distribution(ratio, n, diffusion, xmax):
    operator, injection, endpoint, prompt, cuts = _operator(ratio,n,diffusion,xmax)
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
    assert speed.min() > STOP and speed.max() <= xmax+1.e-10
    balance = abs(stopped+prompt+mass.sum()-1.)
    assert balance < 1.e-9
    info = dict(R=ratio,n=n,diffusion=diffusion,xmax=xmax,states=len(visits),
                hit_nodes=len(speed),prompt=prompt,trapezoid_endpoint=endpoint,
                P=mass.sum(),P_total=mass.sum()+prompt,K=mass@(speed**2-BARRIER)
                +prompt*(1-BARRIER),stopped=stopped,balance=balance,residual=residual)
    return speed, mass, prompt, info


def hit_flux(ratio, n, diffusion, xmax=1.2):
    """Return (x_hit, masses, prompt). Arrays are sorted in increasing x_hit.

    masses are unconditioned, exclude births inside the cone and include a
    quadrature endpoint weight at x=1. Restart these on the cone boundary.
    prompt = 1-b0 must instead be sampled with |mu| uniform on [b0,1].
    """
    return _distribution(ratio,n,diffusion,xmax)[:3]


def run():
    (OUT/"hit_flux").mkdir(exist_ok=True, parents=True)
    with (ROOT/"data"/"manuscript"/"referee_speed.csv").open(encoding="utf8") as fp:
        backward = {(int(r["R"]),round(1./float(r["dx"])),int(r["speed_diffusion"]),
                     float(r["x_max"])):r for r in csv.DictReader(fp)
                    if r["geometry"]=="sphere" and float(r["x_stop"])==STOP}
    with (ROOT/"data"/"p1"/"li_comparison.csv").open(encoding="utf8") as fp:
        fv = {int(float(r["R"])):r for r in csv.DictReader(fp)
              if r["clock"]=="Li_table" and r["c"]=="2" and r["n"]=="4096"}
    cases = [(R,n,1,1.2) for n in (800,400) for R in (40,41,50,39,5)]
    cases += [(40,1200,1,1.2),(40,400,1,1.4),(40,800,1,1.4)]
    cases += [(R,n,0,1.2) for n in (400,800) for R in (40,50,5)]
    rows = []
    for case in cases:
        R,n,diffusion,xmax = case
        x,m,p,row = _distribution(*case)
        for key in ("P","K"):
            row["adj_minus_back_"+key] = ""
            row["adj_minus_fv_"+key] = ""
            if case in backward:
                err = row[key]-float(backward[case][key])
                assert abs(err)<1.e-10, (case,key,err)
                row["adj_minus_back_"+key] = err
            if not diffusion and R in fv:
                err = row[key]-float(fv[R][key])
                assert abs(err) < (.001 if key=="P" else .00015), (case,key,err)
                row["adj_minus_fv_"+key] = err
        if diffusion and xmax==1.2:
            target = OUT/"hit_flux"/f"hit_flux_R{R}_n{n}_D{diffusion}.npz"
            np.savez_compressed(target, x_hit=x, masses=m, prompt=p)
        rows.append(row)
        print(case,"P_total=%.10f K=%.10f balance=%.2g" %
              (row["P_total"],row["K"],row["balance"]),flush=True)
    with (OUT/"hit_flux_checks.csv").open("w",newline="",encoding="utf8") as fp:
        writer = csv.DictWriter(fp,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    run()
