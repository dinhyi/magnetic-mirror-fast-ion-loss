"""Compare Li (2026) Fig. 6.7 with the printed 2025 angular step at Dxx=0.

Only the controlled continuous-time equations are solved. Optional --records
reads the two original files strictly as fixed binary arrays, with git blob
checks. Never import, execute or unpickle any code from the external repository.
Data version github.com/gxcli/fp_montecarlocorrection/tree/331f512a1b3e014e27c6fd9beb9906c0cc0f1b20
"""
import argparse
import csv
import hashlib
from pathlib import Path
import pickletools
import sys

import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.interpolate import PchipInterpolator
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code"))
from mirror_p0_angle import coefficients, time_grid, integrate
from mirror_ratio_check import scattering_per_log_speed

OUTPUT = ROOT / "data" / "p1"
D = .01
XA = .1
CUT = .999
DENSITIES = {"Li_table": 1.03, "Li_code": 1.30}  # 1e14 per cm^3
BLOBS = {"mesa": "ae4b8a77a941ba7ff4808ddb520c97924b8c3162",
         "nopar": "d939dd9afcf03b8c30105bf1028197263d65550c"}


def write(name, rows):
    with (OUTPUT / f"li_{name}.csv").open("w", encoding="utf-8", newline="") as file:
        table = csv.DictWriter(file, fieldnames=rows[0])
        table.writeheader()
        table.writerows(rows)


def li_rates(x, ne):
    """Li 5.2.2, with common 15 keV background; return -dx/dtbar, nu and Zperp."""
    x = np.asarray(x)
    masses = np.array([3.34e-24, 5.0e-24, 9.11e-28]) / 6.64e-24
    density_log = np.array([.485, .485, ne])*np.array([24.686, 24.934, 20.355])
    parallel = density_log / masses
    w = parallel / parallel.sum()
    w_perp = density_log / density_log.sum()
    z_parallel = 3500./15.
    z_perp = .5*z_parallel*density_log.sum()/parallel.sum()
    y = x[..., None]*np.sqrt(masses*z_parallel)
    error = erf(y)
    slow = error - 2/np.sqrt(np.pi)*y*np.exp(-y*y)
    average = np.sum(slow*w, axis=-1)
    drag = z_parallel*average/x**2
    nu = (z_perp*np.sum(error*w_perp, axis=-1) - .25*average/x**2)/x**3
    return drag, nu, z_perp


def clock_density(x, clock):
    """Return ds/d(-ln x)."""
    if clock == "Mesa_2025":
        return scattering_per_log_speed(x)
    drag, nu, _ = li_rates(x, DENSITIES[clock])
    return x*nu/drag


def asymptotic(clock, n):
    x = np.linspace(1., XA, n+1)
    s = cumulative_simpson(clock_density(x, clock)/x, x=-x, initial=0.)
    row = dict(clock=clock, n=n, T=s[-1])
    if clock == "Mesa_2025":
        row.update(Zperp="", first_x="")
    else:
        drag, _, z_perp = li_rates(1., DENSITIES[clock])
        row.update(Zperp=z_perp, first_x=1.-1.e-5*drag)
    for c in range(3):
        row["K_limit_c"+str(c)] = simpson(2*x*(-np.expm1(-(2-c)*s)), x=-x)
    return row


def solve(clock, ratio, n):
    """Pre-existing moving-grid integrator. c-1 multiplies the tan term in the flux."""
    h, stages, idx = time_grid(n)
    width, motion, diffusion = coefficients(XA, ratio, stages)
    xs = XA+(1-XA)*np.cos(np.pi*stages/2)**2
    if clock != "Mesa_2025":
        diffusion *= clock_density(xs, clock)/scattering_per_log_speed(xs)
    z = np.linspace(0., 1., n//2+1)
    face = z*(1.99-.99*z)
    face[-1] = 1.
    b0 = np.sqrt(1-(1-D)/ratio)
    initial = np.diff(np.sin(np.arcsin(b0)*face))
    x = XA+(1-XA)*np.cos(np.pi*np.arange(n+1)/(2*n))**2
    hits = []
    for c in range(3):
        lost, remaining, minimum = integrate(initial.copy(), face, h, width, motion, diffusion, c-1)
        if minimum < -1.e-9 or lost.min() < -1.e-11 or abs(lost.sum()+remaining-b0) > 1.e-7:
            raise ArithmeticError((clock, ratio, n, c, minimum, remaining))
        F = np.r_[0., lost.cumsum()[idx-1]]
        hits.append(F)
        early = float(PchipInterpolator(-x, F)(-CUT))
        W = .5*(x[:-1]**2+x[1:]**2) @ np.diff(F)
        K = (1.-D)*(1.-b0)+W-D*F[-1]
        yield dict(clock=clock, R=ratio, n=n, angle_cells=n//2, c=c,
                   P=F[-1], P_x_le_0999=F[-1]-early, W=W, K=K)
    assert np.max(np.diff(hits, axis=0)) < 1.e-8


def records(folder):
    for label, expected in BLOBS.items():
        name = label + "_num1000000.0_dt1e-05_steps1000000_R5_Phi0.01.pkl"
        path = folder / name
        if not path.exists():
            path = folder / (name+".raw")
        data = path.read_bytes()
        sha = hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
        if sha != expected:
            raise ValueError("File differs from the April commit: "+name)
        # Only the two BINBYTES payloads of these two known arrays are used.
        samples, counts = [arg for op, arg, _ in pickletools.genops(data) if op.name == "BINBYTES"]
        x, xi = np.frombuffer(samples, "<f8").reshape(-1, 2).T
        step = np.frombuffer(counts, "<i8")
        assert len(x) == len(step) and np.min(np.abs(xi)-np.sqrt(1-(1-D/x**2)/5)) >= -1.e-12
        mask = x <= CUT
        expected_x = 1.-1.e-5*li_rates(1., DENSITIES["Li_code"])[0]
        assert np.max(abs(x[step == 1]-expected_x)) < 1.e-13
        yield dict(series=label, git_blob=sha, births=1000000, recorded=len(x),
                   plotted=int(mask.sum()), fraction=mask.sum()/1.e6, first_x=x.max(),
                   earliest_plotted_step=step[mask].min())


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, help="Original loss_data/1000000 directory")
    args = parser.parse_args()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    if args.records:
        observed = list(records(args.records))
        assert [r["plotted"] for r in observed] == [538245, 348077]
        write("counts", observed)
    clocks = ("Mesa_2025", "Li_table", "Li_code")
    limits = [asymptotic(clock, n) for clock in clocks for n in (16384, 65536)]
    for low, high in zip(limits[::2], limits[1::2]):
        for field in ("T", "K_limit_c0", "K_limit_c1"):
            assert abs(low[field]-high[field]) < 1.e-10
    write("limits", limits)
    rows = []
    for clock in clocks:
        for ratio in (5., 50., 450.):
            coarse = list(solve(clock, ratio, 2048))
            fine = list(solve(clock, ratio, 4096))
            rows.extend(coarse+fine)
            for a, b in zip(coarse, fine):
                for field in ("P", "P_x_le_0999", "K"):
                    assert abs(a[field]-b[field]) < 2.e-5, (a,b)
            print(clock, ratio, [(b["c"], b["P"], b["K"]) for b in fine])
    write("comparison", rows)


if __name__ == "__main__":
    run()
