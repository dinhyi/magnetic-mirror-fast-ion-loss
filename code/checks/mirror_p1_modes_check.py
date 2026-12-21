"""Validation of roots, masses, moment sum rules and numerical convergence.

Run after code/mirror_p1_modes.py. Uses one thread under the thread limits in
the report. Nothing is written outside data/p1/modes_check*.csv.
"""

from pathlib import Path
import csv
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mirror_p1_modes import OUT, decomposition, lookup, p0_rows, save, spectrum

# Vary rate, width and accumulated diffusion. Include very short paths and
# both ends of the ratio range, plus the reference case in Appendix J.
CASES = [(xa,r) for xa in (.10,.30,.50,.70,.90)
         for r in (2.,5.,20.,50.,100.)] + [(.16,6.)]


def check_static():
    """Independent ODE in r=atanh(mu), with two simultaneous quadratures."""
    def rhs(r, z):
        f, fp, _, _ = z
        metric = 1./np.cosh(r)**2
        return [fp, -lam*metric*f, metric*f, metric*f*f]

    def node(r, z):
        return z[0]

    rows = []
    with (OUT/"modes_fixed_spectrum.csv").open(encoding="utf8") as fp:
        for row in csv.DictReader(fp):
            rho, k = float(row["rho"]), int(row["k"])
            b, lam = float(row["b"]), float(row["lambda_sphere"])
            end = np.log1p(b)+.5*np.log(rho)
            sol = solve_ivp(rhs,(0., end),[1.,0.,0.,0.],method="DOP853",
                            rtol=2.e-12,atol=2.e-14,events=node)
            f, fp_end, a, b2 = sol.y[:,-1]
            count = np.count_nonzero(sol.t_events[0] < end-1.e-7)
            if not sol.success or count != k:
                raise ArithmeticError((rho,k,count))
            w = a*a/(b*b2)
            # At an exact zero the shape derivative formula in r yields
            # d f(end)/d lambda = integral(f² dmu) / f_r(end).
            correction = -f*fp_end/b2
            rows.append(dict(rho=rho,k=k,interior_nodes=count,end_value=f,
                             relative_lambda_correction=correction/lam,weight_ode=w,
                             weight_error=w-float(row["weight_sphere"])))
    save("check_shooting",rows)
    for key in ("end_value","relative_lambda_correction","weight_error"):
        print(key, max(abs(r[key]) for r in rows))
    assert max(abs(r["weight_error"]) for r in rows)<1.e-9
    assert max(abs(r["relative_lambda_correction"]) for r in rows)<1.e-9

    ratios = sorted({r["rho"] for r in rows})
    spec = spectrum(np.log(ratios),256)
    sums = []
    for rho, values in zip(ratios,spec):
        b = np.sqrt(1.-1/rho)
        mfpt = (.5*np.log(rho)+np.log1p(b))/b-1.
        for n in (16,64,256):
            lam, w = values[:n].T
            missing = 1.-np.sum(w)
            err = mfpt-np.sum(w/lam)
            bound = missing/lam[-1]
            assert 0. < missing and -5.e-11 < err < bound+5.e-11
            sums.append(dict(rho=rho,K=n,missing_weight=missing,mean_time=mfpt,
                             mean_time_remainder=err,bound=bound))
    save("check_sum",sums)
    print("mean time, 256 modes",max(abs(r["mean_time_remainder"]) for r in sums if r["K"]==256))


def check_moving():
    refs = p0_rows()
    rows = []
    tested = ("raw","principal","rates","weights","both","diagonal")
    fields = [name+"_"+stage for name in ("P","W") for stage in tested]
    baseline = {}
    for moving in (True,False):
        name = "moving" if moving else "fixed"
        with (OUT/("modes_"+name+".csv")).open(encoding="utf8") as fp:
            for row in csv.DictReader(fp):
                key = (moving,float(row["xa"]),float(row["R"]))
                if key[1:] in CASES:
                    baseline[key] = {field:float(row[field]) for field in fields}
    table = lookup()
    for label,model,n,tail in [
            ("proxy_slow",table,2048,1.),("proxy_fast",table,2048,9.),
            ("time",table,4096,3.),("direct",64,2048,3.),
            ("fine",lookup(128,.005),4096,3.)]:
        for (moving,xa,ratio), orig in baseline.items():
            if label=="direct" and moving and (xa,ratio) not in ((.1,5.),(.5,20.),(.9,100.)):
                continue
            new = decomposition(xa,ratio,model,refs[xa,ratio],n=n,moving=moving,tail_rate=tail)
            errors = {field:new[field]-orig[field] for field in fields}
            rows.append(dict(test=label,moving=moving,xa=xa,R=ratio,n=n,K=new["K"],
                             tail_rate=tail,**errors))
        print(label, *(max(abs(row[key]) for key in fields if key.startswith(name)
                            for row in rows if row["test"]==label) for name in ("P","W")))
    save("check_grid",rows)
    assert max(abs(r[k]) for r in rows for k in fields)<5.e-6


if __name__=="__main__":
    check_static()
    check_moving()
