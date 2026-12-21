"""DT scan: first-hit spectra, conditional means and energy ledgers.

Run with a compatible Numba + NumPy + SciPy installation. Only the angular
solvers require Numba. P and W are per birth and exclude the prompt loss.
DE_raw has a signed law. Its ratios are diagnostics, not physical means.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter
import argparse
import csv

import numpy as np
from mirror_p0_angle import solve_angles
from mirror_p0_de import de_survival

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"data"/"p0"
FIG = ROOT/"fig"/"p0"
# A grid closed under R -> 2R for all the points up to R=50.
R_VALUES = np.array(sorted({r*2**k for k in range(6)
                 for r in (2.,2.2,2.4,2.5,2.75,3.,3.125,3.25,3.5,3.75)
                 if r*2**k <= 100}))
XA_VALUES = np.arange(10,91,2)/100.
MODELS = ("sphere","flat","DE_raw","DE_monotone")
CHECKS = ((.1,2),(.1,5),(.1,10),(.1,50),(.1,100),(.16,6),(.3,5),(.5,20),(.9,2))
E0 = 3500.  # keV
TAU_I, ZI, ZE = 2114.3, 233.33, 3819.5
BINS = 128


def coordinates(xa, n):
    x = xa+(1-xa)*np.cos(np.pi*np.arange(n+1)/(2*n))**2
    x[0],x[-1] = 1.,xa
    t = TAU_I/(3*ZE)*np.log((ZI+ZE)/(ZI+ZE*x**3))
    return x*x, t


def paths(xa, ratio, n, m):
    sphere, flat = solve_angles(xa,ratio,n,m)
    raw = de_survival(xa,ratio,n)
    return np.array([sphere, flat, raw, np.minimum.accumulate(raw)])


def save(name,rows):
    DATA.mkdir(exist_ok=True)
    with (DATA/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def collapse(values):
    """Sum fine increments into 128 common bins, ordered from E0 down."""
    return values.reshape((len(MODELS),BINS,-1)).sum(axis=2)


def summarize(xa, ratio, S):
    n = S.shape[1]-1
    u,t = coordinates(xa,n)
    u_mid = 0.5*(u[1:]+u[:-1])
    t_mid = 0.5*(t[1:]+t[:-1])
    p = -np.diff(S,axis=1)
    P = p.sum(axis=1)
    W = p@u_mid
    Mt = p@t_mid
    b0 = np.sqrt(1-(1-xa**2)/ratio)
    d = xa*xa
    S_end = S[:,-1]
    if (np.max(abs(S[:,0]-b0))>1e-12 or not np.isfinite(S).all()
            or P.min()<=0 or np.min(p[[0,1,3]]) < -1e-10):
        raise ArithmeticError(("Invalid curves",xa,ratio,P,np.min(p[[0,1,3]])))
    # Integrals of the surviving mass against energy removed by drag.
    drag_step = (S[:,1:]+S[:,:-1])*0.5*(-np.diff(u))
    D = drag_step.sum(axis=1)
    Di = drag_step@(ZI/(ZI+ZE*u_mid**1.5))
    De = drag_step@(ZE*u_mid**1.5/(ZI+ZE*u_mid**1.5))
    raw_clock = 0.5*(S[:,1:]+S[:,:-1])@np.diff(t)
    exit_end = 1-b0+W-d*(1-S_end)
    potential = d*(1-S_end)
    residual = d*S_end
    neg = np.maximum(-p,0.).sum(axis=1)
    # Independent checks of mass, energy, drag split, and restricted mean time.
    errors = np.array([P+S_end-b0, D+residual+W-b0,
                       D+residual+potential+exit_end-1, D-De-Di, Mt+t[-1]*S_end-raw_clock])
    if abs(errors).max()>2e-12:
        raise ArithmeticError(("Ledger does not close",xa,ratio,errors))
    values = []
    for j,name in enumerate(MODELS):
        values.append(dict(xa=xa,R=ratio,Phi_keV=E0*d,model=name,prompt=1-b0,
            P=P[j],W=W[j],S_end=S_end[j],P_all=1-S_end[j],W_all=1-b0+W[j],
            mean_E_keV=E0*W[j]/P[j],mean_time_s=Mt[j]/P[j],closure_time_s=t[-1],
            mean_trapped_to_exit_or_closure_s=raw_clock[j]/b0,
            drag=D[j],drag_ions=Di[j],drag_electrons=De[j],residual=residual[j],
            barrier=potential[j],terminal_kinetic=exit_end[j],negative_mass=neg[j],
            E_at_min_S_keV=E0*u[np.argmin(S[j])],
            balance_max=abs(errors[:,j]).max()))
    return values, np.stack((collapse(p), collapse(p*u_mid),collapse(p*t_mid)),axis=-1)


def case(args):
    xa,ratio = args
    coarse = paths(xa,ratio,1024,400)
    fine = paths(xa,ratio,2048,800)
    a,bins_a = summarize(xa,ratio,coarse)
    b,bins_b = summarize(xa,ratio,fine)
    compare = []
    for j,name in enumerate(MODELS):
        diag = dict(xa=xa,R=ratio,model=name,
            max_abs_S=max(abs(coarse[j]-fine[j,::2])),
            max_abs_bin=max(abs(bins_b[j,:,0]-bins_a[j,:,0])),
            sum_abs_bin=sum(abs(bins_b[j,:,0]-bins_a[j,:,0])))
        for field in ("P","W","drag","mean_E_keV","mean_time_s","negative_mass"):
            diag["abs_"+field] = abs(b[j][field]-a[j][field])
        compare.append(diag)
    return b,bins_b,compare


def write_detailed(packed):
    table = []
    for i,xa in enumerate(XA_VALUES):
        e,t = coordinates(xa,BINS)
        e *= E0
        for j,ratio in enumerate(R_VALUES):
            if (xa,ratio) not in CHECKS and not (xa in (.3,.6,.9) and ratio in (2.,5.,50.,100.)):
                continue
            for k,model in enumerate(MODELS):
                bins = packed[i,j,k]
                total = bins[:,0].sum()
                for b,(p,w,mt) in enumerate(bins):
                    table.append(dict(xa=xa,R=ratio,model=model,i=b+1,E_high_keV=e[b],E_low_keV=e[b+1],
                        t_start_s=t[b],t_end_s=t[b+1],dP=p,dW=w,dMt_s=mt,
                        J_per_keV=p/(e[b]-e[b+1]),conditional_per_keV=p/total/(e[b]-e[b+1]),
                        conditional_per_s=p/total/(t[b+1]-t[b])))
    save("spectra_examples",table)


def gains(rows):
    lookup = {(r["xa"],r["R"],r["model"]):r for r in rows}
    gains = []
    for row in rows:
        xa,r,name = row["xa"],row["R"],row["model"]
        # Permit rounding in decimal ratios on the geometric grid.
        if r > 50:
            continue
        for end in ((2*r,50.) if r==5 else (2*r,)):
            new = lookup[xa,end,name]
            result = dict(xa=xa,Phi_keV=row["Phi_keV"],R_from=r,R_to=end,model=name)
            for col in ("prompt","P","W","P_all","W_all","barrier","terminal_kinetic"):
                result[col+"_decrease"] = row[col]-new[col]
            for col in ("S_end","residual","drag","drag_electrons","drag_ions"):
                result[col+"_increase"] = new[col]-row[col]
            gains.append(result)
    save("gains",gains)


def main(workers):
    start = perf_counter()
    jobs = [(xa,r) for xa in XA_VALUES for r in R_VALUES]
    print(len(jobs),"locations",len(R_VALUES),"ratios",len(XA_VALUES),"barriers",flush=True)
    paths(.1,5.,256,128)  # compile before starting worker threads
    all_rows, bins, comparisons = [],[],[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i,(rows, spectra, checks) in enumerate(pool.map(case,jobs)):
            all_rows.extend(rows)
            bins.append(spectra)
            comparisons.extend(checks)
            if (i+1)%300==0:
                print("processed",i+1,round(perf_counter()-start,1),"s",flush=True)
    packed = np.array(bins).reshape(len(XA_VALUES),len(R_VALUES),len(MODELS),BINS,3)
    save("scan",all_rows)
    save("grid_change",comparisons)
    gains(all_rows)
    write_detailed(packed)
    xgrid = np.array([coordinates(xa,BINS) for xa in XA_VALUES])
    np.savez_compressed(DATA/"spectra.npz",xa=XA_VALUES,R=R_VALUES,models=np.array(MODELS),
                        E_edges_keV=E0*xgrid[:,0],t_edges_s=xgrid[:,1],
                        dP=packed[...,0],dW=packed[...,1],dMt_s=packed[...,2])
    print("Done",round(perf_counter()-start,2),"s",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=8)
    main(parser.parse_args().workers)
