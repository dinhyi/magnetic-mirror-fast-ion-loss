"""Compare MC batch moments to an exact test and to P0 after path generation."""
import csv
from collections import defaultdict

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator

from mirror_p1_mc import (CASES, CHUNK, METHODS, OUT, QMAX, ROOT, SEED,
                          REFINE_SEED, REFINE_CASES, clock, grid)

VARIABLES = ("P", "W", "Mt", "mean_E_keV", "mean_time_s")
RAW = ("P", "W", "Mt")+tuple(f"bin{i}" for i in range(8))


def save(name, rows):
    with (OUT/(name+".csv")).open("w",encoding="utf8",newline="") as file:
        writer = csv.DictWriter(file,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def batches(prefix,seed,steps):
    cache = defaultdict(lambda: defaultdict(list))
    with (OUT/(prefix+"_batches.csv")).open(encoding="utf8") as file:
        for row in csv.DictReader(file):
            case = int(row["case"])
            values = cache[case][row["method"]]
            assert len(values)==int(row["batch"]) and int(row["seed"])==seed
            assert int(row["size"])==CHUNK and float(row["qmax"])==QMAX
            assert (float(row["xa"]),int(row["R"]))==(((.1,5),)+CASES)[case]
            assert int(row["fixed"])==int(case==0)
            assert int(row["steps"])==(steps//4,steps//2,steps)[METHODS.index(row["method"])%3]
            values.append([float(row[name]) for name in RAW])
    for case,data in cache.items():
        expected = 256 if seed==SEED and case in (1,2,3) else 128
        assert set(data)==set(METHODS) and all(len(v)==expected for v in data.values())
    return cache


def exact_fixed(xa):
    """For mu in [0,1/sqrt(3)] the initial density is proportional to -P2."""
    q = np.linspace(0.,QMAX,65537)
    gap = (1-xa**2)*np.exp(-q)
    x = np.sqrt(xa**2+gap)
    time = (2114.3/(3*3819.5))*np.log((233.33+3819.5)/(233.33+3819.5*x**3))
    s = clock(q,xa)
    ds = .25*gap*(140.14+16.369*x-.5/x**2)/(x*x*(233.33+3819.5*x**3))
    flux = 6*np.exp(-6*s)*ds
    edges = xa+(1-xa)*np.cos(np.pi*np.arange(9)/16)**2
    q_edges = np.r_[-np.log((edges[:-1]**2-xa**2)/(1-xa**2)),QMAX]
    bins = -np.diff(np.exp(-6*PchipInterpolator(q,s)(q_edges)))
    exact_P = -np.expm1(-6*s[-1])
    assert abs(simpson(flux,x=q)-exact_P)<2e-12
    assert abs(bins.sum()-exact_P)<2e-12
    return np.r_[exact_P,simpson(flux*x*x,x=q),simpson(flux*time,x=q),bins]


def reference(xa, ratio):
    """Use the P0 spectrum only after simulations. Cross-check its totals."""
    with np.load(ROOT/"data"/"p0"/"spectra.npz") as data:
        i, = np.flatnonzero(data["xa"]==xa)
        j, = np.flatnonzero(data["R"]==ratio)
        k, = np.flatnonzero(data["models"]=="sphere")
        tranches = [data[name][i,j,k] for name in ("dP","dW","dMt_s")]
        values = np.r_[[v.sum() for v in tranches],tranches[0].reshape(8,16).sum(axis=1)]
    with (ROOT/"data"/"p0"/"scan.csv").open(encoding="utf8") as file:
        row, = [r for r in csv.DictReader(file) if r["model"]=="sphere" and
                float(r["xa"])==xa and float(r["R"])==ratio]
    pp,ww,tt = (float(row[name]) for name in ("P","W","mean_time_s"))
    np.testing.assert_allclose(values[:3],[pp,ww,pp*tt],rtol=1e-11)
    return values


def estimate(values):
    """Independent batch fluctuations. Use the delta method for ratios."""
    means = values.mean(axis=0)
    pp,ww,tt = means[:3]
    energy,time = 3500*ww/pp,tt/pp
    influence = values-means
    de = (3500*influence[:,1]-energy*influence[:,0])/pp
    dt = (influence[:,2]-time*influence[:,0])/pp
    means = np.r_[pp,ww,tt,energy,time,means[3:]]
    influence = np.column_stack((influence[:,:3],de,dt,influence[:,3:]))
    return means,influence


def se(influence):
    return np.std(influence,ddof=1,axis=0)/np.sqrt(len(influence))


def diagnostics(xa,ratio,fixed,steps):
    s,walls = grid(xa,ratio,steps,fixed)
    # Density in |mu| never exceeds one for the moving-cone initial state.
    # The fixed-wall test is compared directly at s_end without truncation.
    gap = (xa**-2-1)*np.exp(-QMAX)
    delta = .5*np.log1p(gap)*(140.14+16.369)/(2*233.33)
    cap = gap/((1+gap)*ratio)
    tail = 0. if fixed else 2*(delta+np.sqrt(delta**2+cap*delta))
    # Interpolate the energy on the independent clock used in the generator.
    q = np.linspace(0.,QMAX,65537)
    inv = PchipInterpolator(clock(q,xa),xa**2+(1-xa**2)*np.exp(-q))
    test = np.linspace(0.,QMAX,131073)
    interpolation = np.max(abs(inv(clock(test,xa))-(xa**2+(1-xa**2)*np.exp(-test))))
    out = dict(s_end=s[-1],tail_bound=tail,interp_grid_change=interpolation,
               max_ds=np.diff(s).max(),min_width=walls.min())
    for j,stride in enumerate((4,2,1)):
        boundary = walls[::stride,j]
        diff = np.diff(s[::stride])
        out[f"max_ratio_{len(diff)}"] = np.max(diff/np.cos(boundary[:-1])**2)
        out[f"max_drift_move_{len(diff)}"] = np.max(diff*np.tan(boundary[:-1]))
    return out


def main(refine):
    table, changes, bins, checks = [], [], [], []
    seed,steps = (REFINE_SEED,8192) if refine else (SEED,4096)
    prefix = "mc_refine" if refine else "mc"
    data = batches(prefix,seed,steps)
    assert set(data)==set(REFINE_CASES if refine else range(1+len(CASES)))
    for idx,(xa,ratio) in enumerate(((.1,5),)+CASES):
        if idx not in data:
            continue
        ref = exact_fixed(xa) if idx==0 else reference(xa,ratio)
        ref = estimate(ref[None,:])[0]
        sample = {key:np.asarray(v) for key,v in data[idx].items()}
        count = len(sample["bridge_fine"])*CHUNK
        base = dict(case=idx,xa=xa,R=ratio,fixed=int(idx==0),samples=count,
                    seed=seed,fine_steps=steps)
        checks.append(dict(**base,**diagnostics(xa,ratio,idx==0,steps)))
        # Treat an O(h) bias model as a sensitivity check only.
        sample["extrap_mid"] = 2*sample["bridge_mid"]-sample["bridge_coarse"]
        sample["extrap_fine"] = 2*sample["bridge_fine"]-sample["bridge_mid"]
        all_estimates = {k:estimate(v) for k,v in sample.items()}
        edges = 3500*(xa+(1-xa)*np.cos(np.pi*np.arange(9)/16)**2)**2
        for method,(mu,fluctuation) in all_estimates.items():
            error = se(fluctuation)
            r = dict(**base,method=method)
            for j,key in enumerate(VARIABLES):
                r[key],r[key+"_se"],r[key+"_ref"] = mu[j],error[j],ref[j]
                r[key+"_z"] = (mu[j]-ref[j])/error[j]
            table.append(r)
            if method=="bridge_fine":
                print(idx,xa,ratio,mu[:3],error[:3],(mu[:3]-ref[:3])/error[:3])
            assert abs(mu[5:].sum()-mu[0])<1e-12
            for j in range(8):
                k = j+len(VARIABLES)
                bins.append(dict(**base,method=method,bin=j+1,E_high_keV=edges[j],
                                 E_low_keV=edges[j+1],dP=mu[k],dP_se=error[k],
                                 dP_ref=ref[k],z=(mu[k]-ref[k])/error[k]))
        for left,right in (("bridge_mid","bridge_coarse"),("bridge_fine","bridge_mid"),
                           ("bridge_fine","node_fine"),("extrap_fine","extrap_mid")):
            mu1,psi1 = all_estimates[left]
            mu2,psi2 = all_estimates[right]
            error = se(psi1-psi2)
            r = dict(**base,left=left,right=right)
            for j,key in enumerate(VARIABLES):
                r[key+"_change"],r[key+"_se"] = mu1[j]-mu2[j],error[j]
            changes.append(r)
    save(prefix+"_summary",table)
    save(prefix+"_bins",bins)
    save(prefix+"_changes",changes)
    save(prefix+"_grid",checks)


if __name__=="__main__":
    main(False)
    main(True)
