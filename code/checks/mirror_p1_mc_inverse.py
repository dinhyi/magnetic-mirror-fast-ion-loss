"""Independent paired-path confirmation at two preselected mirror ratios."""
import csv
import sys
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"code"))
from mirror_p1_mc import CHUNK, OUT, batch, grid, records, simulate
import numpy as np

XA = .1
RATIOS = (126.1802451, 40.)
SEED = 674281939
SAMPLES = 2**20
STEPS = 16384
WORKERS = 14


def run_paths():
    start = perf_counter()
    batch(1,1,*grid(XA,40,32,False),False)
    with (OUT/"mc_inverse_batches.csv").open("w",encoding="utf8",newline="") as file:
        writer = None
        for idx,ratio in enumerate(RATIOS,1):
            case = (XA,ratio)
            q = 1-np.sqrt(1-(1-XA**2)/ratio)
            s,paths = simulate(case,idx,SAMPLES,STEPS,WORKERS,SEED)
            for raw in records(case,idx,s,paths,SEED):
                if not raw["method"].startswith("bridge"):
                    continue
                row = {k:raw[k] for k in ("xa","R","case","seed","batch","size",
                                           "method","steps","qmax","P","W")}
                row["prompt"] = q
                row["K"] = (1-XA**2)*q + raw["W"]-XA**2*raw["P"]
                if writer is None:
                    writer = csv.DictWriter(file,fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
            file.flush()
            print(ratio,(1-q)*np.mean(paths[:,:3]>=0,axis=0),
                  round(perf_counter()-start,1),"seconds",flush=True)


def reference(ratio):
    """Read no model solution until paths and weights are committed to CSV."""
    from mirror_p0_angle import solve_angles
    from mirror_p0_scan import coordinates
    n = 4096
    S = solve_angles(XA,ratio,n,n//2)[0]
    energy = coordinates(XA,n)[0]
    P = S[0]-S[-1]
    W = -np.diff(S)@(.5*(energy[1:]+energy[:-1]))
    K = -np.diff(energy)@(1-.5*(S[1:]+S[:-1]))
    assert abs(K-((1-XA**2)*(1-S[0])+W-XA**2*P))<1e-12
    return np.array([P,W,K])


def summarize():
    with (OUT/"mc_inverse_batches.csv").open(encoding="utf8") as file:
        batches = list(csv.DictReader(file))
    count = SAMPLES//CHUNK
    assert len(batches)==3*count*len(RATIOS)
    results = []
    for idx,ratio in enumerate(RATIOS,1):
        target = reference(ratio)
        if idx==1:
            assert abs(target[2]-.03)<1e-9
        q = 1-np.sqrt(1-(1-XA**2)/ratio)
        base = dict(xa=XA,R=ratio,prompt=q,case=idx,seed=SEED,samples=SAMPLES,
                    batches=count,fine_steps=STEPS)
        samples = []
        for n in (STEPS//4,STEPS//2,STEPS):
            selected = [r for r in batches if int(r["case"])==idx and int(r["steps"])==n]
            assert [int(r["batch"]) for r in selected]==list(range(count))
            assert all(int(r["seed"])==SEED and float(r["R"])==ratio for r in selected)
            values = np.array([[float(r[k]) for k in ("P","W","K")] for r in selected])
            assert np.allclose(values[:,2],.99*q+values[:,1]-.01*values[:,0],
                               rtol=0.,atol=1e-15)
            samples.append(values)
        coarse,mid,fine = samples
        for label,values,diff in (
                ("bridge_coarse",coarse,False),("bridge_mid",mid,False),
                ("bridge_fine",fine,False),("mid_minus_coarse",mid-coarse,True),
                ("fine_minus_mid",fine-mid,True),("extrap_mid",2*mid-coarse,False),
                ("extrap_fine",2*fine-mid,False),
                ("extrap_change",2*fine-3*mid+coarse,True)):
            # All differences and extrapolations are formed within a batch.
            # The K column retains the covariance between first-hit P and W.
            row = dict(**base,method=label)
            mean = values.mean(axis=0)
            stderr = values.std(axis=0,ddof=1)/np.sqrt(count)
            for j,name in enumerate(("P","W","K")):
                row[name] = mean[j]
                row[name+"_se"] = stderr[j]
                row[name+"_ref"] = "" if diff else target[j]
                row[name+"_z"] = "" if diff else (mean[j]-target[j])/stderr[j]
            results.append(row)
            print(ratio,label,mean,stderr,flush=True)
    with (OUT/"mc_inverse.csv").open("w",encoding="utf8",newline="") as file:
        writer = csv.DictWriter(file,fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


if __name__=="__main__":
    run_paths()
    summarize()
