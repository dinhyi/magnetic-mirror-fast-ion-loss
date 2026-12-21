"""Keep R*l fixed, change l by a factor 100. Test energy and number separately.
The 1000 m track is a mathematical probe of the model, not a device choice.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import cumulative_simpson
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mirror_second_dt import T, BATCH, OUT, batch, initial, coeff
from mirror_dt_smooth import RATIOS, solve


def main():
    ell=1000.
    table,cdf=initial(ell)
    t=np.linspace(0.,T,len(table))
    cum=cumulative_simpson(coeff(t,True)[0]/(2*ell),x=t,initial=0.)
    assert np.min(np.diff(cum))>=0
    with ThreadPoolExecutor(max_workers=8) as pool, (OUT/'dt_holdout.csv').open('w',encoding='utf8',newline='') as fp:
        j=0
        for R in RATIOS:
            r=R*10/ell
            model=solve(r,3200,True,3.5,ell)
            coarse=solve(r,1600,True,3.5,ell)
            for name,base in [('P',cum),('K',cdf)]:
                for lev,b in [(2,128),(4,384)]:
                    seed=30166277+100000*j
                    def simulate(i):
                        return batch(seed+i,table,base,r,ell,lev)[0]
                    counts=np.array(list(pool.map(simulate,range(b))))
                    samples=(BATCH-counts)*(base[-1]/(BATCH*r))
                    ref=samples.mean()
                    err=samples.std(ddof=1)/np.sqrt(b)
                    row=dict(length=ell,R=r,weight=name,level=lev,seed=seed,paths=b*BATCH,
                             free=base[-1]/r,mc=ref,se=err,model=model[name],coarse=coarse[name],
                             rel_pct=100*(model[name]/ref-1),z=(model[name]-ref)/err)
                    if j==0:
                        w=csv.DictWriter(fp,fieldnames=list(row))
                        w.writeheader()
                    w.writerow(row)
                    j+=1
                    fp.flush()
                    print(r,name,lev,ref,err,row['rel_pct'],row['z'],flush=True)


if __name__=="__main__":
    main()
