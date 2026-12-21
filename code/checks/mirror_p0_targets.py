"""Compare directly at energy cuts and at the inferred mirror ratios."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.interpolate import PchipInterpolator
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mirror_p0_scan import E0,MODELS,DATA,paths,save,coordinates
from mirror_volterra import solve

def bands():
    edges=np.array([3500.,1000.,350.,140.,35.])
    r=2/np.pi*np.arccos(np.sqrt((np.sqrt(edges/E0)-.1)/.9))
    rows=[]
    for R in (5,50):
        for n,m in [(2048,800),(4096,1600)]:
            S=paths(.1,R,n,m)
            u,t=coordinates(.1,n)
            dp=-np.diff(S,axis=1)
            dw=.5*(u[1:]+u[:-1])*dp
            for i,model in enumerate(MODELS):
                def sum_bands(values):
                    cdf=PchipInterpolator(np.arange(n+1)/n,np.r_[0,values.cumsum()])
                    return np.diff(cdf(r))
                for high,low,P,W in zip(edges,edges[1:],sum_bands(dp[i]),sum_bands(dw[i])):
                    rows.append(dict(xa=.1,R=R,model=model,n=n,E_high_keV=high,E_low_keV=low,P=P,W=W))
    save('bands',rows)

def crosscheck():
    with (DATA/'targets.csv').open() as f:
        targets=[r for r in csv.DictReader(f) if r['model']=='sphere' and r['n']=='2048']
    rows=[]
    for row in targets:
        target,R=float(row['target']),float(row['R'])
        for n in (4096,8192):
            s=solve(.1,R,n)
            total=s['prompt']+s['p'].sum()
            kinetic=s['prompt']+s['w'].sum()-.01*total
            result=kinetic if row['metric']=='terminal_kinetic' else total
            rows.append(dict(xa=.1,R=R,n=n,metric=row['metric'],target=target,value=result,
                         difference=result-target,tail_P=s['tail_P'],tail_W=s['tail_W']))
    print('Largest target error',max(abs(x['difference']) for x in rows))
    save('target_volterra',rows)

if __name__=='__main__':
    bands()
    crosscheck()
