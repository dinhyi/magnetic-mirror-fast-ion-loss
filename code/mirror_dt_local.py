"""Local first-return coefficient for the high-energy DT clock.
The exact positive rational formula uses the actual pair kernel. The operational
version tested here uses the leading short-distance finite part, Eq. (33).
No Monte Carlo data are used to build the coefficients.
"""
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
import pandas as pd
from mirror_second_dt import coeff, T, two_h

BASE=Path(__file__).resolve().parents[1]/"data"/"flight"
LENGTH=10.


def components(n):
    # Reverse the order of integration in the finite part.
    # Under t=T*y^2 the singular initial log is integrable. Cluster h at zero
    # but leave enough resolution near h=t for a fast-varying birth clock.
    s,g=roots_legendre(n)
    y=.5*(1+s)
    t=T*y*y
    dt=T*y*g
    a,w,k=coeff(t,True)
    h=t[:,None]*y[None,:]
    old=coeff(t[:,None]-h,True)[0]
    regular=((two_h(h)*old-a[:,None]/h)@(g*.5))*t
    logpart=np.log(t/(k*LENGTH))+np.euler_gamma
    d_raw=(a*logpart+regular)/(4*LENGTH)
    # Replace only the logarithmic initial singularity; compare with simple
    # clipping at zero as a check on the contribution from the first flight.
    d_fit=(a*np.logaddexp(0.,logpart)+regular)/(4*LENGTH)
    assert np.all(d_fit>0)
    return t,dt,a,w,k,d_raw,d_fit


def main():
    references=pd.read_csv(BASE/"dt_transition_mc.csv")
    cases=references[references.level==4].sort_values('R')
    rows=[]
    for n in (128,256,512):
        t,dt,a,w,k,d_raw,d_fit=components(n)
        C=dt*w*a/(2*LENGTH)
        B=C@d_raw
        for row in cases.itertuples():
            R=row.R
            leading=dt@(w*2*a/(4*LENGTH*R+a*np.log(R)))
            global_two=C.sum()/(R+B/C.sum())
            local=C@(1/(R+d_fit))
            clipped=C@(1/(R+np.maximum(0,d_raw)))
            # Nested bins in loss time. Each bin uses the same pair density.
            sums=[]
            for m in (1,4,16,64):
                weights=np.add.reduceat(C,np.arange(0,n,n//m))
                pair=np.add.reduceat(C*d_fit,np.arange(0,n,n//m))
                sums.append(np.sum(weights/(R+pair/weights)))
            assert min(np.diff(sums+[local]))>-1.e-13
            rows.append(dict(R=R,nodes=n,length=LENGTH,mc=row.K,se=row.K_se,
                         C=C.sum(),B=B,B_smoothed=C@d_fit,q_birth=4*R*LENGTH/coeff(np.array([0.]),True)[0][0],
                         leading=leading,global_two=global_two,local=local,clipped=clipped,
                         bin1=sums[0],bin4=sums[1],bin16=sums[2],bin64=sums[3]))
    df=pd.DataFrame(rows)
    df.to_csv(BASE/"dt_local.csv",index=False)
    f=df[df.nodes==512]
    print('C, B, smoothed B',f.iloc[0][['C','B','B_smoothed']].to_list())
    print(f[['R','q_birth','mc','leading','global_two','local','clipped']].to_string(index=False))
    for k in ("leading","global_two","local","clipped"):
        print(k,100*(f[k]/f.mc-1).to_numpy())
    print('max relative grid change',max(abs(f.local.to_numpy()/df[df.nodes==256].local.to_numpy()-1)))


if __name__=="__main__":
    main()
