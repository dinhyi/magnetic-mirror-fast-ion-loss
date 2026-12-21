"""Scale-function bounds and threshold checks for stops below 35 keV.
The integrals and all bounds using numerical entry distributions are floating
point diagnostics. They are separate from the ordering result in the paper.
"""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_legendre
from mirror_joint import OUT, D, collision_rates

THETA=3500./15.
zq,wq=roots_legendre(40)


def F(y):
    x=np.sqrt(np.asarray(y))
    return 2*x**3*collision_rates(x,1)[0]


def slope(y):
    return np.exp(THETA*(y-D))*F(D)/F(y)


def scale(y,b):
    # S(b)=0, S'(d)=1. Vectorised Gauss integration.
    h=(np.asarray(y)-b)/2
    return h*(slope(b+h[...,None]*(1+zq))@wq)


@lru_cache(None)
def constants(a):
    b=a*a
    if a==.1:
        return 0.,D,0.
    lam=scale(D,b)
    c=brentq(lambda y:scale(y,b)-(y-D)*slope(y),D,.04,xtol=1e-15)
    assert abs(lam-quad(slope,b,D,epsabs=1.e-15)[0])<1.e-13
    assert abs(quad(slope,b,c)[0]-(c-D)*slope(c))<1.e-13
    # Numerically check the optimal linear coefficient and the envelope value.
    h=1.e-8
    assert 0 < lam-h*lam/(scale(D+h,b)-lam) < 2.e-6*lam
    return lam,c,lam/slope(c)


def excess(energy,a):
    _,c,_=constants(a)
    out=np.zeros_like(energy)
    low=energy<c
    out[low]=scale(energy[low],a*a)/slope(c)-(energy[low]-D)
    assert np.all(out>=-1e-12)
    return out


def moments():
    combined=[]
    for tag in ['base','fine','roots','detail']:
        r=pd.read_csv(OUT/f'return_{tag}.csv')
        r['source']=tag
        combined.append(r)
    s=pd.read_csv(OUT/'joint_one.csv').iloc[:5].copy()
    s=s[s.R.isin([40,41,50])].copy()
    s['source']='original'
    s['x_stop']=.1
    s['stop_keV']=35.
    combined.append(s)
    cases=pd.concat(combined,ignore_index=True)
    rows=[]
    for v in cases.itertuples():
        a=v.x_stop
        lam,c,h0=constants(a)
        inc=0.
        if a<.1:
            with np.load(OUT/'return_flux'/f'return_R{v.R:g}_n{v.grid}_s{a:g}.npz') as f:
                mass,x,p=f['masses'],f['x_hit'],float(f['prompt'].item())
                assert abs(p+sum(mass)-v.P_instant)<1.e-10
                assert abs((1-D)*p+mass@(x*x-D)-v.K_instant)<1.e-10
                inc=mass@excess(x*x,a)
        slack=v.K_instant-v.K+lam*(v.P_instant-v.P)
        assert slack>0 and v.K<v.K_instant+inc
        rows.append(dict(source=v.source,R=v.R,x_stop=a,stop_keV=v.stop_keV,
                   grid=v.grid,level=v.level,P_instant=v.P_instant,K_instant=v.K_instant,
                   P=v.P,P_se=v.P_se,K=v.K,K_se=v.K_se,lam=lam,lam_keV=3500*lam,
                   c=c,c_keV=3500*c,H_at_d=h0,extra_allowance=inc,
                   K_upper=v.K_instant+inc,joint_slack=slack))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'return_bounds.csv',index=False)
    return df


def brackets(df):
    rows=[]
    def add(metric,a,n,lo,hi,x0,x1,y0,y1,target):
        assert (y0-target)*(y1-target)<0
        root=x0+(target-y0)*(x1-x0)/(y1-y0)
        rows.append(dict(metric=metric,stop_speed=a,grid=n,left=lo,right=hi,x0=x0,x1=x1,
                         y0=y0,y1=y1,target=target,estimate=root))
    for n in (800,1200):
        for a in (.075,.05):
            s=df[(df.grid==n)&(df.x_stop==a)].set_index("R")
            add("R_at_5pct",a,n,40.2,40.4,40.2,40.4,s.loc[40.2,'K'],s.loc[40.4,'K'],.05)
    for n in (800,1600):
        s=df[(df.grid==n)&(df.R==40)].set_index('x_stop')
        base='joint_zero' if n==800 else 'joint_target'
        off=pd.read_csv(OUT/f'{base}.csv')
        off=off[(off.R==40)&(off.diffusion==0)].iloc[0]
        l,r=.09,.09125
        add('stop_keV_at_equal_P',np.nan,n,l,r,3500*l*l,3500*r*r,s.loc[l,'P'],s.loc[r,'P'],off.P)
    out=pd.DataFrame(rows)
    out.to_csv(OUT/'return_brackets.csv',index=False)
    print(out.round(7).to_string(index=False))


if __name__=="__main__":
    table=moments()
    print(table.query("R in [40,41] and x_stop in [.1,.075,.05]")[[
       'R','grid','x_stop','P','K','lam_keV','c_keV','H_at_d','K_upper','joint_slack'
    ]].round(8).to_string(index=False))
    brackets(table)
