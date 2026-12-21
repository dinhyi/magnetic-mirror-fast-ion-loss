"""Finite-R approximations and independent tests for Section 6.
No Monte Carlo values are used in the approximations. K and P include prompt directions.
"""
import math
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from numba import njit
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp

DATA=Path(__file__).resolve().parents[1]/'data'/'flight'
D=.01


@njit
def sweep(ell,R,T,phase,pw,v,vw,jmax):
    # At each inspection integrate |mu| times the incident density over the cap.
    # Its even Legendre moments are removed before the next propagation.
    j=np.arange(0,jmax+1,2)
    atten=np.exp(-ell*j*(j+1))
    modes=np.empty((len(v),len(j)))
    k_total=0.
    p_total=0.
    for ph in range(len(phase)):
        a=np.zeros(len(j))
        a[0]=1.
        n=0
        while (n+phase[ph])*ell<T:
            s=(n+phase[ph])*ell
            w=(1-D)*(1-s/T)
            z=w/(D+w)
            width=(z/R)/(1+math.sqrt(1-z/R))
            remove=np.zeros(len(j))
            for m in range(len(v)):
                mu=1-width*v[m]
                odd=mu
                even=1.
                inc=a[0]
                modes[m,0]=1.
                for i in range(1,len(j)):
                    l=2*i
                    even=((2*l-1)*mu*odd-(l-1)*even)/l
                    modes[m,i]=even
                    inc+=a[i]*even
                    odd=((2*l+1)*mu*even-l*odd)/(l+1)
                assert inc > -1.e-10
                mass=width*vw[m]*mu*inc
                for i in range(len(j)):
                    remove[i]+=mass*modes[m,i]
            k_total+=pw[ph]*w*remove[0]
            p_total+=pw[ph]*remove[0]
            a=(a-(2*j+1)*remove)*atten
            n+=1
    return np.array([k_total,p_total])


def regular(ell,R,T=0.5,fine=True):
    # Split at a change in the number of inspections, then subdivide
    # geometrically to resolve the rapid collapse of the final cone.
    if ell>=T:
        return first(T)/(ell*R)
    phase,pw=roots_legendre(18 if fine else 11)
    v,vw=roots_legendre(32 if fine else 22)
    edge=T/ell%1
    if min(edge,1-edge)<1e-10:
        edge=1.
    bounds=[0.,edge]
    if edge<1.:
        bounds.append(1.)
    for hi in bounds[1:].copy():
        delta=D*T/((1-D)*ell)
        while delta<hi:
            bounds.append(hi-delta)
            delta*=4
    bounds=sorted(set(bounds))
    out=np.zeros(2)
    jmax=int(np.ceil(np.sqrt((44 if fine else 28)/ell)))
    for lo,hi in zip(bounds,bounds[1:]):
        out+=sweep(ell,R,T,lo+.5*(hi-lo)*(1+phase),.5*(hi-lo)*pw,
                   (v+1)*.5,vw*.5,jmax)
    return out


def leading_local(ell,R,T):
    # First row: directly integrate Theorem 4. Second: frozen lifetime with survival.
    def f(s,y):
        w=(1-D)*(1-s/T)
        z=w/(D+w)
        base=z*np.log(R)+4*R*ell
        h4=2*z/base
        h=2*z/(base+z*(-np.log(max(z,1e-100))+12*ell**2/np.pi**2))
        return [w*h4,h4,w*h*(1-y[3]),h*(1-y[3]),w*h4*(1-y[5]),h4*(1-y[5])]
    sol=solve_ivp(f,[0,T],np.zeros(6),rtol=2.e-11,atol=2.e-14,method="DOP853")
    assert sol.success
    return sol.y[:,-1].reshape(3,2)


@lru_cache(None)
def first(T):
    # Evaluated analytically from u linear.
    return T/2*np.array([(.5-2*D+1.5*D**2-D**2*np.log(D))/(1-D),
                         1+D*np.log(D)/(1-D)])


def values(ell,R,T,C,B,Breg=None):
    lead,loc,hazard=leading_local(ell,R,T)
    vals=dict(leading=lead,local=loc,hazard=hazard,free=C/R,
              raw=C/R-B/R**2,pade=C/(R+B/C))
    if Breg is not None:
        reg=regular(ell,R,T)
        reg0=regular(ell,R,T,False)
        matched=1/(1/reg+(B-Breg)/C**2)
        short=1/(1/reg-short_data(T)[0]/(48*ell*C**2))
        vals.update(regular=reg,matched=matched,regular_coarse=reg0,short=short)
    return vals


def emit(row,vals,ind,kind):
    base=dict(T=row['T'],length=row['length'],R=row['R'],weight=kind,
              transition=4*row['length']*row['R']/np.log(row['R']),
              mc=row[kind],se=row[kind+'_se'])
    return dict(**base,**{k:v[ind] for k,v in vals.items()})


def fixed():
    ref=pd.read_csv(DATA/'transition_mc.csv')
    fine=ref[ref.level==2]
    assert len(fine)==36 and not fine.isna().any().any()
    assert fine.groupby(['length','R']).ngroups==36
    pairs=pd.read_csv(DATA/'clock_pairs.csv')
    pairs=pairs[pairs.legendre==pairs.legendre.max()]
    results=[]
    for row in fine.to_dict('records'):
        ell,R,T=row['length'],row['R'],row['T']
        C=first(T)/ell
        p=pairs[np.isclose(pairs.length,ell)].set_index("weight").loc[["energy","number"]]
        B=p.B.to_numpy()
        Breg=p.B_regular.to_numpy()
        vals=values(ell,R,T,C,B,Breg)
        for i,key in enumerate(['K','P']):
            item=emit(row,vals,i,key)
            item.update(C=C[i],B=B[i],B_regular=Breg[i])
            results.append(item)
    table=pd.DataFrame(results)
    table.to_csv(DATA/'transition_predictions.csv',index=False)
    return table


@lru_cache(None)
def short_data(T,n=180):
    # Linear u over [0,T]. A formula for 8*l^2*B, including the O(l) term.
    x,w=roots_legendre(n)
    h=(x+1)*T/2
    weight=w*T/2
    alpha=(1-D)/T
    y=D+alpha*(T-h[:,None])*(x+1)/2
    z=(1-D/y)*(1-D/(y+alpha*h[:,None]))
    W=np.column_stack(((z*(y-D))@w,z@w))*(T-h[:,None])/2
    u=1-alpha*h
    a=1-D/u
    amp=weight@(np.column_stack((u-D,np.ones(n)))*a[:,None]**2)
    L=weight@(np.column_stack((-alpha*(1-D**2/u**2),-alpha*D/u**2))*a[:,None])
    j=np.arange(0,math.ceil(8/np.sqrt(h.min()))+1,2)
    H=np.exp(-np.outer(h,j*(j+1)))@(2*j+1)
    F=amp*(np.euler_gamma+np.log(T))+weight@(2*W*H[:,None]-amp/h[:,None])
    return amp,F,L


def short_B(T,ell):
    amp,F,L=short_data(T)
    return (-amp*np.log(ell)+F-ell*(L/2+amp/3))/(8*ell**2)


def extra():
    # Archived independent trajectory at a different T and the scaling
    # ell=lambda*log(R)/(4R). Do not use fitted coefficients.
    ref=pd.read_csv(DATA/'transition8.csv')
    fresh=pd.read_csv(DATA/'transition12.csv')
    ref=pd.concat([ref[ref.R!=10000],fresh],ignore_index=True)
    rows=[]
    for row in ref.to_dict('records'):
        ell,R=row['length'],row['R']
        T=row['T']=.25
        B=short_B(T,ell)
        C=first(T)/ell
        vals=values(ell,R,T,C,B)
        for i,key in enumerate(['K','P']):
            item=emit(row,vals,i,key)
            item.update(C=C[i],B_short=B[i])
            rows.append(item)
    df=pd.DataFrame(rows)
    df.to_csv(DATA/'transition_large.csv',index=False)
    return df

def holdout():
    # Archived actual flight at longer lengths, not used in the short-cell grid.
    records=[]
    for row in pd.read_csv(DATA/'second_compare.csv').itertuples():
        ell,R=row.length,row.R
        C=first(.5)[0]/ell
        k=regular(ell,R)[0]
        kc=regular(ell,R,fine=False)[0]
        h=ell*np.arange(1,math.ceil(.5/ell))
        j=np.arange(0,48,2)
        H=np.exp(-np.outer(h,j*(j+1)))@(2*j+1)
        from scipy.integrate import quad
        br=sum(v*quad(lambda t:(.99-1.98*t)*(1-.01/(1-1.98*t))*
                      (1-.01/(1-1.98*(t-y))),y,.5,epsabs=1.e-14)[0]
               for v,y in zip(H,h))/(4*ell)
        records.append(dict(length=ell,R=R,mc=row.K,se=row.K_se,B=row.B,B_regular=br,
                         raw=row.K_second,regular=k,regular_coarse=kc,
                         matched=1/(1/k+(row.B-br)/C**2)))
    other=pd.DataFrame(records)
    other.to_csv(DATA/'transition_long.csv',index=False)
    return other


def error_scan(a,methods):
    results=[]
    for name,sub in [('all',a),('transition',a[(a.transition>=.25-1e-9)&(a.transition<=4+1e-9)])]:
        for key,rows in sub.groupby('weight'):
            for m in methods:
                e=abs(rows[m]/rows.mc-1)*100
                results.append(dict(T=rows["T"].iloc[0],region=name,weight=key,method=m,
                          count=len(rows),negative=int((rows[m]<0).sum()),
                          mean_abs_pct=e.mean(),median_abs_pct=e.median(),max_abs_pct=e.max()))
    return pd.DataFrame(results)


if __name__=='__main__':
    table=fixed()
    other=extra()
    common=['leading','local','hazard','free','raw','pade']
    result=pd.concat([error_scan(table,common+['regular','short','matched']),error_scan(other,common)])
    result.to_csv(DATA/'transition_errors.csv',index=False)
    print(result[(result.region=='transition')&(result.weight=='K')].to_string(index=False))
    print('absolute change under quadrature refinement',abs(table.regular-table.regular_coarse).max())
    long=holdout()
    print('long: maximum absolute change',abs(long.regular-long.regular_coarse).max())
