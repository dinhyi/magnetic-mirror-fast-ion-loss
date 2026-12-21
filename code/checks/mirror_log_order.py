"""Weak next term and delta(q) coefficient on the linear slowing track.
The large-log tests are equation tests only. Compare to true flight separately.
"""
import numpy as np
import pandas as pd
from scipy.special import roots_legendre
from mirror_dt_smooth import solve, OUT, coeff, two_h


def constants(c,n):
    z,b=roots_legendre(n)
    y=(1+z)*.5
    t=.5*y**2
    dt=.5*y*b
    h=t[:,None]*y
    a,w,_=coeff(t,False)
    g=2*a/(4*c+a)
    old=coeff(t[:,None]-h,False)[0]
    g_old=2*old/(4*c+old)
    B=g*(np.euler_gamma+np.log(t))+t*((two_h(h)*g_old-g[:,None]/h)@(b/2))
    factor=a/(4*c+a)
    A=np.column_stack([g, factor*g, factor*(np.log(c)*g-B),
                        (np.pi**2/6)*factor*g*a/(4*c)])
    return dict(K=(w*dt)@A,P=dt@A)


def sweep():
    rows=[]
    for c in (.25,1.):
        target=constants(c,512)
        check=constants(c,256)
        for key in target:
            assert np.max(abs(target[key]-check[key])) < 3.e-8
        for L in (12.,24.,48.,96.,192.,384.,576.):
            R=np.exp(L)
            ell=c*L/R
            for n in (900,1800):
                on=solve(R,n,True,2.5,ell,True)
                off=solve(R,n,False,2.5,ell,True)
                for key in target:
                    A,B,C,D=target[key]
                    z=on[key]
                    coeff2=L*L*(z-A/L)-np.log(L)*B
                    coeff3=L**3*(z-off[key])
                    rows.append(dict(c=c,L=L,length=ell,nodes=n,weight=key,
                                leading=A/L,second=(A*L+B*np.log(L)+C)/L**2,
                                full=z,off=off[key],A=A,B=B,C=C,D=D,
                                measured_C=coeff2,measured_D=coeff3,
                                delta_ratio=coeff3/D))
    a=pd.DataFrame(rows)
    a.to_csv(OUT/'log_order.csv',index=False)
    p=a.query('nodes==1800 and weight=="K"')
    print(p[['c','L','C','measured_C','D','measured_D','delta_ratio']].round(8).to_string(index=False))
    for k in ('measured_C','measured_D','full'):
        print("grid",k,np.abs(a.query('nodes==1800')[k].to_numpy()-a.query('nodes==900')[k].to_numpy()).max())


def moderate():
    data=pd.read_csv(OUT/'transition_mc.csv').query("level==2")
    rows=[]
    for r in data.itertuples():
        v=4*r.R*r.length/np.log(r.R)
        if not .25 <= v <= 4: continue
        for n in (480,960):
            model=solve(r.R,n,True,2.,r.length,True)
            for key in ('K','P'):
                m,se=getattr(r,key),getattr(r,key+'_se')
                rows.append(dict(R=r.R,length=r.length,ratio=v,weight=key,nodes=n,mc=m,se=se,
                                 full=model[key],rel_pct=100*(model[key]/m-1)))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'linear_memory.csv',index=False)
    print(df.query('nodes==960').groupby('weight').rel_pct.apply(lambda v: abs(v).mean()))


if __name__=="__main__":
    sweep()
    moderate()
