"""Independent calculations for attainable end-energy fractions and inverse ratios."""
import csv
import sys
from functools import lru_cache
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import roots_legendre

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'code'))
from mirror_ratio_check import scattering_per_log_speed
from mirror_p0_angle import time_grid,coefficients,integrate
from mirror_p0_de import de_survival
from mirror_p1_fast import prepare

DATA=ROOT/'data'/'p1'

def save(label,rows):
    DATA.mkdir(exist_ok=True,parents=True)
    with (DATA/('inverse_'+label+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def clock(xa,n):
    x=np.linspace(1.,xa,n+1)
    s=cumulative_simpson(scattering_per_log_speed(x)/x,x=-x,initial=0.)
    interp=PchipInterpolator(-x,s)
    invert=PchipInterpolator(s,x)
    return s[-1],interp,invert

def asymptotics(xa,order):
    """Gauss integration over speed and sqrt(s-t), using the modular odd heat sum."""
    T,forward,back=clock(xa,order*128)
    nodes,weights=roots_legendre(order)
    r=(nodes+1)/2
    wt=weights/2
    x=xa+(1-xa)*np.cos(np.pi*r/2)**2
    du=wt*np.pi*(1-xa)*x*np.sin(np.pi*r)
    s=forward(-x)
    root=np.sqrt(1-(xa/x)**2)
    # h=s-t. Distribution of h is resolved quadratically at the heat singularity.
    h=s[:,None]*r[None,:]**2
    dh=2*s[:,None]*r[None,:]*wt[None,:]
    t=s[:,None]-h
    earlier=np.sqrt(np.maximum(0.,1.-(xa/back(t))**2))
    heat=np.sqrt(np.pi)/(4*np.sqrt(h))
    images=sum((-1)**k*np.exp(-np.pi**2*k*k/(4*h)) for k in range(1,5))
    heat*=1+2*images
    flat=4/np.pi*np.sum(dh*np.exp(-t)*heat*earlier,axis=1)
    de=4/np.pi*np.sum(dh*(np.exp(-s[:,None])*earlier+
                         np.exp(-t)*(heat-np.exp(-h))*root[:,None]),axis=1)
    assert np.min(flat-de)>-1.e-11
    return dict(xa=xa,order=order,T=T,K_limit=du@(-np.expm1(-s)),
                C_flat=du@flat,C_36=du@de,history_gap=du@(flat-de),
                sphere_A=2*(du@s))

def end(xa,R,n,model):
    """Grid K as a direct integral of total escaped mass against -d(E/E0)."""
    x=xa+(1.-xa)*np.cos(np.pi*np.arange(n+1)/(2*n))**2
    du=-np.diff(x*x)
    if model in ('sphere','flat'):
        h,stages,indices=time_grid(n)
        b0=np.sqrt(1-(1-xa**2)/R)
        width,motion,diff=coefficients(xa,R,stages)
        z=np.linspace(0.,1.,n//2+1)
        faces=z*(1.99-.99*z)
        mass=np.diff(np.sin(np.arcsin(b0)*faces))
        loss,remain,minimum=integrate(mass,faces,h,width,motion,diff,model=='sphere')
        if abs(loss.sum()+remain-b0)>1e-7 or minimum< -1e-9 or loss.min() < -1e-11:
            raise ArithmeticError((xa,R,n,minimum,loss.min()))
        S=b0-np.r_[0.,np.cumsum(loss)[indices-1]]
    else:
        S=de_survival(xa,R,n)
        if model=='DE_monotone':
            S=np.minimum.accumulate(S)
    return du@(1.-.5*(S[1:]+S[:-1]))

def root_case(job):
    target,model,n=job
    if model=='sphere':
        interval=(5.,450.)
    else:
        interval=(5.,2.e5)
    f=lambda R:end(.1,R,n,model)-target
    r=brentq(f,*interval,xtol=1.e-7)
    return dict(xa=.1,model=model,n=n,target=target,R=r,K=target+f(r))

def convergence(job):
    coeff,R,model=job
    xa=coeff['xa']
    k1=end(xa,R,2048,model)
    k2=end(xa,R,4096,model)
    k=(4*k2-k1)/3.
    C=coeff["C_flat" if model=='flat' else 'C_36']
    scaled=np.sqrt(R)*(k-coeff['K_limit'])
    return dict(xa=xa,model=model,R=R,K_2048=k1,K_4096=k2,K_extrap=k,
                scaled=scaled,scaled_grid_change=np.sqrt(R)*abs(k2-k1),C=C,
                residual=scaled-C)

def check_sphere():
    """Invert the existing independent large-ratio sphere solutions."""
    with (ROOT/'data'/'mirror_large_ratio.csv').open() as f:
        raw={(r['model'],float(r['xa']),float(r['log_R']),r['kind']):r for r in csv.DictReader(f)}
    result=[]
    for (m,xa,L,key),row in raw.items():
        if m!='DT' or key!='P':
            continue
        e=raw[m,xa,L,'W']
        d=xa*xa
        def value(col):
            return float(e[col])-d*float(row[col])
        prompt=(1-d)*np.exp(-L)/(1+np.sqrt(1-(1-d)*np.exp(-L)))
        A=value('A')
        B=value('B')
        K=value('moving')+(1-d)*prompt
        result.append(dict(xa=xa,log_R=L,A=A,B=B,K=K,B_over_A=B/A,
                           observed=L-A/K,log_R_asymptotic=A/K+B/A,
                           log_error=A/K+B/A-L))
    save('large_R',result)

if __name__=='__main__':
    coeff=[asymptotics(xa,k) for xa in (.1,.16,.3,.6,.9) for k in (96,192,384)]
    save('coefficients',coeff)
    print(coeff[2::3],flush=True)
    check_sphere()
    end(.1,10.,512,'sphere')
    targets=[(target,model,n) for target in (.05,.04,.035,.032,.03)
             for model in ('sphere','flat','DE_monotone') if target>.03153 or model=='sphere'
             for n in (2048,4096)]
    high=[(row,R,m) for row in coeff if row['order']==384 and row['xa'] in (.1,.3)
          for R in (100.,1000.,1e4,1e5,1e6,1e7) for m in ('flat','DE_raw','DE_monotone')]
    with ThreadPoolExecutor(6) as pool:
        roots=list(pool.map(root_case,targets))
        save('roots',roots)
        print([(row['target'],row['model'],row['R']) for row in roots[1::2]],flush=True)
        test=list(pool.map(convergence,high))
        save('approach',test)
    checks=[]
    for n in (4096,8192,16384):
        grid=prepare(.1,n=n)
        for item in roots:
            if item['n']!=4096 or item['model']!='sphere':
                continue
            z=grid.solve(item['R'])
            k=.99*z['prompt']+z['W']-.01*z['P']
            checks.append(dict(R=item['R'],n=n,target=item['target'],K=k,
                               difference=k-item['target'],tail=z['tail_W']))
    save('volterra',checks)
    print('last',checks[-1])
