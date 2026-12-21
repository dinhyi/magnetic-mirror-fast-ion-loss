"""Joint DT calculation with Maxwellian drag, speed diffusion, angular diffusion
and actual end crossings. Uses the same dimensionless time in all four cases.
See data/flight/JOINT.md. No rejection or clipping of negative energy changes.
"""
import argparse
import csv
import math
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import perf_counter
import sys
import numpy as np
from numba import njit
from scipy.integrate import simpson

CODE = Path(__file__).resolve().parent
sys.path.insert(0,str(CODE/"checks"))
from mirror_referee_speed import collision_rates
from mirror_p0_angle import coefficients, time_grid, integrate
from mirror_ratio_check import scattering_per_log_speed

OUT = CODE.parent/"data"/"flight"
V0 = 1.299e7
MASS = np.array([3.34e-24,5e-24,9.11e-28])
WEIGHT = np.array([.485,.485,1.03])*np.array([24.686,24.934,20.355])/MASS
TAU = 2114.3 * WEIGHT[:2].sum()/WEIGHT.sum()
D = .01
STOP = .1
XMAX = 1.2
BATCH = 1024
RES = 40000


@lru_cache(None)
def rates(diff, stop=STOP):
    x = np.linspace(stop,XMAX,round(RES*(XMAX-stop))+1)
    b,dr,nu = collision_rates(x,diff)
    # generator in angular time s: drift, diffusion, angular time per metre.
    k = nu/(V0*TAU*x)
    d = b/nu
    dad = np.gradient(d,x,edge_order=2)
    # Axial clock: (d*k)'/k, where h already contains k/|mu|.
    dax = np.gradient(d*k,x,edge_order=2)/k
    assert np.all(dr[x>=STOP-1.e-12]<0) and np.all(b>=0) and np.all(k>0)
    return np.column_stack([dr/nu,d,k,dad,dax])


@lru_cache(None)
def starts(ratio,diff,n):
    if diff:
        with np.load(OUT/"hit_flux"/f"hit_flux_R{ratio:g}_n{n}_D1.npz") as z:
            x, mass, p = z['x_hit'],z['masses'],float(z['prompt'].item())
        assert abs(p-(1-np.sqrt(1-.99/ratio)))<1e-12
    else:
        # Solve pure slowing down on the moving cone using the SAME drag and nu.
        steps,stages,_ = time_grid(n)
        width,motion,ang = coefficients(STOP,ratio,stages)
        xs = STOP+(1-STOP)*np.cos(np.pi*stages/2)**2
        _,dr,nu = collision_rates(xs,0)
        ang *= (-xs*nu/dr)/scattering_per_log_speed(xs)
        u = np.linspace(0.,1.,n//2+1)
        face = u*(1.99-.99*u)
        face[-1]=1.
        p = 1-np.sqrt(1-.99/ratio)
        initial = np.diff(np.sin(np.arcsin(1-p)*face))
        mass,surv,mini = integrate(initial,face,steps,width,motion,ang,1)
        assert mini>-1e-9 and abs(surv+mass.sum()+p-1)<1e-7
        x = STOP+(1-STOP)*np.cos(np.pi*(stages[:,1]-.5*steps)/2)**2
    assert mass.min()>-1e-11 and x.min()>=STOP-1e-10 and x.max()<=XMAX+1.e-12
    mass=np.maximum(0.,mass)
    cdf=p+np.cumsum(mass)
    return x,cdf,p,cdf[-1],(x*x-D)@mass+p*(1-D)


@njit(inline="always")
def turn(mu,h):
    a,b = np.random.normal(),np.random.normal()
    r = math.sqrt(a*a+b*b+1.e-100)
    angle = math.sqrt(2*h*(1-h/3))*r
    v = mu*math.cos(angle)+math.sqrt(max(0.,(1-mu)*(1+mu)))*math.sin(angle)*a/r
    return min(1.,max(-1.,v))


@njit(inline="always")
def lookup(table,x,axial,stop):
    pos = min(max(0.,(x-stop)*RES),len(table)-1.0000000001)
    i = int(pos)
    w = pos-i
    j = 4 if axial else 3
    return ((1-w)*table[i,0]+w*table[i+1,0],
            (1-w)*table[i,1]+w*table[i+1,1],
            (1-w)*table[i,2]+w*table[i+1,2],
            (1-w)*table[i,j]+w*table[i+1,j])


@njit(inline="always")
def speed(x,h,dr,d,dd,bridge,stop):
    y = x+h*dr
    if d>0:
        z = np.random.normal()
        y += math.sqrt(2*d*h)*z+.5*dd*h*(z*z-1)
        if y>XMAX:
            y = 2*XMAX-y
        if bridge and y>stop:
            b = (x-stop)*(y-stop)/(d*h)
            if b<35 and np.random.random()<math.exp(-b):
                return 0.
    return y


@njit(inline="always")
def drain(x,h,dr,d,dd,y,stop):
    # Minus the expected change of x^2 on a Milstein step. The h^2 term
    # removes the weak time-step bias of left integration of the generator.
    # Terminate the deterministic last step at the barrier; use a half
    # step on a detected stochastic crossing (a remaining cutoff error).
    if y<=stop:
        h=(x-stop)/(-dr) if d==0. else h/2
    return -h*(2*(x*dr+d)+h*(dr*dr+.5*dd*dd))


@njit(nogil=True)
def propagate(x,mu,phase,ell,ratio,table,level,bridge,stop=STOP):
    # s time off the caps; axial distance serves as time close to either cap.
    # A speed-dependent upper opening guards skips against stochastic re-entry.
    safety = 5.5+0.25*level
    inv = 1/math.sqrt(ratio)
    divisor = math.sqrt(level/2.)
    spent=0.
    for step in range(2000000):
        dr,d,k,dd = lookup(table,x,False,stop)
        m = abs(mu)
        perp = math.sqrt(max(0.,(1.-m)*(1.+m)))
        cap = min(.0015,.006*x/max(abs(dr),1.e-15),.0005*x*x/max(1.e-20,d))/divisor
        per = k*ell/max(m,1.e-12)
        gap = perp-inv
        h = min(cap,max(0.,gap)**2/(2*safety**2))
        if m<.5 or h>per:
            # Safe even at the widest cone.
            pass
        else:
            # For small x, use a local speed envelope. Tail sensitivity is
            # checked by increasing safety and reducing all steps, not certified.
            h = min(cap,max(0.,perp-inv*math.sqrt(max(0.,1-D/x**2)))**2/(2*safety**2))
            if d>0 and h>per:
                hi = min(XMAX,x+safety*math.sqrt(2*d*h)*1.25)
                h = min(h,max(0.,perp-inv*math.sqrt(max(0.,1-D/hi**2)))**2/(2*safety**2))
        if x<STOP and d>0:
            # Below the barrier no opening is possible before x returns to STOP.
            # Reserve half the distance for drift and the rest for diffusion.
            slow_gap=STOP-x
            safe_x=min(cap,.5*slow_gap/max(abs(dr),1.e-15),
                       slow_gap**2/(8*d*safety**2))
            h=max(h,safe_x)
        if m<.5 or h>per:
            # Simpson quadrature for phase, speed/angle sampled at midpoint.
            xh=speed(x,h/2,dr,d,dd,bridge,stop)
            spent+=drain(x,h/2,dr,d,dd,xh,stop)
            if xh<=stop:
                break
            mh=turn(mu,h/2)
            drh,dh,kh,ddh=lookup(table,xh,False,stop)
            y=speed(xh,h/2,drh,dh,ddh,bridge,stop)
            spent+=drain(xh,h/2,drh,dh,ddh,y,stop)
            if y<=stop:
                break
            new=turn(mh,h/2)
            ky=lookup(table,y,False,stop)[2]
            phase += h*(mu/k+4*mh/kh+new/ky)/(6*ell)
            phase -= math.floor(phase)
        else:
            face = 1-phase if mu>0 else phase
            if face<=0.:
                face=1.
            f=min(face,1./level,cap/per)
            h=per*f
            ddx=lookup(table,x,True,stop)[3]
            y=speed(x,h,dr,d,ddx,bridge,stop)
            spent+=drain(x,h,dr,d,ddx,y,stop)
            if y<=stop:
                break
            new=turn(mu,h)
            if new*mu<=0. or abs(new)<.1:
                raise ValueError("invalid axial step")
            if f==face:
                phase=0.
                par=(y*y-D)-ratio*y*y*(1-new)*(1+new)
                if par>0.:
                    return 1.,y*y-D,par,spent
            else:
                phase+=math.copysign(f,mu)
                phase-=math.floor(phase)
        x,mu=y,new
    else:
        raise ValueError("step budget")
    return 0.,0.,0.,spent


@njit(nogil=True)
def batch(seed,ratio,ell,table,xs,cdf,prompt,level,bridge,direct):
    np.random.seed(seed)
    sums=np.zeros(6)
    for i in range(BATCH):
        r=(i+np.random.random())/BATCH
        mass=r*cdf[-1]
        if direct:
            x=1.
            mu=1-r
        elif mass<prompt:
            x=1.
            mu=1-mass
        else:
            x=xs[np.searchsorted(cdf,mass)]
            mu=math.sqrt(1.-(1.-D/x**2)/ratio)
        p,k,par,spent=propagate(x,mu,np.random.random(),ell,ratio,table,level,bridge)
        sums[0]+=p if direct else p-1
        sums[1]+=k if direct else k-(x*x-D)
        sums[2]+=par
        sums[5]+=spent
        sums[3]+=1. if k>x*x-D else 0.
        sums[4]+=max(0.,k-(x*x-D))
    return sums*(1. if direct else cdf[-1])/BATCH


def measure(pool,ratio,diff,n,level,groups,seed,direct=False,ell=10.,bridge=True):
    if ratio<5 or level<1 or groups<2 or ell<=0:
        raise ValueError("R>=5, positive length, level>=1, groups>=2")
    t=perf_counter()
    xs,cdf,p,p0,k0=starts(ratio,diff,n)
    table=rates(diff)
    def run(i):
        return batch(seed+i,float(ratio),float(ell),table,xs,cdf,p,level,bridge,direct)
    draws=np.array(list(pool.map(run,range(groups))))
    row=dict(R=ratio,diffusion=diff,method="birth" if direct else "restart",
             length_m=ell,grid=n,level=level,bridge=int(bridge),seed=seed,groups=groups,
             paths=groups*BATCH,tau_all=TAU,P_instant=p0,K_instant=k0)
    def record(name,x):
        row[name]=x.mean()
        row[name+'_se']=x.std(ddof=1)/math.sqrt(groups)
    P=draws[:,0]+(0 if direct else p0)
    K=draws[:,1]+(0 if direct else k0)
    record('P',P)
    record('K',K)
    record('K_parallel',draws[:,2])
    record('upward_fraction',draws[:,3])
    record('positive_part',draws[:,4])
    # Integrate minus the backward generator of x^2-d up to the stopping time.
    balance=(1-D if direct else k0)-draws[:,5]
    record('K_balance',balance)
    record('balance_check',K-balance)
    print(ratio,diff,n,level,groups,row['method'],
          '%.7f -> %.7f +- %.7f, P=%.6f, balance diff %.3g +- %.2g (%.1fs)'%
          (k0,row['K'],row['K_se'],row['P'],row['balance_check'],row['balance_check_se'],
           perf_counter()-t),flush=True)
    return row


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=10)
    parser.add_argument('--seed',type=int,default=763022)
    parser.add_argument('--output',default="joint.csv")
    parser.add_argument('runs',nargs='+',help='R,diffusion,grid,level,groups[,direct,length_m,bridge]')
    args=parser.parse_args()
    t=rates(0)
    x=np.linspace(STOP,XMAX,len(t))[:int(.9*RES)+1]
    _,dr,nu=collision_rates(x,0)
    duration=TAU*simpson(-1/dr,x=x)
    scattering=simpson(-nu/dr,x=x)
    assert abs(duration-.52658816)<1.e-7 and abs(scattering-.41407443)<1.e-7
    print('Units and clock:',TAU,duration,scattering,flush=True)
    cols = None
    with ThreadPoolExecutor(args.workers) as pool:
        for j,spec in enumerate(args.runs):
            spec=spec.split(',')
            ratio=float(spec[0])
            diff,n,level,groups=map(int,spec[1:5])
            direct=bool(int(spec[5])) if len(spec)>5 else False
            ell=float(spec[6]) if len(spec)>6 else 10.
            bridge=bool(int(spec[7])) if len(spec)>7 else True
            row=measure(pool,ratio,diff,n,level,groups,args.seed+100000*j,direct,ell,bridge)
            with (OUT/args.output).open('w' if cols is None else 'a',encoding='utf8',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=list(row))
                if cols is None:
                    cols=list(row)
                    writer.writeheader()
                writer.writerow(row)


if __name__=='__main__':
    main()
