"""Follow the same birth directions under both mirror ratios; invert example targets."""
import csv
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from mirror_p0_scan import DATA, coordinates, paths, summarize, MODELS, save
from mirror_p0_angle import time_grid, coefficients, integrate


def separate(xa, r, end, n, m):
    """Per birth. New cohort was promptly lost for r, survives birth for end."""
    h, stages, indices = time_grid(n)
    width,motion,diffusion = coefficients(xa,end,stages)
    b = np.sqrt(1-(1-xa**2)/r)
    new_b = np.sqrt(1-(1-xa**2)/end)
    z = np.linspace(0,1,m+1)
    faces = z*(1.99-0.99*z)
    faces[-1]=1.
    mu = np.sin(np.arcsin(new_b)*faces)
    # Partial cells at the interface are integrated, not snapped to faces.
    mass = np.diff(np.maximum(mu-b,0))
    loss,remaining,minimum = integrate(mass,faces,h,width,motion,diffusion,True)
    if abs(loss.sum()+remaining-(new_b-b))>2e-8 or minimum < -1e-9 or loss.min() < -1e-10:
        raise ArithmeticError((xa,r,end,n,remaining,minimum,loss.min()))
    u,_=coordinates(xa,n)
    survival = new_b-b-np.r_[0.,np.cumsum(loss)[indices-1]]
    D = -0.5*(survival[1:]+survival[:-1])@np.diff(u)
    return survival[-1], D


def decompose(row):
    xa,r,end = (float(row[k]) for k in ('xa','R_from','R_to'))
    total_S, total_D = (float(row[k]) for k in ('S_end_increase','drag_increase'))
    new_S,new_D = separate(xa,r,end,2048,800)
    err_S,err_D = np.abs(np.array(separate(xa,r,end,1024,400))-[new_S,new_D])
    if not (0<new_S<total_S and 0<new_D<total_D):
        raise ArithmeticError((xa,r,end,new_S,total_S,new_D,total_D))
    return dict(xa=xa,R_from=r,R_to=end,additional_initial=float(row['prompt_decrease']),
                retained_gain=total_S,retained_new=new_S,retained_old_gain=total_S-new_S,
                drag_gain=total_D,drag_new=new_D,drag_old_gain=total_D-new_D,
                grid_change_new_S=err_S,grid_change_new_D=err_D)


@lru_cache(None)
def metrics(r,n):
    return summarize(.1,r,paths(.1,r,n,n*25//64))[0]


def threshold(args):
    model,key,target,n=args
    def f(r):
        return metrics(r,n)[MODELS.index(model)][key]-target
    r = brentq(f,2,120,xtol=1e-6)
    return dict(xa=.1,model=model,n=n,metric=key,target=target,R=r,
                achieved=target+f(r),left=f(r-.01)+target,right=f(r+.01)+target)


if __name__=='__main__':
    with (DATA/'gains.csv').open() as inp:
        rows = [r for r in csv.DictReader(inp) if r['model']=='sphere']
    decompose(rows[0])
    with ThreadPoolExecutor(9) as pool:
        cases=[('sphere','P_all',.25,n) for n in (1024,2048)]
        cases.extend((model,'terminal_kinetic',target,n)
                     for n in (1024,2048) for target in (.10,.08,.06,.05)
                     for model in ('sphere','flat','DE_monotone'))
        results=list(pool.map(threshold,cases))
        save('targets',results)
        print(len(results),'target checks',flush=True)
        partitions=list(pool.map(decompose,rows))
        save('cohorts',partitions)
        print(len(partitions),max(x['grid_change_new_D'] for x in partitions))
