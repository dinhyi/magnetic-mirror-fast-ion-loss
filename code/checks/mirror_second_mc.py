"""Independent reverse-flight validation of the second term for T=.5, kappa=1.

An eligible crossing at t with z=R*(1-mu^2) has free intensity dt dz/(2Rl).
Draw z uniformly on [0, 1-d], then follow the unabsorbed trajectory backwards.
Since kappa is constant, integrate over the unknown time t exactly. A previous
crossing at reverse age h, with coordinate z', is eligible for
    h < t < min(H(z), h+H(z')),  H=the inverse of zeta=1-d/u.
Adding w(t)dt over these intervals gives the pair term, using their union the
actual loss deficit. Starting with positive pitch sign in the reverse frame
is sufficient by symmetry. No angular first-passage or spectral solver used.

deficit = R^2*(C/R-K), pair = R^2 times the expected weight of all ordered
chronological pairs, overlap = pair-deficit. P_ prefix means w=1. same_sign,
opposite_sign, same_section decompose pair by the two pitch directions or by
return to the original plane. Standard errors use independent batches.

Ordinary sampling uses a common free trajectory for the three lengths. With
--tilt > 0 only the longest length is measured. There the only possible
second plane is the starting plane. To sample these rare reversals, shift
the first standard Gaussian by -q until mu drops below -0.90. The associated
normal density ratio is exp(q*r1-q^2/2) for the pre-shift draw r1. Every
crossing contribution is weighted at its own stopping time. This corrects
the proposal on the discretized path, not the time discretization error.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import math
from pathlib import Path
from time import perf_counter

import numpy as np
from numba import njit
from scipy.integrate import quad

OUT = Path(__file__).resolve().parents[2] / "data" / "flight"
T = .5
D = .01
MAX_Z = 1-D
LENGTHS = (.1,.25,.6)
BATCH = 2048


@njit(inline="always")
def inverse_zeta(z):
    return T*(1-D/(1-z))/MAX_Z


@njit(inline="always")
def rotate(mu, h, drift):
    # Correct the tangent Gaussian variance by 1-h/3. In particular,
    # E(mu_new|mu)/mu = 1-2h+2h^2+O(h^3), matching exp(-2h).
    r1 = np.random.normal()
    r2 = np.random.normal()
    q = drift*math.sqrt(.5*h)
    log_weight = q*(r1-.5*q)
    r1 -= q
    r = math.sqrt(r1*r1+r2*r2+1.e-90)
    angle = math.sqrt(2*h*(1-h/3))*r
    new = mu*math.cos(angle) + math.sqrt(max(0.,1-mu*mu))*math.sin(angle)*r1/r
    return max(-1.,min(1.,new)), log_weight


@njit(inline="always")
def record(row, right, i, age, end, mu, n, weight):
    left = max(right[i],age)
    pair = MAX_Z*(end-age)*(1-(end+age)/(2*T))*weight
    one = 0.
    if end > left:
        one = MAX_Z*(end-left)*(1-(end+left)/(2*T))*weight
        right[i] = end
    row[i,0] += one
    row[i,1] += pair
    row[i,2] += pair-one
    if mu > 0:
        row[i,3] += pair
    else:
        row[i,4] += pair
    if n == 0:
        row[i,5] += pair
    row[i,6] += weight*max(0.,end-left)
    row[i,7] += weight*(end-age)
    row[i,8] += 1


@njit(nogil=True)
def group(seed, R, dt, tilt):
    np.random.seed(seed)
    raw = np.zeros((3,9))
    rights = np.zeros(3)
    for idx in range(BATCH):
        z = MAX_Z*(idx+np.random.random())/BATCH
        limit = inverse_zeta(z)
        mu = math.sqrt(1-z/R)
        # x in units of .05. Integers divisible by 2 or 5 are faces.
        x = age = log_weight = 0.
        drift = tilt
        rights[:] = 0.
        while age < limit:
            advance = False
            h = min(dt,limit-age)
            if abs(mu) > .48:
                # Distance in scatter time is a lower bound for arrival
                # since |mu|<=1. The final axial step starts at most dt/100
                # from the face. A reversal inside a time step could only
                # produce an eligible crossing after a large angular jump.
                if mu>0:
                    n = math.floor(x)+1
                    if n%2 and n%5:
                        n += 1
                else:
                    n = math.ceil(x)-1
                    if n%2 and n%5:
                        n -= 1
                distance = abs(x-n)/20
                if distance < dt*.01:
                    h = distance/abs(mu)
                    if age+h >= limit:
                        break
                    advance = True
                else:
                    h = min(h,distance)
            if h >= limit-age:
                break
            new,lw = rotate(mu,h,drift)
            log_weight += lw
            age += h
            if new<-.90:
                drift = 0.
            if not advance:
                x += 10*h*(mu+new)
            else:
                x = float(n)
                zp = R*(1-new)*(1+new)
                if zp < MAX_Z:
                    end = min(limit,age+inverse_zeta(zp))
                    wt = math.exp(log_weight)
                    if n%2==0 and tilt==0:
                        record(raw,rights,0,age,end,new,n,wt)
                    if n%5==0 and tilt==0:
                        record(raw,rights,1,age,end,new,n,wt)
                    if n==0:
                        record(raw,rights,2,age,end,new,n,wt)
            mu = new
    return raw


def run(pool,R,dt,tilt,seed,batches):
    def one(i):
        return group(seed+i,float(R),float(dt),float(tilt))
    draws = np.array(list(pool.map(one,range(batches))))
    assert np.all(np.isfinite(draws))
    assert np.min(draws)>=-1.e-13
    if not tilt:
        # Every path has the same eligible x=0 plane returns in unfolded
        # position for all lengths. No length-specific factor applied yet.
        assert np.array_equal(draws[:,0,5],draws[:,1,5])
        assert np.array_equal(draws[:,0,5],draws[:,2,1])
    for i,ell in enumerate(LENGTHS):
        if tilt>0 and i<2:
            continue
        n_crossings = int(draws[:,i,8].sum())
        obs = draws[:,i,:8]*(MAX_Z*R/(2*ell*BATCH))
        assert np.allclose(obs[:,0]+obs[:,2],obs[:,1])
        assert np.allclose(obs[:,3]+obs[:,4],obs[:,1])
        def a(s):
            return (1-D/(1-MAX_Z*s/T))/(2*ell)
        C = quad(lambda t:a(t)*MAX_Z*(1-t/T),0.,T)[0]
        P1 = quad(a,0.,T)[0]
        row = dict(R=R,length=ell,T=T,d=D,kappa=1,dt=dt,tilt=tilt,seed=seed,
                   paths=BATCH*batches,batches=batches,eligible_prior_samples=n_crossings,
                   C=C,P1=P1)
        for j,name in enumerate(('deficit','pair','overlap','same_sign','opposite_sign',
                                 'same_section','P_deficit','P_pair')):
            row[name] = obs[:,j].mean()
            row[name+'_se'] = obs[:,j].std(ddof=1)/math.sqrt(batches)
        row['K'] = C/R-row['deficit']/R**2
        row['K_se'] = row['deficit_se']/R**2
        row['P'] = P1/R-row['P_deficit']/R**2
        row['P_se'] = row['P_deficit_se']/R**2
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed',type=int,default=23881)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--batches',type=int,default=256)
    parser.add_argument('--ratios',type=int,nargs='+',default=[16,32,64,128,256,512])
    parser.add_argument('--dt',type=float,default=.005)
    parser.add_argument('--tilt',type=float,default=0.)
    parser.add_argument('--output',default='second_mc.csv')
    config = parser.parse_args()
    assert 0<config.dt<=.01 and min(config.ratios)>=16 and config.batches>1
    assert config.tilt>=0 and 0<config.workers<=8 and config.batches<1000000
    assert config.output.startswith('second_mc') and Path(config.output).name==config.output
    start = perf_counter()
    group(1,16.,config.dt,float(config.tilt))
    OUT.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(config.workers) as pool, (OUT/config.output).open('w',newline='',encoding='utf8') as f:
        writer = None
        for j,R in enumerate(config.ratios):
            for row in run(pool,R,config.dt,config.tilt,config.seed+1000000*j,config.batches):
                if writer is None:
                    writer = csv.DictWriter(f,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                print(R,row['length'],*(round(row[x],8) for x in
                      ('deficit','deficit_se','pair','pair_se','opposite_sign','overlap')),
                      row['eligible_prior_samples'],round(perf_counter()-start,1),flush=True)


if __name__=='__main__':
    main()
