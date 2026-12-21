"""Rational certificate for the 3% example. Python standard library only.

All accept/reject decisions are on integers or fractions; decimal values
are printed for ease of reading only. Never mark a rounded float as a bound.
"""
import csv
from fractions import Fraction as Q
from pathlib import Path

DATA=Path(__file__).resolve().parents[2]/'data'/'p1'
SCALE=10**18

def n(x):
    return Q(14014,100)+Q(16369,1000)*x-Q(1,2)/x**2

def den(x):
    return 2*x*(Q(23333,100)+Q(38195,10)*x**3)

def upper_log(x):
    # exp(y) >= Taylor polynomial for y>=0. A strict comparison gives log(x)<y.
    lo,hi=0,1000
    while hi-lo>1:
        m=(lo+hi)//2
        p=Q(1)
        for k in range(26,0,-1):
            p=1+p*Q(m,100*k)
        if p>x:
            hi=m
        else:
            lo=m
    assert hi<1000
    return Q(hi,100)

def tail(s,order):
    """Truncation of 1-exp(-s). Odd order is upper, even lower for s>=0."""
    value=Q(1)
    for i in range(order,1,-1):
        value=1-value*s/i
    return s*value

def verify(cells):
    assert cells%90==0
    # H(b_s)=log(R/a); on [j/100,(j+1)/100] bound it by its left value.
    envelopes={}
    for j in range(11,100):
        a=1-Q(100,j*j)
        envelopes[j]=(1-a/64,upper_log(32/a))
    slo=shi=0
    kmin=kmax=upper_mean=lower32=Q(0)
    for i in range(cells-1,-1,-1):
        x=Q(cells+9*i,10*cells)
        y=x+Q(9,10*cells)
        assert 0<n(x)<n(y) and 0<den(x)<den(y)
        prev=Q(slo,SCALE)
        slo+=int((y-x)*n(x)*SCALE/den(y))
        shi+=int((y-x)*n(y)*SCALE/den(x))+1
        end=Q(shi,SCALE)
        du=y*y-x*x
        # Monotonicity in s is applied before replacing the exponential.
        kmin+=du*tail(prev,6)
        kmax+=du*tail(end,7)
        upper_mean+=du*end
        j=int(x*100)
        if j>=11:
            b,H=envelopes[j]
            z=2*prev/H
            lower32+=du*(1-b*(1-z+z*z/2))
    assert Q(shi,SCALE)<Q(38,100)
    assert kmin>Q(31,1000) and kmax<Q(32,1000)
    if cells==36000:
        assert kmin>Q(3151,100000) and kmax<Q(3153,100000)
    assert lower32>Q(31,1000)
    right=2*upper_mean/Q(99,100)
    assert right<Q(68,1000)
    # R=450. If K>=.03, mean slow loss p >= .03/.99 - (1-b0).
    b_lower=Q(9988,10000)
    h=Q(99,100)/450
    p=Q(29,1000)
    assert b_lower**2<1-h
    assert Q(3,99)-(1-b_lower)>p
    assert (2*b_lower-p)/h>890
    # log(1+890p) > 3.25, by the atanh power series with a positive tail.
    y=1+890*p
    v=(y-1)/(y+1)
    log_lower=2*sum(v**(2*j+1)/(2*j+1) for j in range(48))
    assert log_lower>Q(13,4)
    left=(p+Q(1,890))*Q(13,4)-p
    assert left>Q(689,10000)>right
    return dict(cells=cells,clock_low=float(Q(slo,SCALE)),clock_high=float(Q(shi,SCALE)),
                K_limit_lower=float(kmin),K_limit_upper=float(kmax),
                K_sphere_R32_lower=float(lower32),Jensen_right_upper=float(right),
                required_left_lower=float(left))

if __name__=='__main__':
    rows=[verify(c) for c in (9000,36000)]
    DATA.mkdir(parents=True,exist_ok=True)
    with (DATA/'inverse_certificate.csv').open('w',encoding='utf8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)
    print(rows)
