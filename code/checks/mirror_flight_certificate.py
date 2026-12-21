"""Rational lower bounds for finite-flight DT losses, 35 keV, full length 10 m.

No kinetic grid and no simulation of the flight.  Closed ends reflect
specularly; absorption requires an actual end crossing inside the cone.
The lower bound uses two narrower static cones and a rational upper
majorant of the fixed-cone heat semigroup.  All pass/fail decisions use
integers and Fractions. Only Python's standard library is required.
"""
from bisect import bisect_left
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "data" / "flight" / "certificate.csv"
D = Q(1, 100)
LENGTH = 10
V0 = 12990000           # given initial speed in m/s
TAU = Q("2114.3")       # s
A = Q("5.6")            # extra angular margin A sqrt(h)
FAIL = Q("0.0024")      # upper bound on 8 erfc(A cos(pi/8)/2)
GRID = 18000
TIME = 10**18
ANGLE = 10**8
ROOT = 10**15
RATE = 10**5
SCALE = 10**36
TAIL = 10**17


def ceil_ratio(n, d):
    return -(-n // d)


def ceil_fraction(q):
    return ceil_ratio(q.numerator, q.denominator)


def root_floor(q):
    return Q(isqrt(q.numerator * ROOT**2 // q.denominator), ROOT)


def check_escape_margin():
    # Spherical Brownian motion moves no farther in intrinsic distance
    # than the norm of planar Brownian motion with coordinate variance
    # 2s under radial comparison (cot(theta) <= 1/theta).
    # Project into 8 planar directions. Use the reflection principle
    # and erfc(z) <= exp(-z*z)/(sqrt(pi)*z).
    assert Q("1.414")**2 < 2
    cosine = Q("0.9238")
    assert cosine**2 < (2 + Q("1.414")) / 4
    assert Q("1.77")**2 < Q("3.14")
    z = A * cosine / 2
    exp_lo = Q(1)
    for j in range(22, 0, -1):
        exp_lo = 1 + z*z*exp_lo/j
    assert 8/(exp_lo*Q("1.77")*z) < FAIL


def z_perp(x):
    return Q("140.14") + Q("16.369")*x - Q("0.5")/x**2


def clock_den(x):
    return 2*x*(Q("233.33")+Q("3819.5")*x**3)


def speed_at(i):
    return 1 - Q(9*i, 10*GRID)


def clock_lower():
    # Both numerator and denominator increase in x.
    times = [0]
    for i in range(1, GRID+1):
        x, y = speed_at(i), speed_at(i-1)
        times.append(times[-1] + int(TIME*(y-x)*z_perp(x)/clock_den(y)))
    return times


def static_cone(ratio, x):
    # h increases as x decreases because Z_perp(x)/x^4 decreases in x.
    # 4*140.14*x^2 + 3*16.369*x^3 > 3 throughout [0.1,1].
    b0 = root_floor(1-(1-D)/ratio)
    h = LENGTH*z_perp(x)/(2*TAU*V0*x**4*b0)
    h = Q(ceil_fraction(h*TIME), TIME)
    y = root_floor((1-D/x**2)/ratio)
    beta = y + y**3/6 + 3*y**5/40 - A*(root_floor(h)+Q(1, ROOT))
    if beta <= 0:
        return h, ANGLE
    assert beta < 1
    # Lower truncation of asin(y), upper truncation of cos(beta).
    cap = ceil_fraction(ANGLE*(1-beta**2/2+beta**4/24))
    return h, cap


def laplace_series(cap, rate):
    """Enclose first four coefficients of the unnormalised fixed-cone
    transform, with the prompt atom excluded:
      integral_0^b E_m exp[-r(1-z)tau_b] dm
             = b sum_k t_k(z)/(2k+1) / sum_k t_k(z).
    b=cap/ANGLE and r=rate/RATE. The first four coefficients of
    t_k(-z) are nonnegative; the recurrence uses directed integer rounding.
    """
    b2 = cap*cap
    unit2 = ANGLE*ANGLE
    assert b2 < unit2 and rate > 0
    lower = [SCALE, 0, 0, 0]
    upper = lower.copy()
    nlo, nhi = lower.copy(), upper.copy()
    dlo, dhi = lower.copy(), upper.copy()
    shift = b2*rate
    for k in range(1, 200001):
        factor = b2*((2*k-2)*(2*k-1)*RATE+rate)
        denom = unit2*(2*k-1)*(2*k)*RATE
        for j in (3, 2, 1, 0):
            prev_lo = lower[j-1] if j else 0
            prev_hi = upper[j-1] if j else 0
            lo = (factor*lower[j]+shift*prev_lo)//denom
            hi = ceil_ratio(factor*upper[j]+shift*prev_hi, denom)
            lower[j], upper[j] = lo, hi
            dlo[j] += lo
            dhi[j] += hi
            nlo[j] += lo//(2*k+1)
            nhi[j] += ceil_ratio(hi, 2*k+1)
        if k % 32:
            continue
        # On all future steps the l1 norm of the four-coefficient vector
        # contracts by at most b^2 (1 + 2r/((2k+1)(2k+2))) <= (1+b^2)/2.
        if 4*shift > (unit2-b2)*(2*k+1)*(2*k+2)*RATE:
            continue
        tail = ceil_ratio(2*unit2*sum(upper), unit2-b2)
        if tail*TAIL <= dlo[0]:
            break
    else:
        raise ArithmeticError("insufficient spectral tail control")
    for j in range(4):
        dhi[j] += tail
        nhi[j] += tail//(2*k+3)+1
    # Divide alternating series in z. The true resulting coefficients
    # are nonnegative because they integrate a Poisson probability.
    low, high = [], []
    for j in range(4):
        lo = SCALE*cap*(nlo[j] if j%2==0 else -nhi[j])//ANGLE
        hi = ceil_ratio(SCALE*cap*(nhi[j] if j%2==0 else -nlo[j]), ANGLE)
        for i in range(1, j+1):
            if i%2:
                lo += dlo[i]*low[j-i]
                hi += dhi[i]*high[j-i]
            else:
                lo -= dhi[i]*high[j-i]
                hi -= dlo[i]*low[j-i]
        low.append(max(0,lo//dhi[0]))
        high.append(ceil_ratio(hi,dlo[0]))
        assert 0 <= low[-1] <= high[-1] <= SCALE
    return low, high


@lru_cache(maxsize=None)
def hit_lower(cap, horizon):
    """Lower bound for total probability of hitting a fixed cone by horizon."""
    if cap >= ANGLE or horizon <= 0:
        return 0
    # For y=(1+lambda/r)^(-1), r>=2/horizon, exp(-lambda*horizon)
    # <= 2y^3-y^4. This follows by differentiating the log-ratio.
    # y^j is survival of one exponential mode at a Gamma(j,r) clock.
    low, high = laplace_series(cap, ceil_fraction(2*RATE/horizon))
    prompt = SCALE*(ANGLE-cap)//ANGLE
    return max(prompt, prompt+sum(low[:3])-high[3])


def decimal_down(q):
    scale = 10**10
    n = int(q*scale)
    return f"{n//scale}.{n%scale:010d}"


def certificate(ratio, cells, times):
    assert GRID % cells == 0
    step = GRID//cells
    best = 0
    energy = Q(0)
    for i in range(0, GRID, step):
        x = speed_at(i)
        if Q("0.137") <= x < 1:
            s = Q(times[i], TIME)
            h, late = static_cone(ratio, x)
            if s > h:
                # Before (s-h)/2, require that the flight finish by
                # (s+h)/2. Use the next (slower) certified speed gridpoint.
                j = bisect_left(times, ceil_fraction(TIME*(s+h)/2))
                assert j <= i
                h1, early = static_cone(ratio,speed_at(j))
                assert h1 <= h
                # Cauchy-Schwarz on the two half-time semigroups.
                hits = hit_lower(early, s-h) + hit_lower(late, s-h)
                best = max(best, hits)
        # CDF is nondecreasing, so the earlier value gives a lower sum.
        energy += best*(x*x-speed_at(i+step)**2)
    mass = Q(best,2*SCALE)*(1-FAIL)
    energy *= (1-FAIL)/(2*SCALE)
    assert 0 < energy < mass < 1
    return dict(R=ratio,length_m=LENGTH,v0_m_s=V0,clock_cells=GRID,
                energy_cells=cells,margin=str(float(A)),failure_bound=str(float(FAIL)),
                P_all_lower=decimal_down(mass),K_lower=decimal_down(energy))


if __name__ == "__main__":
    check_escape_margin()
    times = clock_lower()
    rows = []
    for ratio in [35,50]:
        for cells in [360,720]:
            row = certificate(ratio,cells,times)
            assert Q(row["K_lower"]) > (Q("0.05") if ratio == 35 else Q("0.0417"))
            if cells == 720:
                for key in ["P_all_lower","K_lower"]:
                    assert Q(row[key]) >= Q(rows[-1][key])
            print(row,flush=True)
            rows.append(row)
    OUT.parent.mkdir(exist_ok=True,parents=True)
    with OUT.open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
