"""R=50, 35 keV: exact rational checks for the 5% DT example.

All inequalities are checked before conversion to decimal. The CSV contains
outward-rounded bounds, not estimates of the physical losses. Standard library
only. The collision coefficients are the printed decimals of the 2025 paper.
"""
import csv
from fractions import Fraction as Q
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "data" / "manuscript" / "target_certificate.csv"
SCALE = 10**18
D = Q(1, 100)
B2 = 1 - (1-D)/50
B_LO = Q("0.99")
B_HI = Q("0.9901")
RATE = Q(117, 4)


def numerator(x):
    return Q("140.14") + Q("16.369")*x - Q("0.5")/x**2


def drag(x):
    return Q("233.33") + Q("3819.5")*x**3


def exp_lower(x, degree):
    result = Q(1)
    for i in range(degree, 0, -1):
        result = 1 + result*x/i
    return result


def sphere_upper():
    # h=-G'/G < RATE for 1/4 <= x <= 1/2. For x >= 1/2,
    # x d log(h)/dx is bounded below by 2 - 0.24.
    half = Q(1, 2)
    assert 4*drag(half)/(Q("0.84")*numerator(Q(1, 4))) < 25 < RATE
    assert 3*Q("3819.5")*half**3/drag(half) > 2
    assert (Q("16.369")+4)/numerator(half) + 2*D/(half**2-D) < Q("0.24")
    assert (1-1/exp_lower(Q("0.15")*RATE, 9))/RATE > Q("0.03366")

    # Static cone: (L-r)f=0, f'(0)=0, f(b)=1. Sum t_k=f_k b^(2k)
    # before normalization. Omitting k>300 increases the weighted average
    # of 1/(2k+1), so no infinite-series error estimate is needed.
    term = norm = area = Q(1)
    for k in range(300):
        term *= B2*(2*k*(2*k+1)+RATE)/((2*k+1)*(2*k+2))
        norm += term
        area += term/(2*k+3)
    assert area/norm < Q("0.04038")
    bound = (1-D)*(1-B_LO) + B_HI*area/norm
    assert bound < Q("0.0499")
    return bound


def approximate_survival_upper(x, s_lower):
    # x = lower speed of a cell; s_lower = lower clock at its higher speed.
    # Use z <= 1 - .089*a, b <= 1 - a/100 and pi^2/8-1 > .23.
    a = 1-D/x**2
    z = 1-Q("0.089")*a
    b = 1-a/100
    w = 1/(1+Q("0.23")*(1-z*z))
    v = s_lower/z**2
    return b*(w/exp_lower(v, 2) + (1-w)/exp_lower(9*v, 2))


def verify(cells):
    assert cells % 6 == 0 and B_LO**2 < B2 < B_HI**2
    assert Q("0.089")**2 < 4/(Q(22, 7)**2*50)
    assert Q("3.14")**2/8-1 > Q("0.23")
    clock_lo = clock_hi = k_floor = 0
    area_hi = Q(0)
    dx = Q(9, 10*cells)
    for i in range(cells-1, -1, -1):
        x = Q(1, 10)+i*dx
        y = x+dx
        s_lower = Q(clock_lo, SCALE)
        # Positive, increasing numerator and denominator on [0.1,1].
        clock_lo += int(SCALE*dx*numerator(x)/(2*y*drag(y)))
        clock_hi += int(SCALE*dx*numerator(y)/(2*x*drag(x)))+1
        if x == Q(1, 4):
            quarter_lo = Q(clock_lo, SCALE)
        area_hi += (y*y-x*x)*Q(clock_hi, SCALE)
        survival = approximate_survival_upper(x, s_lower)
        assert 0 < survival <= 1
        k_floor += int(SCALE*(y*y-x*x)*(1-survival))
    assert quarter_lo > Q("0.15") and area_hi < Q("0.03366")
    assert Q(k_floor, SCALE) > Q("0.051")
    k_upper = sphere_upper()

    # Optional particle test. D_b(.3) >= D_.99(.3); log(31) is bounded
    # using 5 log(2)-log(1+1/31). Use 2 atanh(15/184) for log(199/169).
    assert Q("0.372") < Q(clock_lo, SCALE) <= Q(clock_hi, SCALE) < Q("0.373")
    log31_lo = 10*(Q(1, 3)+Q(1, 81)+Q(1, 1215))-Q(1, 31)
    db_lo = Q("0.31")*log31_lo + Q("1.69")*Q(15, 92) - Q("0.6")
    assert db_lo > Q("0.7396") > 2*B_HI*Q("0.373")
    p36_lo = B_LO*(1-1/exp_lower(Q("0.372"), 7))
    assert p36_lo > Q("0.3075")

    def outward(value, upper=False):
        unit = 10**12
        scaled = int(value*unit) + int(upper)
        return f"{scaled//unit}.{scaled%unit:012d}"

    return dict(cells=cells, T_lower=outward(Q(clock_lo, SCALE)),
                T_upper=outward(Q(clock_hi, SCALE), True),
                s_at_x025_lower=outward(quarter_lo), G_area_upper=outward(area_hi, True),
                K_sphere_upper=outward(k_upper, True),
                K_flat_and_36_lower=outward(Q(k_floor, SCALE)),
                D_b_at_p030_lower=outward(db_lo), P_36_lower=outward(p36_lo))


if __name__ == "__main__":
    rows = [verify(cells) for cells in (3600, 9000)]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(*rows, sep="\n")
