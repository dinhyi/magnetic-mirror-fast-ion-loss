"""Check fitted constant cones independently on a uniform |mu| mesh.

Diagonalize the symmetric discrete Legendre operator. Integrate the exact
discrete survival function over energy. No time stepping of the PDE.
"""
import csv

import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.linalg import eigh_tridiagonal

from mirror_large_ratio import ROOT, save, scattering_per_log_speed


def moments(xa, ratio, shift, n):
    b0 = np.sqrt(1-(1-xa**2)/ratio)
    b = np.sqrt(1-(1-xa**2)*np.exp(-shift)/ratio)
    edge = np.linspace(0., b, n+1)
    dm = b/n
    # Cell-centered operator for -L. At the right absorbing face the
    # distance from the last cell center to the face is half a cell.
    conduct = (1.-edge**2)/dm**2
    conduct[0] = 0.
    conduct[-1] *= 2
    lam, vec = eigh_tridiagonal(conduct[:-1]+conduct[1:], -conduct[1:-1])
    initial = np.diff(np.minimum(edge, b0))
    amplitudes = vec.sum(axis=0)*(vec.T@initial)
    assert lam[0]>0 and abs(amplitudes.sum()-b0)<1e-10
    u = np.linspace(0.,1.,4097)
    x = 1-(1-xa)*u**4
    dx = 4*(1-xa)*u**3
    s = cumulative_simpson(scattering_per_log_speed(x)*dx/x, x=u, initial=0.)
    survival = np.empty_like(s)
    for i in range(0,len(s),256):
        heat = np.exp(-s[i:i+256,None]*lam)
        survival[i:i+256] = (heat*amplitudes).sum(axis=1)
    return b0-survival[-1], b0-xa**2*survival[-1]-simpson(2*x*dx*survival,x=u)


if __name__ == "__main__":
    rows = []
    with (ROOT/"data"/"mirror_fixed_fit.csv").open(encoding="utf8") as fp:
        cases = [row for row in csv.DictReader(fp) if row["n"]=="1024"]
    for row in cases:
        xa, ratio = float(row["xa"]), int(row["R"])
        for fit, pkey, wkey in (("P","P","W_at_P"), ("W","P_at_W","W"),
                                ("balanced","P_balanced","W_balanced")):
            shift = float(row["shift_"+fit])
            for n in (512,1024,2048):
                p, w = moments(xa,ratio,shift,n)
                rows.append(dict(xa=xa,R=ratio,fit=fit,n=n,shift=shift,P=p,W=w,
                    P_difference_pp=100*(p-float(row[pkey])),
                    W_difference_pp=100*(w-float(row[wkey]))))
    save("mirror_fixed_spectrum", rows)
    for n in (512,1024,2048):
        print(n, [max(abs(r[k+"_difference_pp"]) for r in rows if r["n"]==n)
                  for k in ("P","W")])
