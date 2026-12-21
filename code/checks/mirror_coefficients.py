"""Direct integral checks of B and the next loss coefficient.

Quadrature here uses log(q) as independent variable. It neither uses the
integrated heat kernel from the audit nor fits coefficients to loss data.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

from mirror_large_ratio import save, trajectory


def kernel(time):
    upper = int(np.sqrt(38/time))+2
    ell = np.arange(2., upper+1, 2.)
    lam = ell*(ell+1.)
    return 2-2*np.log(2.)-2*time+2*np.sum((2*ell+1.)/lam*np.exp(-lam*time))


def coefficients(model, xa, cutoff, order):
    # q~0 is the birth singularity. q >> 1 approaches the end of slowing.
    left, right = -cutoff, np.log(cutoff+4)
    nodes, weights = roots_legendre(order)
    q = np.exp(left+(right-left)*(nodes+1)/2)
    energy, rate, a, _ = trajectory(q, xa, model)
    ds = (right-left)/2*weights*q*rate
    def duration(x,y):
        return quad(lambda z: trajectory(z,xa,model)[1], x, y,
                    epsabs=1e-21, epsrel=3e-12, limit=120)[0]
    forward = np.array([kernel(duration(0.,z)) for z in q])
    backward = np.array([kernel(duration(z,80.)) for z in q])
    derivative = 2*(forward+np.log(a))
    return dict(model=model,xa=xa,q_min=np.exp(left),q_max=cutoff+4,order=order,
                B_P=ds@derivative, B_W=(ds*energy)@derivative,
                C_P=(ds*(backward+np.log(a)))@derivative)


if __name__=="__main__":
    rows = []
    for model, xa in [("DT",0.1),("DT",0.3),("linear",0.5)]:
        for cutoff, order in [(16,128),(20,192)]:
            row = coefficients(model,xa,cutoff,order)
            print(row,flush=True)
            rows.append(row)
    save("mirror_coefficients",rows)
