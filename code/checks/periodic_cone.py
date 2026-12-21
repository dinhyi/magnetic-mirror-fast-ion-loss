"""Cohn and Kulsrud: disc equilibrium and a separate one-period propagation."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, i0e, zeta
from math import comb,factorial
def eta(q,N,method):
    """Clear the disk at each period. Quadrature in squared radius."""
    r=1./q
    x,g=roots_legendre(N)
    x=(x+1)*r/2
    g=g*r/2
    y,z=x[:,None],x[None,:]
    K=np.zeros((N,N))
    n0=1 if method==1 else 81
    for j in range(1,n0):
        K+=(1.-np.exp(-(np.sqrt(y)-np.sqrt(z))**2/j)*i0e(2*np.sqrt(y*z)/j))/j
    for m in range(1, (42 if method==1 else 9)):
        C=sum(float(comb(m,i))**2*y**i*z**(m-i) for i in range(m+1))
        K+=C*(zeta(m+1,n0)/float(factorial(m))*(-1)**(m+1))
    a=np.zeros((N+1,N+1))
    a[:-1,:-1]=np.eye(N)-K*g[None,:]
    a[-1,:-1]=g
    a[:-1,-1]=-1.
    rhs=np.zeros(N+1)
    rhs[-1]=1.
    sol=np.linalg.solve(a,rhs)
    assert sol[:-1].min()>0 and abs(sol[:-1]@g-1.)<1e-12
    return sol[-1]+2*np.euler_gamma-np.log(q)


def direct(q, radius, n):
    """Solve the original phase condition. Beyond radius impose log(y)+offset.
    Integrate in ordinary radius. The offset is unknown and the integral of the
    pre-clearance density in the hole is one. No potential kernel enters here.
    """
    a = np.sqrt(1/q)
    def mesh(lo,hi,count):
        u,v = roots_legendre(count)
        r = lo+(hi-lo)*(u+1)/2
        return r,(hi-lo)*r*v
    x,w = mesh(a,radius,n)
    d,dw = mesh(0.,a,32)
    b,bw = mesh(radius,radius+9.,100)
    def step(r,t):
        r = r[:,None]
        return np.exp(-(r-t)**2)*i0e(2*r*t)
    y = np.r_[x,d]
    kernel = step(y,x)*w
    tail = step(y,b)*bw
    # Eliminate the pre-clearance profile on the disk by integration.
    M = np.column_stack((kernel,tail.sum(axis=1)))
    forcing = tail@(2*np.log(b))
    lhs = np.vstack((-M[:n],dw@M[n:]))
    lhs[:n,:n] += np.eye(n)
    rhs = np.r_[forcing[:n],1-dw@forcing[n:]]
    sol = np.linalg.solve(lhs,rhs)
    assert sol[:-1].min()>0
    return sol[-1]-np.log(q)


def main():
    rows = []
    for q in (1.,2.,3.,5.,10.,20.,50.,100.,200.,500.,1000.):
        v = eta(q,32,2)
        v_alt = eta(q,16,1)
        u1,u2 = direct(q,4.,72),direct(q,7.,112)
        x0 = q-np.log(q)+2*np.euler_gamma
        high = x0-zeta(2,1)/q+5*zeta(3,1)/(6*q*q)
        low = high-19*np.pi**4/(2160*q**3)
        rows.append(dict(q=q,eta=v,power=v_alt,direct4=u1,direct7=u2,
                         lower=low,upper=high,log_part=x0,
                         scaled_3=(v-high)*q**3))
        print('%5d  %.10f  %.10f  %.10f  %.7g  %.3g  %.3g  %.3g' %
              (q,v,low,high,rows[-1]['scaled_3'],v-v_alt,u1-v,u2-v))
        assert low-1.e-11<=v<=high+1.e-11
        assert abs(v-v_alt)<1.e-10
        assert abs(u2-v)<1.e-6
    out = Path(__file__).resolve().parents[2]/'data'/'flight'/'periodic_cone.csv'
    out.parent.mkdir(exist_ok=True,parents=True)
    with out.open('w',encoding='utf8',newline='') as fp:
        writer = csv.DictWriter(fp,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    main()
