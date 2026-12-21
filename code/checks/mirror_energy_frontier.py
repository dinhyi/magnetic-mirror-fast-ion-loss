"""Sharp upper curve when only energy stopping is imposed after first entry.
The finite-mirror sample counts select a point on the curve, not its coefficients.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mirror_return_bounds import scale, slope, OUT, D
from mirror_manuscript_results import panels, save, BLUE, RED, GRAY, TEAL


def curve(v):
    a=v.x_stop
    with np.load(OUT/'return_flux'/f'return_R{v.R:g}_n{v.grid}_s{a:g}.npz') as data:
        y=np.r_[data['x_hit']**2,1.]
        m=np.r_[data['masses'],float(data['prompt'].item())]
    assert abs(m.sum()-v.P_instant)+abs(m@(y-D)-v.K_instant)<1.e-11
    def rewards(c):
        # Only use scales on the low energy side of the contact point.
        prob=scale(np.minimum(y,c),a*a)/scale(c,a*a)
        p=m@prob
        k=m@(prob*(np.maximum(c,y)-D))
        price=scale(c,a*a)/slope(c)-(c-D)
        return p,k,price
    c=brentq(lambda t: rewards(t)[0]-v.P,D,.055,xtol=5e-16)
    p,k,z=rewards(c)
    assert abs(p-v.P)<1.e-11
    # The upper bound is the infimum of supporting lines.
    line=v.K_instant+v.lam*(v.P_instant-v.P)
    assert abs(rewards(v.c)[1]-v.K_upper)<1.e-12
    assert v.K<k<=min(line,v.K_upper)+1e-12
    assert abs(rewards(D)[2]-v.lam)<1.e-13
    # Compare a finite difference on the frontier to its predicted slope.
    h=min(1e-7,.15*(c-D))
    p0,k0,_=rewards(c-h)
    p1,k1,_=rewards(c+h)
    assert abs((k1-k0)/(p1-p0)+z)<1.e-7
    return dict(R=v.R,grid=v.grid,x_stop=a,P_in=v.P_instant,K_in=v.K_instant,
                P=v.P,K=v.K,c=c,c_keV=3500*c,price_keV=3500*z,
                upper_linear=line,upper_no_count=v.K_upper,upper_curve=k,
                tighter_pp=100*(min(line,v.K_upper)-k),gap_pp=100*(k-v.K))


def main():
    b=pd.read_csv(OUT/'return_bounds.csv')
    d=pd.DataFrame([curve(v) for v in b.itertuples() if v.x_stop<.1])
    d.to_csv(OUT/'energy_frontier.csv',index=False)
    print(d.query("grid==1200 and R in [40,41]").round(9).to_string(index=False))
    log=pd.read_csv(OUT/'log_order.csv')
    fig,a,b=panels()
    fig.subplots_adjust(wspace=.36,bottom=.18)
    for ax in (a,b):
        ax.set_xscale("log",base=2)
        ax.set_xticks([12,24,48,96,192,384,576],labels=['12','24','48','96','192','384','576'])
        ax.set_xlabel(r"$L=\ln R$")
    a.set_title("(a)  定理 4 少算的动能",fontsize=13,loc='left',pad=10,weight='bold')
    b.set_title("(b)  单独检验周期修正的系数",fontsize=13,loc='left',pad=10,weight='bold')
    for c,col in [(.25,TEAL),(1.,BLUE)]:
        s=log.query("weight=='K' and nodes==1800 and c==@c")
        label=r"$c="+str(c)+"$"
        a.plot(s.L,(s.full-s.leading)*s.L**2,'o-',color=col,ms=4,lw=1.6,label=label+"，方程")
        a.plot(s.L,s.B*np.log(s.L)+s.C,'--',color=col,lw=1.7,label=label+"，渐近")
        b.plot(s.L,s.delta_ratio,'o-',ms=4,color=col,lw=1.7,label=label)
    a.set_ylabel("动能增量乘以 "+r"$L^2$")
    a.legend(fontsize=9,ncol=2,loc='upper left',columnspacing=.7)
    a.set_ylim(0,1.14)
    b.axhline(1,ls='--',color=GRAY)
    b.set_ylabel("计算增量 / 三阶预测")
    b.legend(fontsize=10)
    b.set_ylim(.98,1.24)
    save(fig,"log_order")


if __name__=='__main__':
    main()
