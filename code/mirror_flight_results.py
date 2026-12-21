"""Figure 9 and numerical checks for finite transit, no fitting."""
import numpy as np
import pandas as pd
from scipy.special import zeta
from mirror_manuscript_results import panels, save, horizontal_log, TEAL, RED, BLUE, GRAY
from mirror_flight import OUT, V0, XA, D, prepare



def coefficient(grid, ratio):
    """K_parallel, initially trapped only. Denominator = all birth energy."""
    c = -zeta(.5)/np.sqrt(2*np.pi)
    r = grid.solve(ratio)
    u = grid.mid_u
    x = np.sqrt(u)
    a = 1-D/u
    b = np.sqrt(1-a/ratio)
    kappa = (140.14+16.369*x-.5/u)/(2*2114.3*V0*x**4)
    return 2*c*np.dot(u*np.sqrt(2*ratio*a*b*kappa),r['p'])


def checks():
    r = pd.read_csv(OUT/"refined.csv")
    for file in ["short","target","compare","dt","refined"]:
        t = pd.read_csv(OUT/(file+".csv"))
        assert (t.K_parallel <= t.K).all() and (t.K <= (1-D)*t.P_exit).all()
        sel = t.method=="restart"
        for c in ["K_reduction","P_reduction"]:
            assert (t.loc[sel,c]>=0).all()

    x,y = r.iloc[:2].R, r.iloc[:2].K
    assert y.iloc[0]>.05>y.iloc[1]
    print("Interpolated target",np.interp(.05,y[::-1],x[::-1]))
    a,b = [r[(r.R==i)&(r.level==8)].iloc[0] for i in [5,50]]
    print("Gain (instant vs with flight)",a.K_instant-b.K_instant,a.K-b.K)
    print("Parallel from initially trapped / group kinetic",b.K_parallel_other/b.K_other)
    print("Parallel from all / all kinetic", b.K_parallel/b.K)
    print("Born in cone / all parallel", b.K_parallel_born/b.K_parallel)
    print("K reduction / count reduction * E0 in keV",3500*b.K_reduction/b.P_reduction)
    fine = pd.read_csv(OUT/'transition8.csv')
    coarse = pd.read_csv(OUT/'transition.csv')
    assert fine[['R','q']].equals(coarse[['R','q']])
    for k in ['K_over_leading','P_over_leading','parallel_fraction']:
        z = (fine[k]-coarse[k])/np.hypot(fine[k+'_se'],coarse[k+'_se'])
        print(k,"max absolute difference in combined standard errors",abs(z).max())


def figure():
    f,a,b = panels()
    t = pd.read_csv(OUT/'short.csv')
    g1,g2 = [prepare(XA,n=n) for n in (8192,16384)]
    t['C_8192'] = t.R.map({r:coefficient(g1,r) for r in t.R.unique()})
    t['C_16384'] = t.R.map({r:coefficient(g2,r) for r in t.R.unique()})
    t['sqrt_prediction'] = np.sqrt(t.length_m)*t.C_16384
    t['ratio'] = t.K_parallel_other/t.sqrt_prediction
    t['ratio_se'] = t.K_parallel_other_se/t.sqrt_prediction
    cols = ['R','length_m','C_8192','C_16384','K_parallel_other','sqrt_prediction','ratio','ratio_se']
    t[cols].to_csv(OUT/'parallel.csv',index=False)
    print(t[cols].to_string(index=False))
    rev = pd.read_csv(OUT/'transition8.csv')
    for ax in (a,b):
        ax.axhline(1,color=GRAY,lw=1.1,ls='--')
    for r,q,c,m in [(5,.25,TEAL,'o'),(50,1,RED,'s'),(100,4,BLUE,'^')]:
        v = t[t.R==r]
        a.errorbar(v.length_m,v.ratio,yerr=2*v.ratio_se,fmt=m+'-',lw=1.7,
                   markersize=5.1,capsize=2.7,color=c,label='R = '+str(r))
        v = rev[rev.q==q]
        b.errorbar(np.log10(v.R),v.K_over_leading,yerr=2*v.K_over_leading_se,
                   fmt=m+'-',lw=1.7,markersize=5.1,capsize=2.7,color=c,label=r'$4\kappa Rl/\ln R = '+str(q)+'$')
    a.set_title("固定镜比，改变两端距离",loc="left",pad=13,fontsize=13)
    b.set_title("同时改变镜比和两端距离",loc="left",pad=13,fontsize=13)
    horizontal_log(a,[.01,.1,1,10,100])
    a.set_ylabel("初生被困组平行动能 / 平方根律首项")
    b.set_ylabel("全体到端动能 / 过渡公式首项")
    a.set_xlabel("两端距离（米）")
    b.set_xlabel("镜比 R")
    a.set_ylim(.83,1.026)
    a.legend(loc="lower left")
    b.set_xticks([2,4,6,8],labels=[r'$10^{%d}$'%i for i in (2,4,6,8)])
    b.set_ylim(.96,1.53)
    b.legend(loc='upper right')
    save(f,'flight')


if __name__=="__main__":
    checks()
    figure()
