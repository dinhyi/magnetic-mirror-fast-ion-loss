"""Reproduce the three figures and principal comparisons of the short Chinese paper.

Run python code/mirror_article.py at the repository root. Only Figure 1 uses
a new illustrative realization. Numerical comparisons use the archived ensembles.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd
from scipy.optimize import brentq

from mirror_manuscript_results import panels, save, TEAL, RED, GRAY, BLUE

DATA = Path(__file__).resolve().parents[1]/"data"/"flight"
INK = "#153747"


def read(stem):
    return pd.read_csv(DATA/(stem+".csv"),float_precision="round_trip")


def trajectory(seed):
    """R=16, kappa=1. The discrete first entry is for illustration only."""
    rng = np.random.default_rng(seed)
    length = .02
    s = np.arange(0, .24, 2.e-5)
    h = s[1]
    # Each increment is an isotropic tangent displacement exponentiated on S^2.
    mu = np.empty_like(s)
    mu[0], start = rng.uniform(-1,1), rng.random()
    g, z = rng.normal(size=(2,len(s)))
    r = np.hypot(g,z)
    c = np.cos(np.sqrt(2*h)*r)
    a = np.sin(np.sqrt(2*h)*r)*g/r
    for j in range(len(s)-1):
        m = mu[j]
        mu[j+1] = m*c[j]+np.sqrt(max(0.,1-m*m))*a[j]
    pos = start+np.r_[0., np.cumsum((mu[1:]+mu[:-1])*(h/2/length))]
    # For this figure the opening and the axial path have dimensionless units.
    cap = 1-.01/(1-1.98*s)
    perp = 16*(1-mu**2)
    crossing = np.flatnonzero(np.diff(np.floor(pos)))+1
    return s,mu,pos,perp,cap,crossing


def example():
    # Select a path showing a failed crossing after first entry and a second
    # admissible crossing in the continued, unabsorbed process.
    s,mu,pos,perp,cap,faces=trajectory(118)
    assert (np.abs(mu)<=1).all()
    entry=np.flatnonzero(perp<cap)[0]
    hits=faces[perp[faces]<cap[faces]]
    first,second=hits[:2]
    miss=faces[(faces>entry)&(faces<first)].item()
    assert s[second]<.09 and 0<entry<miss<first<second
    print("Fig 1: entry, reflection, exit, repeated opportunity",s[[entry,miss,first,second]])
    # Lower panel uses the same time coordinate and unfolded position.
    fig,(a,b)=plt.subplots(2,1,sharex=True,figsize=(11.65,5.35),
                           gridspec_kw={"height_ratios":[1.5,1.]})
    fig.subplots_adjust(left=.093,right=.974,bottom=.146,top=.96,hspace=.18)
    last=np.searchsorted(s,.09)
    for ax in (a,b):
        ax.set_xlim(0,.09)
        ax.axvspan(s[first],.09,fc="#f0f3f6",zorder=-4)
        for j,col in [(entry,BLUE),(miss,GRAY),(first,TEAL),(second,GRAY)]:
            ax.axvline(s[j],color=col,lw=1,ls=(0,(3,3)),alpha=.72,zorder=0)
        for left,right,col in [(0,first+1,INK),(first,last,GRAY)]:
            val=perp if ax is a else pos
            ax.plot(s[left:right],val[left:right],c=col,
                    lw=1.23 if ax is a else 2.35,alpha=1 if left==0 else .66)
    a.fill_between(s[:last],0,cap[:last],color="#d5eee9",zorder=-3)
    a.plot(s[:last],cap[:last],c=TEAL,lw=1.05)
    a.set_ylim(0,5.35)
    a.set_ylabel(r"$R(1-\xi^2)$")
    a.text(.0013,.46,"锥内",va="center",color=TEAL,weight="bold")
    for j,col,txt in [(entry,BLUE,"首次入锥"),(miss,RED,"到端时已出锥"),
                      (first,TEAL,"首次出射"),(second,GRAY,"再次合格")]:
        a.text(s[j] if j!=second else .0886,4.86,txt,ha="center" if j!=second else "right",
               va="center",color=col,fontsize=11.3,weight="bold")
        for ax,y in [(a,perp[j]),(b,pos[j])]:
            ax.scatter(s[j],y,s=53,facecolor="white" if j==second else col,
                       edgecolor=col if j==second else "white",linewidth=1.4,zorder=6)
    b.set_ylim(.73,5.5)
    b.set_yticks(range(1,6))
    b.grid(axis="y",lw=.92)
    b.set_ylabel(r"展开位置 $Z/\ell$")
    b.set_xlabel(r"散射时间 $s$")
    b.text(.0659,1.23,"假想继续飞行",fontsize=10.5,color=GRAY)
    b.set_xticks(np.arange(10)*.01,labels=["0"]+[f"{j/100:.2f}" for j in range(1,10)])
    save(fig,"article_path")


def history():
    f,a,b=panels()
    f.subplots_adjust(left=.081,right=.98,wspace=.32)
    p=read("second_compare").query("length==.1").sort_values("R")
    assert len(p)==6
    y=(p.K_first-p.K)*p.R**2
    assert np.max(abs(y-p.deficit))<1e-9
    a.set_title("(a)  固定间距下的重复计数",loc="left",weight="bold",pad=11,fontsize=13)
    a.set_xscale("log",base=2)
    a.set_xticks(p.R,labels=p.R.astype(int).astype(str))
    a.plot(p.R,p.deficit_loc,"^-",color=RED,lw=1.8,label="逐时套用寿命插值")
    a.errorbar(p.R,y,yerr=2*p.deficit_se,fmt="o-",color=TEAL,lw=2,capsize=3,label="反向粒子模拟")
    a.axhline(p.B.iloc[0],ls="--",color=BLUE,lw=1.45,label=r"$B_\ell=2.699$")
    a.legend(loc="upper left",fontsize=10.3)
    a.set_ylabel(r"$R^2(C_\ell/R-K_{R,\ell})$")
    a.set_xlabel(r"镜比 $R$")
    a.set_xlim(12,675)
    a.set_ylim(0,21.4)
    a.set_yticks([0,5,10,15,20])
    dt=read("dt_local").query("nodes==512").set_index("R").sort_index()
    mc=read("dt_transition_mc").query("level==4").set_index("R").sort_index()
    sol=read("dt_smooth").query("nodes==3200 and power==3.5")
    assert np.allclose(dt.mc,mc.K,rtol=0,atol=1e-14)
    curves=[dt.leading]+[sol[sol.periodic==i].set_index("R").K for i in (0,1)]
    b.set_title("(b)  10 米氘氚轨道的动能偏差",loc="left",weight="bold",pad=11,fontsize=13)
    b.axhline(0,color=GRAY,lw=1.2,ls="--")
    b.set_xscale("log")
    b.set_xlim(7.3e5,4.1e8)
    b.set_ylim(-22,3)
    b.set_yticks([-20,-15,-10,-5,0])
    b.xaxis.set_minor_locator(NullLocator())
    for i,(v,name,col,m) in enumerate(zip(curves,["过渡首项","去掉周期修正","完整积分方程"],
                                       [RED,BLUE,TEAL],["^","s","o"])):
        err=(v/mc.K-1)*100
        assert len(err)==6 and err.notna().all()
        print(name,"mean absolute deviation (%)",abs(err).mean())
        b.errorbar(mc.index,err,yerr=(200*mc.K_se/mc.K if i==2 else None),
                   fmt=m+"-",c=col,lw=1.9,capsize=3,markersize=5,label=name)
    b.legend(loc="lower right")
    b.set_xlabel(r"镜比 $R$")
    b.set_ylabel("相对粒子模拟的偏差（%）")
    save(f,"article_history")


def q(energy_above_keV, R):
    x=np.sqrt((35.+energy_above_keV)/3500.)
    nu=(140.14+16.369*x-.5/x**2)/(2*2114.3*x**3)
    return 4*R*10.*nu/(12990000.*x)/(1.-.01/x**2)


def scope():
    fig,a,b=panels()
    fig.subplots_adjust(left=.087,right=.975,wspace=.345,bottom=.18)
    a.set_title("(a)  两项在何时相当？",loc="left",weight="bold",pad=11,fontsize=13)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(3465,.1)
    a.set_ylim(4e-7,3.e5)
    a.set_xticks([3000,300,30,3,.3],labels=["3000","300","30","3","0.3"])
    a.xaxis.set_minor_locator(NullLocator())
    a.set_yticks([1.e-6,1.e-4,1.e-2,1.,1.e2,1.e4])
    a.axhline(1,color=GRAY,ls="--",lw=1.5)
    excess=np.geomspace(3465,.1,650)
    for R,col,lab,shift in [(50,TEAL,"50",(-33,19)),(1.e6,BLUE,"10^6",(15,-29))]:
        p=brentq(lambda x:q(x,R)-np.log(R),.1,3465.)
        print("R, q_birth, crossover excess (keV)",R,q(3465,R),p)
        assert np.isclose(q(3465,R),.11475422737936365*(R/1e6))
        a.plot(excess,q(excess,R)/np.log(R),color=col,lw=2.45,label=r"$R="+lab+"$")
        a.scatter(p,1,s=50,c=col,zorder=5)
        a.annotate(f"{p:.3g} keV",xy=(p,1),xytext=shift,textcoords="offset points",
                   va="center",ha="center",color=col,fontsize=10.7,weight="bold",
                   arrowprops=dict(arrowstyle="-",color=col,shrinkA=2,shrinkB=5))
    a.set_xlabel(r"越过势垒后可剩的动能 $E-\Phi$（keV）")
    a.set_ylabel(r"$q(E)/\ln R$")
    a.legend(loc="upper left")
    b.set_title("(b)  飞行使到端动能减少多少？",loc="left",weight="bold",pad=11,fontsize=13)
    short=read("short").query("level==4")
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xticks([.01,.1,1,10,100],labels=["0.01","0.1","1","10","100"])
    b.xaxis.set_minor_locator(NullLocator())
    b.set_ylim(.0003,.12)
    b.set_yticks([.0005,.001,.002,.005,.01,.02,.05,.1],
                 labels=["0.0005","0.001","0.002","0.005","0.01","0.02","0.05","0.1"])
    for R,col,m,style in [(5,RED,"^","-"),(50,TEAL,"o","-"),(100,BLUE,"s","--")]:
        z=short[short.R==R].sort_values("length_m")
        assert len(z)==5 and np.allclose(z.K_reduction,z.K_instant-z.K)
        b.errorbar(z.length_m,z.K_reduction*100,yerr=z.K_se*200,fmt=m+style,
                   color=col,markersize=8 if R==50 else 4.8,
                   mfc="white" if R==50 else col,lw=1.7 if R!=100 else 1.,capsize=2.5,
                   label=r"$R="+str(R)+"$")
    b.set_xlabel(r"两端间距 $\ell$（米）")
    b.set_ylabel("首次入锥值减实际出射值（百分点）")
    b.legend(loc="upper left")
    save(fig,"article_scope")


def checks():
    d=read("short").query("level==4 and length_m==10").set_index("R")
    x,y=d.loc[50],d.loc[100]
    change=100*(x.K-y.K)
    se=100*np.hypot(x.K_se,y.K_se)
    assert round(change,4)==1.1703 and round(100*(1-y.K/x.K),2)==26.35
    print("50 to 100, absolute gain (pp), SE, entry gain (pp), fraction saved",
          change,se,100*(x.K_instant-y.K_instant),1-y.K/x.K)
    z=read("refined").query("level==8").set_index("R")
    assert z.loc[39.4].K<.05<z.loc[39.4].K_instant
    c=39.2+.2*(z.loc[39.2].K-.05)/(z.loc[39.2].K-z.loc[39.4].K)
    assert round(c,2)==39.28
    h=read("dt_holdout").query("level==4 and weight=='K'")
    assert len(h)==6 and round(100*abs(h.model/h.mc-1).mean(),3)==.196
    print("threshold",c,"1000 m mean deviation (%)",100*abs(h.model/h.mc-1).mean())


if __name__=="__main__":
    checks()
    example()
    history()
    scope()
