"""Checks of Eq. (L4) plus Figs. 14 and 15. Run after both sets of simulations."""
import numpy as np
import pandas as pd
from scipy.special import roots_legendre
from mirror_manuscript_results import panels, save, BLUE, RED, TEAL, GRAY, DATA
from mirror_transition import short_data
from mirror_second_dt import two_h
from mirror_dt_local import BASE

import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/"checks"))
from mirror_dt_smooth import ALPHA


def linear_test():
    pairs=pd.read_csv(BASE/"clock_pairs.csv")
    pairs=pairs[pairs.legendre==pairs.legendre.max()]
    T=.5
    amp,F,L=short_data(T,240)
    results=[]
    for n in (160,320):
        x,g=roots_legendre(n)
        x=(1+x)/2
        h=T*x*x
        t=h[:,None]+(T-h[:,None])*x
        u=1-1.98*t
        z=(1-.01/u)*(1-.01/(u+1.98*h[:,None]))
        common=T*g*x*two_h(h)*(T-h)*.5
        for row in pairs.itertuples():
            i=0 if row.weight=="energy" else 1
            fac=common*((z*(u-.01) if i==0 else z)@g)
            l=row.length
            def pair(gamma):
                y=h*np.exp(-ALPHA-l*gamma)/l
                return fac@(-np.expm1(-y)+ALPHA*y*np.exp(-y))/(8*l*l)
            true=pair(1/6)
            rule=pair(0)
            pred=-amp[i]*np.log(l)+F[i]-l*(L[i]/2+amp[i]/3)
            results.append(dict(nodes=n,length=l,weight=row.weight,actual=row.B,
                          model=true,H6=pred/(8*l*l),regular=row.B_regular,model_regular=rule,
                          rel_error=(true-row.B)/row.B,
                          gap_ratio=(true-rule)/(row.B-row.B_regular),
                          scaled_gap=-48*l*(true-rule)/amp[i],
                          scaled_error=(true-row.B)*8*l/amp[i]))
    d=pd.DataFrame(results)
    d.to_csv(BASE/'smooth_linear.csv',index=False)
    print(d.query("nodes==320 and length<=.005 and weight=='energy'").round(8).to_string(index=False))
    print("linear two grids",max(abs(d[d.nodes==320].model.values/d[d.nodes==160].model.values-1)))


def transition():
    d=pd.read_csv(BASE/'dt_local.csv').query('nodes==512')
    m=pd.read_csv(BASE/'dt_smooth.csv').query('nodes==3200 and power==3.5')
    test=pd.read_csv(BASE/'dt_holdout.csv').query('level==4')
    fig,a,b=panels()
    fig.subplots_adjust(wspace=.35,bottom=.18)
    a.set_title('(a)  10 米，逐步加入返回效应',loc='left',fontsize=13,pad=11,weight='bold')
    b.set_title('(b)  全长放大 100 倍后独立检验',loc='left',fontsize=13,pad=11,weight='bold')
    for k,name,c,fmt in [('global_two','全程分式',GRAY,'s--'),('local','逐时分式',RED,'^-')]:
        a.plot(d.R,100*(d[k]/d.mc-1),fmt,label=name,color=c,lw=1.6,ms=5)
    for j,label,c,marker in [(0,'保留历史',BLUE,'D'),(1,'再加周期修正',TEAL,'o')]:
        u=m[m.periodic==j]
        a.plot(u.R,u.rel_pct,marker+'-',label=label,color=c,lw=1.6,ms=5)
    a.set_xscale('log')
    a.set_xlabel('镜比 R')
    a.set_ylabel('到端动能相对模拟的偏差  (%)')
    a.set_ylim(-63,4)
    a.legend(loc="lower right",fontsize=9.8)
    b.axhline(0,lw=1.2,ls='--',color=GRAY)
    for key,name,c,scale in [('K','到端动能',TEAL,.91),('P','出射比例',BLUE,1.10)]:
        u=test[test.weight==key]
        b.errorbar(u.R*scale,u.rel_pct,yerr=200*u.model*u.se/u.mc**2,fmt="o",color=c,
                   label=name,capsize=3,lw=1.4,ms=5)
    b.set_xscale('log')
    b.set_xlabel('镜比 R')
    b.set_ylabel('相对模拟的偏差  (%)')
    b.set_ylim(-1.35,1.8)
    b.legend(loc="lower right",fontsize=10)
    save(fig,'dt_memory')


def reopen():
    s=pd.read_csv(BASE/'return_bounds.csv')
    u=s[(s.R==40)&(s.grid==800)].sort_values("stop_keV")
    v=s[(s.R==40)&(s.grid>800)].sort_values('stop_keV')
    baseline=pd.read_csv(BASE/'joint_zero.csv').iloc[0]
    roots=pd.read_csv(BASE/'return_brackets.csv')
    z=roots.query("grid==1600").estimate.iloc[0]
    fig,a,b=panels()
    fig.subplots_adjust(wspace=.38,bottom=.19,left=.085)
    for ax,key,txt,letter in [(a,"P","总出射比例","a"),(b,"K","到端动能占比","b")]:
        ax.set_title(f"({letter})  "+("少损失粒子的结论在哪里翻转？" if ax==a else "5% 判断是否跟着翻转？"),
                     loc="left",fontsize=12.8,pad=11,weight='bold')
        ax.axhline(100*baseline[key],lw=1.6,ls='--',color=BLUE,label="关闭速率扩散")
        ax.errorbar(u.stop_keV,100*u[key],yerr=200*u[key+"_se"],fmt='o-',color=TEAL,ms=5,
                    lw=1.7,label="开启速率扩散")
        ax.scatter(v.stop_keV,100*v[key],marker="x",color=RED,s=26,lw=1.5,label="加密复算",zorder=5)
        ax.set_xlabel("停止追踪的动能  (keV)")
        ax.set_ylabel(txt+"  (%)")
        ax.set_xlim(7.2,36.5)
        ax.set_xticks([8.75,15,20,25,30,35],labels=['8.75','15','20','25','30','35'])
    a.axvline(z,lw=1,ls=':',color=GRAY)
    a.text(z-.6,22.48,'约 28.9 keV',ha='right',color=RED,fontsize=10)
    a.set_ylim(22.2,25.8)
    a.legend(loc='upper right',fontsize=9.8)
    b.axhline(5.,ls=':',lw=1.5,color=RED)
    b.set_ylim(4.969,5.026)
    b.text(8.4,4.996,'5% 目标',fontsize=10,color=RED)
    save(fig,'return_threshold')


if __name__=="__main__":
    linear_test()
    transition()
    reopen()
