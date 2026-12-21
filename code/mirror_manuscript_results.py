"""Rebuild the finite bound, gain decomposition and threshold comparisons from local solutions."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"data"
OUT = DATA/"manuscript"
FIG = ROOT/"fig"/"manuscript"
for directory in (FIG, OUT):
    directory.mkdir(exist_ok=True)
TEAL, BLUE, RED, GRAY = "#00736e", "#5156a3", "#b54c17", "#556c7d"
plt.rcParams.update({"font.family":["Microsoft YaHei","DejaVu Sans"],"font.size":11.5,
    "text.color":"#143446","axes.labelcolor":"#143446","xtick.color":"#143446",
    "ytick.color":"#143446","axes.edgecolor":"#aec3cc","axes.spines.top":False,
    "axes.spines.right":False,"axes.axisbelow":True,"axes.unicode_minus":False,
    "grid.color":"#dce6e8","legend.frameon":False,"legend.fontsize":10.4})
D = .01


def panels():
    fig, (a,b) = plt.subplots(1,2,figsize=(11.65,4.75))
    fig.subplots_adjust(left=.083,right=.976,bottom=.168,top=.877,wspace=.305)
    for ax in (a,b):
        ax.grid(axis="y", lw=.8)
        ax.tick_params(labelsize=10.6)
    return fig,a,b


def save(fig, name):
    fig.savefig(FIG/(name+".png"), dpi=190)
    plt.close(fig)


def horizontal_log(ax, ticks):
    ax.set_xscale("log")
    ax.set_xticks(ticks, labels=[str(t) for t in ticks])
    ax.xaxis.set_minor_locator(NullLocator())


def signed_bound(ratio, total):
    b = np.sqrt(1-(1-D)/ratio)
    def moment(m):
        return 2*m + (1-m)*np.log1p(-m) - (1+m)*np.log1p(m)
    def difference(p):
        return -np.log1p(-b*b)*p - moment(b) + moment(b-p) - 2*b*total
    return b if difference(b) <= 0 else brentq(difference,0.,b)


def theory(scan):
    large = pd.read_csv(DATA/"mirror_large_ratio.csv").query("model=='DT' and xa==0.1")
    small = scan.query("xa==0.1 and R>=5").pivot(index="R",columns="model",values="P")
    total = large["T"].iloc[0]
    small["upper"] = [signed_bound(r,total) for r in small.index]
    assert (small.sphere <= small.upper).all()
    small.to_csv(OUT/"bound.csv")
    first = large[large.kind=="P"].set_index("log_R")
    energy = large[large.kind=="W"].set_index("log_R")
    log_r = first.index.to_numpy()
    def prompt(z):
        a = (1-D)*np.exp(-z)
        return a/(1+np.sqrt(1-a))
    delta_p = first.moving-first.twice
    delta_k = energy.moving-energy.twice-D*delta_p+(1-D)*(prompt(log_r)-prompt(log_r+np.log(2)))
    scaled = pd.DataFrame({"P_ratio":log_r**2*delta_p/(np.log(2)*first.A),
            "K_ratio":log_r**2*delta_k/(np.log(2)*(energy.A-D*first.A))})
    scaled.to_csv(OUT/"scaled_gain.csv")
    f,a,b = panels()
    a.set_title("(a)  有限镜比的途中粒子损失",loc="left",weight="bold",pad=11,fontsize=13)
    for key, color, style, name in [("upper",GRAY,"--","停时上界"),("DE_raw",RED,"-.","式 (36) 原值"),
                                   ("sphere",TEAL,"-","球面方程")]:
        a.plot(small.index,small[key]*100,ls=style,lw=2.4,color=color,label=name)
    horizontal_log(a,[5,10,20,50,100])
    a.set_xlim(4.7,109)
    a.set_ylim(12,65)
    a.axvline(50,color="#90a8ac",ls=":",lw=1)
    for k,color in [("upper",GRAY),("DE_raw",RED),("sphere",TEAL)]:
        y = small.loc[50,k]*100
        a.scatter(50,y,s=30,color=color,zorder=6)
        a.text(54,y+(1.5 if k=="DE_raw" else 1.3),f"{y:.2f}",fontsize=9.3,color=color)
    a.set_xlabel("镜比 R")
    a.set_ylabel("占全部初生粒子数 (%)")
    a.legend(loc="upper right")
    b.set_title("(b)  镜比翻倍收益与渐近首项之比",loc="left",weight="bold",pad=11,fontsize=13)
    use = scaled.loc[scaled.index>=8]
    horizontal_log(b,[8,16,32,64,128,256,512])
    b.axhline(1,ls="--",lw=1.2,color=GRAY)
    for key, color, marker, label in [("P_ratio",TEAL,"o","途中粒子损失的减少量"),
                                    ("K_ratio",BLUE,"D","到端动能的减少量")]:
        b.plot(use.index,use[key],color=color,lw=2,marker=marker,ms=5.8,label=label)
    b.set_ylim(.9,2.18)
    b.set_xlabel(r"镜比的自然对数  $L=\ln R$")
    b.set_ylabel("数值收益 / 渐近首项")
    b.legend(loc="upper right")
    save(f,"bounds")


def cohorts():
    source = pd.read_csv(DATA/"p0"/"cohorts.csv")
    t = source.query("xa==0.1").copy()
    t["new_inflight"] = t.additional_initial-t.retained_new
    t["gain_stay"] = (1-D)*t.retained_new
    t["gain_exit"] = t.drag_new-t.gain_stay
    t["gain_exit_share"] = t.gain_exit/t.drag_gain
    assert (t.gain_exit>0).all()
    assert np.allclose(t.drag_old_gain+t.gain_stay+t.gain_exit,t.drag_gain,atol=1e-13,rtol=0)
    t.to_csv(OUT/"cohort_split.csv",index=False)
    e = t.query("R_from==5 and R_to==50").iloc[0]
    points = t.query("R_to==2*R_from and R_from in [2,5,10,20,25,50]")
    f,a,b = panels()
    a.set_title("(a)  镜比由 5 增至 50",loc="left",weight="bold",pad=11,fontsize=13)
    b.set_title("(b)  不同起点下的镜比翻倍",loc="left",weight="bold",pad=11,fontsize=13)
    colors = [TEAL,BLUE,"#d37b23"]
    names = ["原先即被困的粒子","新增俘获，留到闭锥","新增俘获，途中逃逸"]
    fields = ["drag_old_gain","gain_stay","gain_exit"]
    left = np.zeros(2)
    bottom = np.zeros(len(points))
    for name,field,col,ds in zip(names,fields,colors,[e.retained_old_gain,e.retained_new,0.]):
        heights = 100*np.array([ds/e.retained_gain,e[field]/e.drag_gain])
        a.barh([1,0],heights,left=left,height=.4,color=col,label=name)
        for y,(l,h) in enumerate(zip(left,heights)):
            if h>0:
                a.text(l+h/2,1-y,f"{h:.1f}%",ha="center",va="center",fontsize=9.7,
                       color="white" if col!=colors[-1] else "#142735",weight="bold")
        left += heights
        b.bar(range(len(points)),100*points[field],bottom=bottom,width=.72,color=col)
        bottom += 100*points[field].to_numpy()
    a.set_yticks([1,0],["留存\n增量","能量\n增量"])
    a.set_ylim(-.66,2.1)
    a.set_xlim(0,100)
    a.set_xlabel("各组对相应增量的贡献 (%)")
    a.grid(False)
    a.legend(loc="upper left",ncol=1,borderaxespad=0)
    b.set_ylim(0,20.8)
    b.set_xticks(range(len(points)),[f"{r:g}→{2*r:g}" for r in points.R_from],fontsize=9.5)
    b.set_ylabel("慢化转移增加量（百分点）")
    b.set_xlabel("镜比变化")
    for i,y in enumerate(bottom):
        b.text(i,y+.38,f"{y:.2f}",ha="center",fontsize=10)
    save(f,"gains")


def thresholds(scan):
    vals = scan.pivot(index=["xa","R"],columns="model",values="terminal_kinetic")
    grid = pd.read_csv(DATA/"p0"/"grid_change.csv")
    assert np.min(np.abs(vals.to_numpy()-.05)) > grid.abs_drag.max()
    meet = vals <= .05
    assert (meet.sum()[["sphere","flat","DE_monotone","DE_raw"]]==[1494,1373,1351,1352]).all()
    assert (~meet.sphere & meet.DE_monotone).sum()==0
    group = np.where(meet.DE_monotone,"both",np.where(meet.sphere,"sphere_only","neither"))
    vals["category"] = group
    vals.to_csv(OUT/"threshold.csv")
    f,a,b = panels()
    a.set_title("(a)  到端动能上限为 5% 时的判断",loc="left",weight="bold",pad=11,fontsize=13)
    v = vals.reset_index()
    for key,color,name in [("neither","#bdc8d5","均未达标"),("both",TEAL,"均达标"),
                           ("sphere_only","#d76820","仅球面达标")]:
        part = v[v.category==key]
        a.scatter(part.R,part.xa,s=9,marker="s",color=color,linewidth=0,label=name)
    a.set_xlim(1.86,108)
    a.set_ylim(.07,1.038)
    a.grid(False)
    horizontal_log(a,[2,5,10,20,50,100])
    a.set_yticks(np.arange(.1,1,.2))
    a.set_ylabel(r"势垒参数  $x_a=\sqrt{\Phi/E_0}$")
    a.set_xlabel("镜比 R")
    a.legend(ncol=3,loc="upper center",markerscale=2,columnspacing=.8,handletextpad=.1)
    b.set_title("(b)  势垒为 35 keV 时所需的镜比",loc="left",weight="bold",pad=11,fontsize=13)
    curves = pd.read_csv(DATA/"p1"/"inverse_curves.csv").query("R<=200")
    roots = pd.read_csv(DATA/"p1"/"inverse_roots.csv").query("n==4096 and target==.05")
    horizontal_log(b,[20,40,60,100,150,200])
    b.axhline(5,ls=":",lw=1.3,color=GRAY)
    b.axvline(50,ls=":",lw=1.3,color=GRAY)
    for key,col,line,label in [("sphere",TEAL,"-","球面方程"),("DE_monotone",RED,"--","式 (36) 截平")]:
        b.plot(curves.R,100*curves[key],color=col,ls=line,lw=2.4,label=label)
        r = roots.loc[roots.model==key,"R"].iat[0]
        b.scatter(r,5,color=col,edgecolor="white",zorder=5,s=55)
        b.text(r*.96,4.55,f"{r:.2f}",ha="right",color=col,fontsize=10.5)
    b.set_xlim(19,209)
    b.set_ylim(2,9.6)
    b.text(52,8.8,"R = 50",color=GRAY,fontsize=10.4)
    b.set_xlabel("镜比 R")
    b.set_ylabel("到端动能占初生总动能 (%)")
    b.legend(loc="upper right")
    save(f,"threshold")


if __name__ == "__main__":
    source = pd.read_csv(DATA/"p0"/"scan.csv")
    theory(source)
    cohorts()
    thresholds(source)
