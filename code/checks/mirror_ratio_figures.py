"""Reproduce the fixed-angle calibration chart and the large-R validation plot."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from mirror_large_ratio import ROOT, save, solve


def read(name):
    with (ROOT/"data"/(name+".csv")).open(encoding="utf8") as src:
        return list(csv.DictReader(src))


ink, teal, rust, gray = "#14344B", "#00766E", "#B44C20", "#526D79"
plt.rcParams.update({"font.family":["Microsoft YaHei","DejaVu Sans"],
    "font.size":11,"text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,
    "ytick.color":ink,"axes.edgecolor":"#b3c5ca","axes.spines.top":False,
    "axes.spines.right":False,"axes.axisbelow":True, "axes.unicode_minus":False})


def fixed_plot():
    table = read("mirror_fixed_fit")
    fig,axes = plt.subplots(1,2,figsize=(11,4.75))
    fig.subplots_adjust(left=.08,right=.967,top=.735,bottom=.218,wspace=.275)
    fig.text(.03,.915,"调小固定损失锥，能让粒子数和动能都算准吗？",fontsize=17,weight="bold")
    fig.text(.03,.826,"氘氚    /    初生 3.5 MeV    /    势垒 35 keV",color=gray)
    all_rows = []
    for ax,ratio,yrange in zip(axes,[5,50],[(-46,28),(-22,14)]):
        row = next(r for r in table if float(r["xa"])==0.1 and int(r["R"])==ratio and int(r["n"])==1024)
        L = np.log(ratio)
        target = solve(L,0.1,n=384)[1][:,-1]
        narrowing = np.arange(0.,21.)
        shifts = -2*np.log1p(-narrowing/100)
        error = []
        for narrow, shift in zip(narrowing,shifts):
            fixed = solve(L,0.1,n=384,fixed=True,log_shift=shift)[1][:,-1]
            p,w = 100*(fixed/target-1.)
            error.append([p,w])
            all_rows.append(dict(xa=0.1,R=ratio,n=384,sin_half_angle_reduction_pct=narrow,
                                 P_relative_error_pct=p,W_relative_error_pct=w))
        x = 100*(1-np.exp(-float(row["shift_balanced"])/2))
        m = 100*float(row["max_relative_error"])
        ax.axhline(0,color="#637E8A",lw=.95)
        ax.axvline(x,ls=":",color=gray,lw=1.2)
        ax.grid(axis="y",color="#e1e9eb")
        ax.set_xlim(0,20)
        ax.set_ylim(*yrange)
        ax.set_xticks([0,5,10,15,20])
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=100,decimals=0))
        ax.xaxis.set_major_formatter(PercentFormatter(xmax=100,decimals=0))
        ax.tick_params(length=0,pad=5)
        ax.set_xlabel("固定锥半角的正弦比初生时减小了多少",fontsize=10,labelpad=7)
        ax.set_title(f"镜比 {ratio}     最优折中时的相对误差 ±{m:.2f}%",loc="left",pad=10,fontsize=11)
        for i,(label,color,style) in enumerate([("粒子损失误差",teal,"-"),("动能损失误差",rust,"--")]):
            ax.plot(narrowing,np.array(error)[:,i],color=color,ls=style,label=label,lw=2.35)
            y = m if i==0 else -m
            ax.plot(x,y,"o",color=color,ms=6,mec="white",mew=1)
            ax.annotate(f"{y:+.2f}%",(x,y),xytext=(8,6),textcoords="offset points",fontsize=10,color=color)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper right",ncol=2,
               bbox_to_anchor=(.98,.898),fontsize=10.5,frameon=False)
    fig.text(.03,.044,"相对误差以移动锥计算为基准。竖虚线处两项误差等大反号。两模型排除同一批初生即损失者。",fontsize=10,color=gray)
    fig.savefig(ROOT/"fig"/"mirror_fixed_fit.png",dpi=165,facecolor="white")
    plt.close(fig)
    save("mirror_fixed_scan",all_rows)


def convergence_plot():
    table=read("mirror_large_ratio")
    fig,axes=plt.subplots(1,2,figsize=(11,4.6))
    fig.subplots_adjust(left=.086,right=.975,top=.712,bottom=.217,wspace=.255)
    fig.text(.03,.91,"扣掉首项后，数值解给出的二阶系数是多少？",fontsize=17,weight="bold")
    fig.text(.03,.822,"氘氚    /    势垒 35 keV    /    横轴为 ln R，向右每格翻倍",color=gray)
    for ax,k,label,color in zip(axes,("P","W"),("粒子损失","中面动能损失"),(teal,rust)):
        sub=[r for r in table if float(r["xa"])==.1 and r["kind"]==k and float(r["log_R"])>=8]
        L=[int(float(r["log_R"])) for r in sub]
        limit=float(sub[0]["B"])
        est=[float(r["B_est"]) for r in sub]
        ax.set_xscale("log",base=2)
        ax.set_xticks(L,[str(z) for z in L])
        ax.set_xlim(7,600)
        ax.tick_params(length=0,pad=5)
        ax.grid(axis="y",color="#e1e9eb")
        ax.axhline(limit,ls="--",color=ink,lw=1.4)
        ax.plot(L,est,"o-",color=color,lw=2,ms=5.5)
        ax.set_title(label+"    理论值 "+f"{limit:.6f}",loc="left",pad=9,fontsize=11.5)
        ax.set_ylim((.423,.485) if k=="P" else (.158,.282))
        ax.set_xlabel(r"$L=\ln R$",labelpad=6)
        ax.annotate(f"{est[-1]:.6f}",(L[-1],est[-1]),xytext=(-54,10 if k=="P" else -14),
                    textcoords="offset points",color=color,fontsize=10)
    fig.text(.03,.035,"圆点是独立求解球面扩散方程后反推的系数，虚线由理论积分直接给出。极大镜比只用于检验渐近式。",color=gray,fontsize=10)
    fig.savefig(ROOT/"fig"/"mirror_large_ratio.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    fixed_plot()
    convergence_plot()
