"""A finite-R check on the DT loss fraction, independent of angular meshes.

For the plot run python -B mirror_loss_bound.py after mirror_ratio_check.py.
The inequality and its numerical comparison do not require any PDE output.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def clock_bounds(xa, n=1024):
    # The numerator increases on [xa,1]. Integrate the positive weight
    # 1/[2x(A+B x^3)] analytically in each bin, then use endpoint bounds.
    x = np.geomspace(xa, 1., n+1)
    numerator = 140.14 + 16.369*x - 0.5/x**2
    primitive = -np.log(233.33/x**3 + 3819.5)/(6*233.33)
    weights = np.diff(primitive)
    return numerator[:-1] @ weights, numerator[1:] @ weights


def moment(x):
    return 2*x + (1-x)*np.log1p(-x) - (1+x)*np.log1p(x)


def upper_bound(b, clock):
    height = -np.log1p(-b*b)
    def excess(p):
        return height*p - moment(b) + moment(b-p) - 2*b*clock
    return brentq(excess, 0., b) if excess(b) > 0 else b


def check():
    xa, ratio = 0.1, 50
    b = np.sqrt(1-(1-xa*xa)/ratio)
    lower, upper = clock_bounds(xa)
    clock = quad(lambda x: (140.14+16.369*x-0.5/x**2)/(2*x*(233.33+3819.5*x**3)),
                 xa,1)[0]
    lhs = -np.log1p(-b*b)*0.30 - moment(b) + moment(b-0.30)
    rhs = 2*b*0.373
    de_lower = -b*np.expm1(-0.372)
    assert 0.372 < lower < clock < upper < 0.373
    assert lhs > rhs and upper_bound(b,upper) < 0.30 < de_lower
    print(f"T in [{lower:.8f}, {upper:.8f}], T_quad={clock:.8f}")
    print(f"D(0.30)={lhs:.8f} > {rhs:.8f}, DE lower bound {de_lower:.8f}")
    print(f"Upper bound with T_quad {upper_bound(b,clock):.8f}")


def plot(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    with (Path(__file__).resolve().parents[1] / "data" / "mirror_ratio_check.csv").open(encoding="utf-8") as f:
        rows = [row for row in csv.DictReader(f)
                if int(row["n"]) == 960 and float(row["xa"]) == .1]
    def values(key):
        return np.array([float(row[key]) for row in rows])
    size = values("R")
    ink, teal, orange = "#182f46", "#006c70", "#b44718"
    plt.rcParams.update({"font.family":["Microsoft YaHei","DejaVu Sans"],
                         "font.size":11, "text.color":ink, "axes.labelcolor":ink,
                         "xtick.color":ink, "ytick.color":ink, "axes.edgecolor":"#aebfc7",
                         "axes.spines.top":False, "axes.spines.right":False,
                         "axes.spines.left":False, "axes.axisbelow":True})
    fig, axes = plt.subplots(1,2,figsize=(11.2,4.75))
    fig.subplots_adjust(left=.071, right=.967, bottom=.19, top=.715, wspace=.25)
    fig.text(.031,.918,"提高镜比后，慢化途中少损失多少粒子和能量？",
             fontsize=17, weight="bold")
    fig.text(.032,.83,"DT   /   初生 3.5 MeV   /   势垒 35 keV", fontsize=11)
    for ax, field, title, ticks in zip(axes,["P","W"],
            ["途中损失粒子数 / 全部初生粒子数", "途中损失中面动能 / 全部初生动能"],
            [[0,10,20,30,40,50],[0,3,6,9,12,15]]):
        ax.set_xscale("log")
        ax.set_xticks(size, [str(int(v)) for v in size])
        ax.set_yticks(ticks)
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=100,decimals=0))
        ax.set_ylim(0,ticks[-1]+1)
        ax.set_xlim(1.85,95)
        ax.minorticks_off()
        ax.tick_params(length=0, pad=6)
        ax.set_title(title,loc="left",fontsize=11.5,pad=11,color=ink)
        ax.set_xlabel("镜比  $R$",labelpad=6)
        ax.grid(axis="y",color="#dfe6e8",lw=.85)
        y1, y2 = values(field+"_DE")*100, values(field+"_sphere")*100
        ax.fill_between(size,y1,y2, color="#e9efee")
        for y,color,marker,style,label in [
                (y1,orange,"s","--","式 (36)  解析近似"),
                (y2,teal,"o","-","式 (10)  球面方程数值解")]:
            ax.plot(size,y,style,marker=marker,lw=2.1,color=color,ms=5.2,label=label)
            ax.annotate(f"{y[-1]:.2f}%",(size[-1],y[-1]),xytext=(7,0),
                        textcoords="offset points",color=color,va="center",fontsize=10.5)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper right",
               bbox_to_anchor=(.977,.886), frameon=False,ncol=2,fontsize=10.5)
    fig.text(.032,.032,"两图均排除初生即损失者。圆点与方块为复算结果，连线仅用于指示趋势。",
             color="#516674", fontsize=10)
    fig.savefig(path,dpi=160,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    check()
    plot(Path(__file__).resolve().parents[1] / "fig" / "mirror_ratio_comparison.png")
