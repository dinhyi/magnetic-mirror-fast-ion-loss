"""Plot the angular survival comparison."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from mirror_operator import evolve

project = Path(__file__).resolve().parents[1]
teal, orange, ink = "#006c70", "#b44718", "#182f46"
plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "DejaVu Sans"], "font.size": 11,
    "text.color": ink, "axes.labelcolor": ink, "axes.edgecolor": "#9fadaf",
    "xtick.color": ink, "ytick.color": ink, "axes.spines.right": False,
    "axes.spines.top": False, "axes.unicode_minus": False, "legend.frameon": False,
    "axes.axisbelow": True, "grid.color": "#dfe6e8", "axes.labelpad": 7,
})


def export(fig, name):
    fig.tight_layout(pad=1.2)
    fig.savefig(project / "fig" / (name + ".png"), dpi=160, facecolor="white")
    plt.close(fig)


def mirror():
    fig, ax = plt.subplots(figsize=(9.5, 3.65))
    x = np.linspace(1., .11, 90)
    sphere = 100 * evolve(.1, 5, "spherical", 400, x[1:])
    flat = 100 * evolve(.1, 5, "flat", 400, x[1:])
    ax.fill_between(x, flat, sphere, color="#e4eee9")
    ax.plot(x, sphere, lw=2.4, color=teal, label="式 (10) 的球面扩散")
    ax.plot(x, flat, lw=2.3, color=orange, ls="--", label="式 (14) 的标量角度更新")
    ax.set(xlim=(1, .10), ylim=(44, 92), xlabel="归一化速率  $x$    （向右慢化）",
           ylabel="占全部初始粒子的比例  /  %")
    ax.legend(loc="lower left")
    index = np.argmin(abs(x - .2))
    for series, color in ((sphere, teal), (flat, orange)):
        ax.scatter(.2, series[index], s=35, zorder=3, color=color)
    ax.annotate("相差 6.40 个百分点", (.2, (flat[index]+sphere[index])/2),
                xytext=(.53, 60), arrowprops=dict(arrowstyle="->", color=ink))
    ax.grid(axis="y")
    export(fig, "survival")


if __name__ == "__main__":
    mirror()
