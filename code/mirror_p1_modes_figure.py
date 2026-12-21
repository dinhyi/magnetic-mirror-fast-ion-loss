"""Draw the two scans from the archived mode decomposition."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator, ScalarFormatter

root = Path(__file__).resolve().parents[1]
with (root/"data"/"p1"/"modes_moving.csv").open(encoding="utf8") as fp:
    rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(fp)]

ink = "#133149"
plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "DejaVu Sans"], "font.size": 10,
    "text.color": ink, "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink,
    "axes.edgecolor": "#bbcfcf", "axes.spines.top": False, "axes.spines.right": False,
    "axes.axisbelow": True, "axes.unicode_minus": False,
})
fig, axes = plt.subplots(1, 2, figsize=(10, 4.35))
fig.subplots_adjust(left=.073, right=.975, wspace=.21, bottom=.17, top=.755)
fig.text(.06, .92, "途中损失率的误差从哪里来？", weight="bold", fontsize=15)
for ax, var, other, val, title in [
    (axes[0], "R", "xa", .1, "固定势垒 35 keV"),
    (axes[1], "xa", "R", 5., "固定镜比 5"),
]:
    data = [d for d in rows if d[other]==val]
    xx = [d[var] for d in data]
    ax.set_title(title, loc="left", pad=9, weight="bold", fontsize=11)
    ax.axhline(0, color="#6c8891", linewidth=.75)
    for key, color, style, label in [
        ("rate0", "#ba501a", "--", "主本征值项"),
        ("moving_residual", "#454fac", ":", "移动边界余项"),
        ("total", "#007568", "-", "两项之和"),
    ]:
        ax.plot(xx, [100*d["P_"+key] for d in data], color=color, ls=style,
                lw=2.1 if style=="-" else 1.9, label=label)
    ax.grid(axis="y", color="#d8e2e4", lw=.7)
    ax.set_xlim(xx[0],xx[-1])
axes[0].set_xscale("log")
axes[0].set_xticks([2,5,10,20,50,100])
axes[0].xaxis.set_major_formatter(ScalarFormatter())
axes[0].xaxis.set_minor_locator(NullLocator())
axes[0].set_xlabel("镜比 R")
axes[0].set_ylabel("原式减球面解（百分点）")
axes[1].set_xlabel(r"势垒参数  $x_a$")
axes[1].set_xticks([.1,.3,.5,.7,.9])
axes[0].legend(loc="lower left", bbox_to_anchor=(.78,1.135), ncol=3, frameon=False,
               columnspacing=1.65, handlelength=2.8)
out = root / "fig" / "p1"
out.mkdir(parents=True, exist_ok=True)
fig.savefig(out / "modes_bias.png", dpi=175)
