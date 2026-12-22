"""Generate three vector figures at a width of 135 mm for the JPP manuscript.

Run python code/jpp_figures.py. Figure 1 reuses the original illustrative path.
Figures 2 and 3 use the archived ensembles, without rerunning the simulations.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import NullLocator
import numpy as np
from scipy.optimize import brentq

from mirror_article import q, read, trajectory


OUT = Path(__file__).resolve().parents[1] / "report" / "jpp"
MM = 1 / 25.4
INK, GREY = "#122632", "#59636a"
TEAL, BLUE, RED = "#006b60", "#394897", "#a5420b"


def configure():
    # Reset the Chinese manuscript's plotting defaults, including its font list.
    plt.rcdefaults()
    fonts = ["Times New Roman", "Nimbus Roman", "Liberation Serif", "STIXGeneral"]
    family = next(name for name in fonts if name in font_manager.get_font_names())
    plt.rcParams.update({
        "font.family": family, "font.size": 9, "mathtext.fontset": "stix",
        "pdf.fonttype": 42, "pdf.use14corefonts": False,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .65, "axes.axisbelow": True,
        "axes.labelpad": 3, "axes.titlesize": 9, "axes.titlepad": 6,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "xtick.major.size": 2.8, "ytick.major.size": 2.8,
        "xtick.major.width": .65, "ytick.major.width": .65,
        "grid.linewidth": .45, "grid.color": "#d6dcdf",
        "legend.framealpha": 1, "legend.edgecolor": "none", "legend.fontsize": 8,
        "legend.handlelength": 2.1, "legend.handletextpad": .6,
        "legend.labelspacing": .45, "legend.borderaxespad": .3,
        "lines.linewidth": 1.05, "lines.markersize": 4.3,
        "lines.markeredgewidth": .75, "errorbar.capsize": 2,
        "path.simplify": False,
    })


def save(fig, number, title):
    filename = OUT / f"fig{number}.pdf"
    fig.savefig(filename, metadata={"Title": title, "CreationDate": None})
    plt.close(fig)


def example():
    s, xi, pos, perp, cap, faces = trajectory(118)
    entry = np.flatnonzero(perp < cap)[0]
    first, repeat = faces[perp[faces] < cap[faces]][:2]
    miss = faces[(faces > entry) & (faces < first)].item()
    last = np.searchsorted(s, .09)
    assert 0 < entry < miss < first < repeat < last
    assert np.all(np.abs(xi) <= 1)
    assert np.array_equal(np.floor(pos[[miss, first, repeat]]), [3, 4, 5])
    print("Entry, reflection, exit, repeat:", s[[entry, miss, first, repeat]])

    fig, (a, b) = plt.subplots(2, 1, figsize=(135*MM, 80*MM), sharex=True,
                               gridspec_kw={"height_ratios": [1.55, 1]})
    fig.subplots_adjust(left=.087, right=.975, bottom=.14, top=.97, hspace=.17)
    events = [(entry, BLUE, "D", r"First entry $\tau$"),
              (miss, RED, "^", "Reflection"),
              (first, TEAL, "o", r"First exit $\sigma$"),
              (repeat, GREY, "o", "Repeat crossing")]
    for ax, values, width in ((a, perp, .64), (b, pos, 1.2)):
        ax.set_xlim(0, .09)
        ax.axvspan(s[first], .09, color="#f1f2f3", zorder=-4)
        ax.plot(s[:first+1], values[:first+1], c=INK, lw=width)
        ax.plot(s[first:last], values[first:last], c="#828b92", lw=width)
        for j, colour, marker, label in events:
            ax.axvline(s[j], ymax=.88 if ax is a else 1, color=colour,
                       ls=(0, (4, 3)), lw=.55, zorder=0)
            ax.plot(s[j], values[j], marker=marker, ms=5.1, zorder=5,
                    mfc="white" if j == repeat else colour,
                    mec=colour if j == repeat else "white", mew=.8)
            if ax is a:
                ax.text(min(s[j], .0823), 5.00, label, fontsize=8.5, color=colour,
                        va="center", ha="center")
    a.set_ylim(0, 5.38)
    a.set_yticks(range(6))
    a.set_ylabel(r"$R(1-\xi_s^2)$")
    a.fill_between(s[:last], 0, cap[:last], color="#cee8df", zorder=-3)
    a.plot(s[:last], cap[:last], color=TEAL, lw=.75)
    a.text(.0015, .46, "Inside loss cone", va="center", fontsize=8.5, color=TEAL)
    b.set_ylim(.73, 5.5)
    b.set_yticks(range(1, 6))
    b.grid(axis="y")
    b.set_ylabel(r"$Z_s/\ell$")
    b.set_xlabel(r"Scattering time $s$")
    b.text(.0745, 1.54, "Continued path", color=GREY, fontsize=8.5,
           ha="center", va="center")
    b.set_xticks(np.arange(10) / 100, ["0"] + [f"{j/100:.2f}" for j in range(1, 10)])
    for ax, lab in ((a, "($a$)"), (b, "($b$)")):
        ax.text(-.082, 1, lab, transform=ax.transAxes, va="top")
    save(fig, 1, "First loss-cone entry and first exit along a single trajectory")


def panels(title_a, title_b):
    fig, (a, b) = plt.subplots(1, 2, figsize=(135*MM, 67*MM))
    fig.subplots_adjust(left=.105, right=.987, top=.89, bottom=.17, wspace=.36)
    for ax, label in ((a, r"($a$)  " + title_a), (b, r"($b$)  " + title_b)):
        ax.set_title(label, loc="left")
        ax.grid(axis="y")
        ax.set_xscale("log")
        ax.xaxis.set_minor_locator(NullLocator())
    return fig, a, b


def history():
    fig, a, b = panels(r"Repeat crossings at $\ell=0.10$",
                       r"Energy error at $\ell=10$ m")
    p = read("second_compare").query("length == 0.1").sort_values("R")
    y = (p.K_first - p.K) * p.R**2
    assert len(p) == 6 and np.max(abs(y - p.deficit)) < 1e-9
    assert np.allclose(p.B, 2.699)
    a.set_xscale("log", base=2)
    a.set_xticks(p.R, p.R.astype(int).astype(str))
    a.set(xlim=(12, 675), ylim=(0, 21.4), yticks=[0, 5, 10, 15, 20],
          ylabel=r"$R^2(C_\ell/R-K_{R,\ell})$")
    a.plot(p.R, p.deficit_loc, "^-", color=RED, label="Local lifetime")
    a.axhline(p.B.iloc[0], ls="--", color=BLUE, lw=.95, label=r"$B_\ell=2.699$")
    a.errorbar(p.R, y, yerr=2*p.deficit_se, fmt="o-", color=TEAL,
               label="Backward paths")
    a.legend(loc="upper left")

    dt = read("dt_local").query("nodes == 512").set_index("R").sort_index()
    mc = read("dt_transition_mc").query("level == 4").set_index("R").sort_index()
    sol = read("dt_smooth").query("nodes == 3200 and power == 3.5")
    assert dt.index.equals(mc.index) and np.allclose(dt.mc, mc.K, rtol=0, atol=1e-14)
    b.set(xlim=(7.3e5, 4.1e8), ylim=(-22, 3), yticks=[-20, -15, -10, -5, 0],
          ylabel="Deviation from simulation (%)")
    b.axhline(0, color=GREY, lw=.8, ls="--")
    curves = [dt.leading] + [sol[sol.periodic == i].set_index("R").K for i in (0, 1)]
    styles = [("Leading term", RED, "^-"), (r"Volterra, $\delta=0$", BLUE, "s--"),
              ("Full equation", TEAL, "o-")]
    for i, (v, (name, colour, fmt)) in enumerate(zip(curves, styles)):
        err = (v / mc.K - 1) * 100
        assert len(err) == 6 and err.notna().all()
        print(name, "mean absolute deviation (%):", abs(err).mean())
        b.errorbar(mc.index, err, yerr=200*mc.K_se/mc.K if i == 2 else None,
                   fmt=fmt, color=colour, label=name, ms=[4.3, 4.9, 3.3][i],
                   mfc="white" if i == 1 else colour, elinewidth=.8)
    b.legend(loc="center", bbox_to_anchor=(.44, .45))
    for ax in (a, b):
        ax.set_xlabel(r"Mirror ratio $R$")
    save(fig, 2, "Repeat crossings and tests of the transition approximation")


def scope():
    fig, a, b = panels("Crossover during slowing down", "Flight correction")
    fig.subplots_adjust(left=.111, wspace=.435)
    a.set_yscale("log")
    a.set(xlim=(3465, .1), ylim=(4e-7, 3e5), xlabel=r"Excess energy $E-\Phi$ (keV)",
          ylabel=r"$q(E)/\ln R$", yticks=10.**np.arange(-6, 5, 2))
    a.set_xticks([3000, 300, 30, 3, .3], ["3000", "300", "30", "3", "0.3"])
    a.axhline(1, color=GREY, ls="--", lw=.8)
    excess = np.geomspace(3465, .1, 650)
    for R, colour, label, marker, line, shift in [
        (50, TEAL, r"$R=50$", "o", "-", (-23, 16)),
        (1e6, BLUE, r"$R=10^6$", "s", "-.", (14, -16)),
    ]:
        p = brentq(lambda energy: q(energy, R) - np.log(R), .1, 3465.)
        print("R, q at birth, crossover energy above barrier (keV):", R, q(3465, R), p)
        assert np.isclose(q(3465, R), .11475422737936365*(R/1e6))
        a.plot(excess, q(excess, R)/np.log(R), ls=line, color=colour, lw=1.25,
               label=label, marker=marker, markevery=[])
        a.plot(p, 1, marker=marker, color=colour, zorder=3)
        a.annotate(f"{p:.3g} keV", xy=(p, 1), xytext=shift, textcoords="offset points",
                   va="center", ha="center", color=colour, fontsize=8.5,
                   arrowprops=dict(arrowstyle="-", color=colour, lw=.7,
                                   shrinkA=1.5, shrinkB=3))
    a.legend(loc="upper left")

    short = read("short").query("level == 4")
    b.set_yscale("log")
    b.set(ylim=(.0003, .12), xlabel=r"End separation $\ell$ (m)",
          ylabel=r"$\epsilon_R$ (percentage points)")
    b.set_xticks([.01, .1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
    ticks = [.0005, .001, .002, .005, .01, .02, .05, .1]
    b.set_yticks(ticks, [str(t) for t in ticks])
    for R, colour, fmt, size in [(5, RED, "^-", 4.3), (50, TEAL, "o-", 6.0),
                                 (100, BLUE, "s--", 3.0)]:
        z = short[short.R == R].sort_values("length_m")
        assert len(z) == 5 and np.allclose(z.K_reduction, z.K_instant - z.K)
        b.errorbar(z.length_m, 100*z.K_reduction, yerr=200*z.K_se, fmt=fmt,
                   color=colour, ms=size, mfc="white" if R == 50 else colour,
                   lw=.8 if R == 100 else 1.05, elinewidth=.8, label=rf"$R={R}$")
    b.legend(loc="upper left")
    save(fig, 3, "Energy scales and flight corrections for the D-T example")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    configure()
    example()
    history()
    scope()
