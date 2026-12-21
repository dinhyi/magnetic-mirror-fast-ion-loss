"""Plot the physically accessible velocity shells and single-ended loss angle.

The direction of the horizontal energy axis follows deterministic slowing down.
The speed half plane is clipped at v=v0 because the shell can only lose energy.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Arc
from matplotlib.ticker import NullLocator


ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "fig" / "manuscript"

INK = "#143446"
GRAY = "#526b7b"
TEAL = "#007169"
RUST = "#aa481b"
INDIGO = "#5054a4"
TRAPPED = "#e2f2ee"
LOST = "#fce7d7"

BARRIER = .09
RATIO = 2
RADII = np.array([1., .6, np.sqrt(BARRIER)])


def angle(energy, ratio):
    """Half-angle measured from the corresponding magnetic field direction."""
    return np.arcsin(np.sqrt(np.maximum(0., 1 - BARRIER/energy)/ratio))


def velocity_plane(ax):
    ax.set_aspect("equal")
    ax.set_xlim(-1.04, 1.26)
    ax.set_ylim(0, 1.13)
    ax.set_xlabel(r"$v_\parallel/v_0$", labelpad=5, fontsize=15)
    ax.set_ylabel(r"$v_\perp/v_0$", labelpad=4, fontsize=15)
    ax.set_xticks([-1., -.6, -.3, 0., .3, .6, 1.],
                  ["−1", "−0.6", "−0.3", "0", "0.3", "0.6", "1"])
    ax.set_yticks([0., .3, .6, 1.], ["0", "0.3", "0.6", "1"])

    # The exact hyperbolic boundary ends at the intersection with v/v0 = 1.
    upper_angle = angle(1., RATIO)
    y_max = np.sin(upper_angle)
    y = np.linspace(0, y_max, 501)
    trapped_edge = np.sqrt(BARRIER + (RATIO - 1.)*y**2)
    shell_edge = np.sqrt(1. - y**2)
    assert np.isclose(trapped_edge[-1], shell_edge[-1])

    phi = np.linspace(0., np.pi, 1201)
    ax.fill(np.cos(phi), np.sin(phi), color=TRAPPED, lw=0)
    for sign in [-1., 1.]:
        ax.fill_betweenx(y, sign*trapped_edge, sign*shell_edge, color=LOST, lw=0)
        ax.plot(sign*trapped_edge, y, color=RUST, lw=2.)

    for radius, color, style, weight in zip(
        RADII, [INK, GRAY, INDIGO], ["-", (0, (5, 3)), (0, (1.4, 2.1))], [1.6, 1.45, 1.7]
    ):
        ax.plot(radius*np.cos(phi), radius*np.sin(phi), lw=weight, ls=style, color=color)

    # Green points appear on both panels, at the same two marked energies.
    for radius in RADII[:2]:
        theta = angle(radius**2, RATIO)
        x = radius*np.cos(theta)
        y = radius*np.sin(theta)
        assert np.isclose(x*x - (RATIO-1)*y*y, BARRIER)
        ax.scatter(x, y, s=54, color=TEAL, edgecolor="white", lw=1., zorder=6)

    # Extend the birth-shell limiting ray to a small angle arc outside the disk.
    length = 1.074
    ax.plot([0., length*np.cos(upper_angle)], [0., length*np.sin(upper_angle)],
            color=TEAL, lw=1.45)
    arc = Arc((0., 0.), 2*length, 2*length, theta1=0.,
              theta2=np.rad2deg(upper_angle), lw=1.6, color=TEAL)
    ax.add_patch(arc)
    ax.text(1.01, .47, r"$\theta_b(E_0)$", color=TEAL, fontsize=13, ha="left")

    for center in [-.755, .755]:
        ax.text(center, .215, "损失区", color=RUST, ha="center", va="center", weight="bold")
    ax.text(0., .82, "被困区", color=TEAL, ha="center", va="center", weight="bold")
    ax.text(0., 1.025, r"$E_0$", ha="center", color=INK, fontsize=13)
    ax.text(0., .635, r"$0.36 E_0$", ha="center", color=GRAY, fontsize=13)
    ax.text(0., .332, r"$\Phi$", ha="center", color=INDIGO, fontsize=13)


def angular_aperture(ax):
    ax.set_xscale("log")
    ax.set_xlim(1.048, .086)
    ax.set_ylim(0., 46.)
    ax.set_xticks([1., .6, .36, .22, .14, BARRIER],
                  ["1", "0.6", "0.36", "0.22", "0.14", "0.09"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_xlabel(r"中面动能 $E/E_0$（对数轴，向右慢化）", labelpad=7)
    ax.set_ylabel(r"单端损失锥半角 $\theta_b$（°）", labelpad=4)
    ax.grid(axis="y", lw=.85, color="#dfe7e7")
    # Quadratic end refinement resolves the square-root approach to closure.
    energy = BARRIER + (1-BARRIER)*np.linspace(1., 0., 2001)**2
    for ratio, color, style in [(RATIO, TEAL, "-"), (5, RUST, (0, (5, 2.5))),
                                 (50, INDIGO, (0, (1.5, 1.8)))]:
        theta = np.rad2deg(angle(energy, ratio))
        assert np.all(np.diff(theta) <= 0) and theta[-1] == 0.
        ax.plot(energy, theta, color=color, ls=style, lw=2.35)
        anchor = .60
        level = np.rad2deg(angle(anchor, ratio))
        ax.text(anchor, level+1.35, rf"$R={ratio}$", color=color, fontsize=13,
                ha="center", va="bottom")

    marks = RADII[:2]**2
    ax.scatter(marks, np.rad2deg(angle(marks, RATIO)), color=TEAL,
               edgecolor="white", s=54, lw=1., zorder=6)
    ax.scatter([BARRIER], [0], color=INK, edgecolor="white", s=48,
               lw=.7, zorder=6, clip_on=False)
    ax.annotate(r"$E=\Phi$ 时闭合", xy=(BARRIER, 0.), xytext=(.203, 2.35),
                ha="center", va="center", color=INK, fontsize=11.5,
                arrowprops=dict(arrowstyle="->", color=INK, lw=1., shrinkB=5.))


def draw():
    plt.rcParams.update({
        "font.family": ["Microsoft YaHei", "DejaVu Sans"],
        "font.size": 12.2, "mathtext.fontset": "stix",
        "axes.labelcolor": INK, "text.color": INK, "xtick.color": GRAY,
        "ytick.color": GRAY, "axes.edgecolor": "#607986",
        "xtick.labelsize": 11., "ytick.labelsize": 11.,
        "axes.spines.right": False, "axes.spines.top": False,
        "axes.axisbelow": True, "axes.unicode_minus": False,
        "svg.fonttype": "path", "svg.hashsalt": "mirror-geometry",
    })
    fig = plt.figure(figsize=(12.5, 4.35), facecolor="white")
    left = fig.add_axes([.053, .208, .481, .68])
    right = fig.add_axes([.622, .208, .359, .68])
    velocity_plane(left)
    angular_aperture(right)
    fig.text(.054, .928, r"(a)  中面速度空间    $R=2$，$\Phi/E_0=0.09$", weight="bold", fontsize=14)
    fig.text(.620, .928, r"(b)  损失锥收缩    $\sin^2\theta_b=(1-\Phi/E)/R$", weight="bold", fontsize=14)
    DIRECTORY.mkdir(exist_ok=True, parents=True)
    fig.savefig(DIRECTORY/"geometry.png", dpi=200)
    fig.savefig(DIRECTORY/"geometry.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    draw()
