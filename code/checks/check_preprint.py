"""Check the English preprint against the archived data. No particle runs."""
import csv
import math
import re
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
DRAFT = ROOT / "report" / "arxiv"
APP = (DRAFT / "applications.tex").read_text(encoding="utf-8")
TRANSITION = (DRAFT / "transition.tex").read_text(encoding="utf-8")


def rows(file, **filters):
    with (ROOT / "data" / (file + ".csv")).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if all((row[k] if isinstance(v, str) else float(row[k])) == v
                   for k, v in filters.items()):
                yield row


def one(file, **filters):
    result, = rows(file, **filters)
    return result


def crossing(x0, x1, y0, y1):
    assert y0 > .05 > y1 and x1 > x0
    return x0 + (x1 - x0) * (y0 - .05) / (y0 - y1)


def check_tables():
    tables = re.findall(r"\\midrule(.*?)\\bottomrule", APP, flags=re.S)
    assert len(tables) == 2
    observed = [[tuple(s.strip() for s in line.replace(r"\,", "").split("&"))
                 for line in re.findall(r"^(\d.*)\\\\$", table, flags=re.M)]
                for table in tables]
    expected = [[], []]
    gains = []
    for ratio in (50, 100):
        r = one("flight/short", length_m=10, R=ratio, level=4, angular_nodes=8192,
                paths=524288, method="restart")
        gains.append(r)
        expected[0].append((str(ratio), f"{100*float(r['P_exit']):.3f}",
                            *(f"{100*float(r[k]):.5f}"
                              for k in ("K_instant", "K", "K_reduction"))))
    low, high = gains
    gain = 100 * (float(low["K"]) - float(high["K"]))
    se = 100 * math.hypot(float(low["K_se"]), float(high["K_se"]))
    entry = 100 * (float(low["K_instant"]) - float(high["K_instant"]))
    assert low["seed"] != high["seed"] and abs(gain - entry) < se
    assert rf"{gain:.5f}\pm{se:.5f}" in APP and f"{entry:.5f}" in APP
    assert f"{gain/float(low['K']):.2f}" in APP
    print(f"Gain in percentage points: {gain:.8f} +/- {se:.8f}, entry {entry:.8f}")

    seeds, at_394, roots = set(), [], []
    for file, n, j, size in (("target", 8192, 2, 786432),
                             ("target", 8192, 8, 786432),
                             ("refined", 16384, 8, 2097152)):
        losses = []
        for ratio in (39.2, 39.4):
            r = one("flight/" + file, length_m=10, R=ratio, level=j,
                    angular_nodes=n, paths=size, method="restart")
            seeds.add(r["seed"])
            assert int(r["batches"]) * 2048 == size
            k0, k, err = [float(r[key]) for key in ("K_instant", "K", "K_se")]
            assert k0 > .05 and abs(k0 - k - float(r["K_reduction"])) < 1e-14
            losses.append(k)
            expected[1].append((str(n), str(j), str(ratio),
                                *(f"{100*v:.5f}" for v in (k0, k, err))))
        roots.append(crossing(39.2, 39.4, *losses))
        at_394.append(100 * losses[1])
    assert observed == expected, (observed, expected)
    assert len(seeds) == 6 and {round(x, 2) for x in roots} == {39.28}
    spread, gap = max(at_394) - min(at_394), 5 - max(at_394)
    assert all(s in APP for s in (f"{spread:.5f}", f"{gap:.5f}", f"{roots[-1]:.2f}"))
    print("Both tables agree. Interpolations:", *(f"{x:.7f}" for x in roots))
    print(f"At R=39.4, spread {spread:.8f}, minimum margin {gap:.8f} points")
    for file, filters in (("inverse_fast_roots", dict(n=16384)),
                          ("inverse_roots", dict(n=4096, model="sphere"))):
        r = one("p1/" + file, xa=.1, target=.05, **filters)
        assert abs(float(r["K"]) - .05) < 1e-12 and f"{float(r['R']):.5f}" in APP
    lower = float(one("flight/certificate", length_m=10, R=35, energy_cells=720)["K_lower"])
    upper = float(one("manuscript/target_certificate", cells=9000)["K_sphere_upper"])
    assert lower > .050232 > .05 > .049877 > upper
    for diffusion in (0, 1):
        r = one("flight/joint_roots", length_m=10, diffusion=diffusion)
        root = crossing(*(float(r[k]) for k in ("R_lo", "R_hi", "K_lo", "K_hi")))
        assert abs(root - float(r["R_linear"])) < 1e-10 and f"{root:.2f}" in APP


def check_transition():
    """Use the same six ratios and simulation denominators as figure 2(b)."""
    sample = list(rows("flight/dt_transition_mc", level=4, length=10))
    assert len(sample) == len({r["R"] for r in sample}) == 6
    errors = [[], [], []]
    z = []
    for r in sample:
        ratio, mc = float(r["R"]), float(r["K"])
        assert int(r["paths"]) == 393216
        leading = one("flight/dt_local", R=ratio, nodes=512, length=10)
        assert abs(mc - float(leading["mc"])) < 1e-14
        models = [float(leading["leading"])]
        for mode in (0, 1):
            model = one("flight/dt_smooth", R=ratio, nodes=3200, power=3.5,
                        periodic=mode, length=10)
            models.append(float(model["K"]))
        for bucket, estimate in zip(errors, models):
            bucket.append(100 * abs(estimate/mc - 1))
        z.append(abs(models[-1] - mc) / float(r["K_se"]))
    mad = [mean(v) for v in errors]
    for value, digits in zip(mad, (2, 2, 3)):
        assert f"{value:.{digits}f}" + r"\%" in TRANSITION
    assert f"{max(z):.3f}" in TRANSITION
    print("Transition mean absolute relative deviations (%):", *mad)
    print("Largest deviation in sampling standard errors:", max(z))
    holdout = list(rows("flight/dt_holdout", level=4, length=1000, weight="K"))
    assert len(holdout) == 6
    deviation = mean(100 * abs(float(r["model"])/float(r["mc"]) - 1) for r in holdout)
    assert f"{deviation:.3f}" + r"\%" in TRANSITION
    matched = []
    for row in rows("flight/transition_predictions", T=.5, weight="K"):
        if .25 <= float(row["transition"]) <= 4:
            reg, b, b_reg, c, mc = (float(row[k]) for k in
                                    ("regular", "B", "B_regular", "C", "mc"))
            estimate = 1 / (1/reg + (b-b_reg)/c**2)
            assert abs(estimate - float(row["matched"])) < 1e-13
            matched.append(100 * abs(estimate/mc - 1))
    assert len(matched) == 22 and f"{mean(matched):.3f}" + r"\%" in TRANSITION


def check_sources():
    entry = (DRAFT / "fast-ion-loss.tex").read_text(encoding="utf-8")
    files = ["fast-ion-loss.tex"] + [s + ".tex" for s in re.findall(r"\\input\{(.*?)\}", entry)]
    text = "\n".join((DRAFT / f).read_text(encoding="utf-8") for f in files)
    files += re.findall(r"\\includegraphics\[.*?\]\{(.*?)\}", text)
    for n in (1, 2, 3):
        name = f"fig{n}.pdf"
        assert (DRAFT / name).read_bytes() == (DRAFT.parent / "jpp" / name).read_bytes()
    with ZipFile(DRAFT / "fast-ion-loss-source.zip") as package:
        assert package.testzip() is None
        assert sorted(package.namelist()) == sorted(files + ["fast-ion-loss.bbl"])
        for name in files:
            data = (DRAFT / name).read_bytes()
            assert package.read(name) == (data if name.endswith(".pdf")
                                          else data.replace(b"\r\n", b"\n"))
        bbl = package.read("fast-ion-loss.bbl").decode("utf-8")
    keys = {key.strip() for group in re.findall(r"\\cite[tp](?:\[[^\]]*\])*\{([^}]+)\}", text)
            for key in group.split(",")}
    bib = (DRAFT / "references.bib").read_text(encoding="utf-8")
    assert keys == set(re.findall(r"@\w+\{(\w+),", bib))
    assert keys == set(re.findall(r"\\bibitem\[.*?\]\{(\w+)\}", bbl, re.S))
    print(f"Archive matches sources and all {len(keys)} bibliography entries.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that checks are active.")
    check_tables()
    check_transition()
    check_sources()
