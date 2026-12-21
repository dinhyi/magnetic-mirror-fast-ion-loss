"""Re-solve the DT targets with the Volterra kernel; compare with the angular grid."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "p1"
sys.path.insert(0, str(ROOT / "code"))
from mirror_p1_fast import prepare, terminal_kinetic


def compare():
    with (DATA / "inverse_roots.csv").open(encoding="utf8") as source:
        reference = {float(r["target"]): float(r["R"]) for r in csv.DictReader(source)
                     if r["model"] == "sphere" and int(r["n"]) == 4096}
    assert len(reference) == 5
    previous = {}
    for n in (4096, 8192, 16384):
        grid = prepare(0.1, n)
        for target, reference_ratio in reference.items():
            ratio = grid.ratio_for_kinetic(target, 32., 450.)
            result = grid.solve(ratio)
            kinetic = terminal_kinetic(result)
            assert abs(kinetic - target) < 1.e-10
            difference = ratio - reference_ratio
            assert abs(difference) < previous.get(target, 0.02)
            previous[target] = abs(difference)
            yield dict(xa=grid.xa, n=n, target=target, R=ratio, K=kinetic,
                       angle_R=reference_ratio, delta_R=difference)


if __name__ == "__main__":
    rows = list(compare())
    with (DATA / "inverse_fast_roots.csv").open("w", encoding="utf8", newline="") as dst:
        writer = csv.DictWriter(dst, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(*[r for r in rows if r["target"] == .03], sep="\n")
