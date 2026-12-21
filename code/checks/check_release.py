"""Check the packaged data and local documentation without changing results."""
import base64
import csv
import re
from html import unescape
from pathlib import Path
from urllib.parse import unquote, urlsplit

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
DRAFT = ROOT / "report" / "有限势垒磁镜中的快离子损失与镜比收益_中文底稿"


def check_links():
    count = 0
    broken = []
    paths = [ROOT / "README.md"]
    for folder in ("report", "data", "端点自相似定理"):
        paths.extend(p for p in (ROOT / folder).rglob("*")
                     if p.suffix in {".md", ".html"} and "code" not in p.parts)
    for page in paths:
        content = page.read_text(encoding="utf8")
        pattern = (r"\]\(([^()\n]+)\)" if page.suffix == ".md"
                   else r"""(?:href|src)=["']([^"']+)["']""")
        for ref in re.findall(pattern, content):
            if ref.startswith(("data:", "#", "http:", "https:", "mailto:")):
                continue
            raw = unquote(urlsplit(unescape(ref)).path)
            if not raw or "$" in raw or raw.startswith("{"):
                continue
            file = (page.parent / raw).resolve()
            if not file.is_relative_to(ROOT) or not file.exists():
                broken.append((str(page.relative_to(ROOT)), raw[:140]))
            count += 1
    assert not broken, broken
    print("Local document links:", count)


def check_data():
    with np.load(DATA / "p0/spectra.npz", allow_pickle=False) as records:
        assert records["xa"].shape == (41,) and records["R"].shape == (57,)
        assert len(records["models"]) == 4
        for key in ("dP", "dW", "dMt_s"):
            values = records[key]
            assert values.shape == (41, 57, 4, 128)
            assert np.isfinite(values).all()
    print("Spectra: 41 x 57 x 4 x 128")

    def read(name):
        with (DATA / "flight" / name).open(encoding="utf8", newline="") as f:
            return list(csv.DictReader(f))

    rows = [row for row in read("second_summary.csv")
            if row["source"] in {"mc_fine", "mc_return_fine"}]
    assert len(rows) == 3
    for row, length, ref in zip(sorted(rows, key=lambda r: float(r["length"])),
                                (.10, .25, .60), (2.69899860189, .113902007634, .000119882291)):
        assert float(row["length"]) == length
        assert abs(float(row["B"]) - ref) < 1e-9
        assert abs(float(row["B"]) - float(row["B_fourier"])) < 2e-10
    comparisons = read("second_compare.csv")
    assert len(comparisons) == 18
    for row in comparisons:
        observed = float(row["R"])**2 * (float(row["K_first"]) - float(row["K"]))
        assert abs(observed - float(row["deficit"])) < 1e-9
    print("Fixed-length comparison: 3 lengths, 6 mirror ratios")


def check_embedded_figures():
    text = DRAFT.with_suffix(".md").read_text(encoding="utf8")
    html = DRAFT.with_suffix(".html").read_text(encoding="utf8")
    files = re.findall(r"!\[.*?\]\(([^)]+\.png)\)", text)
    images = re.findall(r'src="data:image/png;base64,([^"]+)"', html)
    assert len(files) == len(images) == 10
    for name, data in zip(files, images):
        assert (DRAFT.parent / name).read_bytes() == base64.b64decode(data), name
    print("Embedded manuscript figures:", len(images))


if __name__ == "__main__":
    check_data()
    check_embedded_figures()
    check_links()
