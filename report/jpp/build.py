"""Build the English JPP draft from this directory with pdfLaTeX and BibTeX."""
import argparse
import hashlib
import io
from pathlib import Path
import re
import shutil
import subprocess
from urllib.request import urlopen
import zipfile

HERE = Path(__file__).resolve().parent
WORK = HERE / "_build"
ZIP = "https://www.cambridge.org/core/services/aop-file-manager/file/623c8882f3ca9481720413c8"
SHA = "5c1cec3591d563501100278c6ee9f5614aaab5010a88048e2e9f1dfb69c58a27"
JOB = "fast-ion-loss"


def prepare(template):
    WORK.mkdir(exist_ok=True)
    cache = WORK / "template.zip"
    if template is not None:
        data = template.read_bytes()
    elif cache.exists():
        data = cache.read_bytes()
    else:
        with urlopen(ZIP, timeout=60) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Template differs from the verified Cambridge archive. "
                         "Check the version before updating the digest.")
    if not cache.exists() or template is not None:
        cache.write_bytes(data)
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for name in ("jpp.cls", "jpp.bst", "upmath.sty"):
            source, = [p for p in archive.namelist() if p.endswith("/" + name)]
            (WORK / name).write_bytes(archive.read(source))
    for pattern in ("*.tex", "*.bib", "fig[123].pdf"):
        for path in HERE.glob(pattern):
            shutil.copyfile(path, WORK / path.name)


def run(*args):
    result = subprocess.run(args, cwd=WORK, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    log = result.stdout.decode("utf-8", errors="replace")
    if result.returncode:
        print(log[-3000:])
        raise SystemExit(result.returncode)
    return log


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template", type=Path, help="Local Cambridge template ZIP")
    prepare(parser.parse_args().template)
    tex = ("pdflatex", "-interaction=nonstopmode", "-halt-on-error",
           "-file-line-error", "-no-shell-escape", JOB+".tex")
    run(*tex)
    print(run("bibtex", JOB).strip())
    for _ in range(4):
        console = run(*tex)
        if not re.search(r"Rerun to get|run LaTeX again|undefined (references|citations)",
                         console, re.I):
            break
    log = (WORK / (JOB+".log")).read_text(encoding="utf8", errors="replace")
    problems = [s for s in log.splitlines() if re.search(
        r"undefined (citations|references)|multiply defined|Overfull \\[hv]box|"
        r"Missing character|Rerun to get|destination with the same identifier", s, re.I)]
    if problems:
        raise SystemExit("\n".join(problems))
    pdf = HERE / (JOB+".pdf")
    shutil.copyfile(WORK / pdf.name, pdf)
    print(f"Created {pdf.name} ({pdf.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
