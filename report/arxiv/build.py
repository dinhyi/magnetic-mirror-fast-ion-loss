"""Build the preprint, then rebuild the exact stand-alone archive offline."""
import os
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
NAME = "fast-ion-loss"
DATE = datetime(2026, 12, 25, tzinfo=timezone.utc)
ENV = dict(os.environ, SOURCE_DATE_EPOCH=str(int(DATE.timestamp())),
           FORCE_SOURCE_DATE="1")
TEX = (NAME, "physics", "transition", "applications", "statements",
       "proof1", "proof2", "proof3", "gains", "corollary")
INPUTS = [f"{s}.tex" for s in TEX] + [f"fig{n}.pdf" for n in (1, 2, 3)]
PDF = NAME + ".pdf"
ZIP = NAME + "-source.zip"
BBL = NAME + ".bbl"


def run(folder, *command):
    result = subprocess.run(command, cwd=folder, env=ENV, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT)
    output = result.stdout.decode("utf-8", "replace")
    if result.returncode or ("bibtex" in command and "Warning--" in output):
        raise SystemExit(f"{folder}\n{output[-3000:]}")


def compile_pdf(folder, bibtex):
    latex = ("pdflatex", "-no-shell-escape", "-halt-on-error",
             "-file-line-error", "-interaction=nonstopmode", NAME + ".tex")
    run(folder, *latex)
    if bibtex:
        run(folder, "bibtex", NAME)
    for attempt in range(4):
        run(folder, *latex)
        log = (folder / (NAME + ".log")).read_text(encoding="utf-8", errors="replace")
        if attempt >= 1 and "Rerun" not in log and "undefined" not in log:
            break
    problems = [line for line in log.splitlines()
                if re.search(r"Warning:|Overfull |Missing character:|pdfTeX warning", line)]
    if problems:
        raise SystemExit(f"{folder}\n" + "\n".join(problems))
    print(next(line for line in log.splitlines() if "Output written on" in line))


def main():
    work = HERE / "_build" / uuid4().hex
    first, second = work / "from-bib", work / "from-zip"
    for path in (first, second):
        path.mkdir(parents=True)
    print("Build directory:", work, flush=True)
    for name in INPUTS + ["references.bib"]:
        # Normalise line endings, including on Windows autocrlf checkouts.
        data = (HERE / name).read_bytes()
        if not name.endswith(".pdf"):
            data = data.replace(b"\r\n", b"\n")
        (first / name).write_bytes(data)
    compile_pdf(first, bibtex=True)
    members = INPUTS + [BBL]
    with ZipFile(work / ZIP, "w") as archive:
        for name in members:
            info = ZipInfo(name, DATE.timetuple()[:6])
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            data = (first / name).read_bytes()
            if name == BBL:
                data = data.replace(b"\r\n", b"\n")
            archive.writestr(info, data, compress_type=ZIP_DEFLATED)
    with ZipFile(work / ZIP) as archive:
        if archive.namelist() != members or archive.testzip() is not None:
            raise SystemExit("Source archive failed integrity check")
        archive.extractall(second)
    compile_pdf(second, bibtex=False)
    if (first / PDF).read_bytes() != (second / PDF).read_bytes():
        raise SystemExit("The two PDFs differ. Inspect the build directories.")
    for output in (second / PDF, work / ZIP):
        shutil.copyfile(output, HERE / output.name)
    print(f"Verified {len(members)} archive files and byte-identical PDFs.")


if __name__ == "__main__":
    main()
