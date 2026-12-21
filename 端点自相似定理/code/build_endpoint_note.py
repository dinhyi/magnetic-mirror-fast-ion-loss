"""Render the endpoint theorem as an offline reading copy with Pandoc MathML."""
import re
import subprocess
from pathlib import Path

report = Path(__file__).resolve().parents[1] / "report"
markdown = (report / "磁镜端点定理.md").read_text(encoding="utf-8")
numbers = []


def equation(match):
    source = match.group(1)
    num = re.search(r"\\tag\{(\d+)\}", source)
    numbers.append(num[1] if num else "")
    return "$$" + re.sub(r"\\tag\{\d+\}", "", source).strip() + "$$"


markdown = re.sub(r"\$\$(.+?)\$\$", equation, markdown, flags=re.S)
args = ["pandoc", "-f", "markdown+tex_math_dollars", "-t", "html5",
        "--mathml", "--standalone", "--toc", "--toc-depth=1", "--wrap=none",
        "--metadata=toc-title:阅读目录"]
process = subprocess.run(args, input=markdown, capture_output=True, check=True, encoding="utf-8")
# Pandoc does not ship a Chinese "Abstract" string. This note has no abstract.
if process.stderr and ("Could not convert" in process.stderr or
                       "Could not load translations for zh-CN" not in process.stderr):
    raise RuntimeError(process.stderr)
html = process.stdout
html = re.sub(r"<annotation .*?</annotation>", "", html, flags=re.S)
html = html.replace("<semantics>", "").replace("</semantics>", "")
assert list(map(int,filter(None,numbers))) == list(range(1,25))
indices = iter(numbers)


def label(match):
    num = next(indices)
    eq = match.group(1)
    tag = f'<span>({num})</span>' if num else ""
    anchor = f' id="eq{num}"' if num else ""
    return f'<div class="formula"{anchor}>{eq}{tag}</div>'


html = re.sub(r'<p>(<math display="block"[^>]*>.*?</math>)</p>', label, html, flags=re.S)
assert next(indices, None) is None
style = (report / "reading.css").read_text(encoding="utf-8")
style += """
body{box-sizing:border-box;max-width:1010px;padding:2.3rem clamp(1rem,6vw,5.5rem) 5rem;}
h1.title{letter-spacing:-.02em;margin:0;font-size:clamp(1.6rem,3.5vw,2.2rem)}
h1:not(.title){font-size:1.48rem;margin-top:2.2em}h2{font-size:1.22rem}
body p{margin:.95em 0} .subtitle{color:#006961;font-size:1.09em} .date{font-size:.87em}
header{padding:1.55rem 0 1rem}nav{font-size:.88em;padding:1.1em 1.35em;background:#eef6f3}
nav h2{margin:0 0 .45em} nav ul{margin:0;padding:0;list-style:none;columns:2;column-gap:1.6em}
nav li{break-inside:avoid;margin:0 0 .35em;line-height:1.65}
nav a{text-decoration:none}nav a:hover{text-decoration:underline}
.formula{display:flex;align-items:center;gap:.6em;max-width:100%;margin:1.25em 0;overflow-x:auto}
.formula math{margin:0 auto;flex:none;padding:.35em .15em;width:max-content;overflow:visible}
.formula span{font:normal 1rem Georgia,serif;color:#49696b}
.formula:target,#eq3,#eq4,#eq23{background:#eff7f4;padding:.6em;box-sizing:border-box}
math[display=inline]{font-size:1.04em}
@media(max-width:660px){nav ul{columns:1}h1:not(.title){font-size:1.31rem}
.formula math{font-size:1em} .formula span{font-size:.85em} table{font-size:.85em}}
@media print{.formula{break-inside:avoid}body{max-width:none;padding:0}nav{break-inside:avoid}}
"""
html = re.sub(r"<style>.*?</style>", lambda _: "<style>\n"+style+"\n</style>", html, flags=re.S)
out = report / "磁镜端点定理.html"
out.write_text(html,encoding="utf-8")
print(out.name, len(numbers), "display equations", out.stat().st_size, "bytes")
