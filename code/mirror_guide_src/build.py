"""Build a self-contained Chinese reading guide with native MathML."""
import csv
import json
import re
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
base = here.parents[1]
source = (here/'read.html').read_text(encoding='utf-8')
with (base/'data'/'mirror_ratio_check.csv').open(encoding='utf-8') as fp:
    rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(fp) if row['n']=='960']
assert len(rows)==9
with (base/'data'/'mirror_volterra_bands.csv').open(encoding='utf-8') as fp:
    bands = [r for r in csv.DictReader(fp) if float(r['xa'])==0.1 and r['n']=='4096']
for row in rows:
    if row['xa']!=0.1:
        continue
    subset = [b for b in bands if float(b['R'])==row['R']]
    row['bands'] = [{k:float(b[k]) for k in ('P','W','E_high_keV','E_low_keV')} for b in subset]
    assert len(subset)==4
    for k in ('P','W'):
        assert abs(sum(b[k] for b in row['bands'])-row[k+'_sphere'])<1e-5
pattern = re.compile(r'\$\$[^\$]+\$\$|\$[^\$\n]+\$')
equations = list(dict.fromkeys(pattern.findall(source)))
pandoc = subprocess.run(['pandoc','-f','markdown+tex_math_dollars','-t','html5',
                         '--mathml','--wrap=none'],input='\n\n'.join(equations),
                        capture_output=True, encoding='utf-8',check=True)
if pandoc.stderr:
    raise RuntimeError(pandoc.stderr)
math = re.findall(r'<math\b.*?</math>',pandoc.stdout,flags=re.S)
assert len(math)==len(equations),(len(math),len(equations))
render = {}
for tex,tag in zip(equations,math):
    tag = re.sub('<annotation .*?</annotation>', '', tag,flags=re.S)
    tag = tag.replace('<semantics>','').replace('</semantics>','')
    render[tex] = f'<div class="equation">{tag}</div>' if tex.startswith('$$') else tag
source = pattern.sub(lambda m:render[m[0]], source)
source = source.replace('@@CSS@@',(here/'style.css').read_text(encoding='utf-8'))
source = source.replace('@@JS@@',(here/'demo.js').read_text(encoding='utf-8'))
source = source.replace('@@DATA@@',json.dumps(rows,separators=(',',':')))
source = source.replace('@@ARTICLE@@','https://w3.pppl.gov/~fisch/fischpapers/2025/MesaDame.spectrum.PLA2025.pdf')
assert '@@' not in source
out = base/'report'/'磁镜能留住多少α粒子.html'
out.write_text(source, encoding='utf-8')
print(out, out.stat().st_size,'bytes,',len(render),'distinct formulas')
