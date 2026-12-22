"""Render the current mirror research notes with Pandoc and the local reading style."""
import base64
import re
import subprocess
import sys
from pathlib import Path

report = Path(__file__).resolve().parents[1] / "report"
article = "有限势垒磁镜中的快离子损失与镜比收益_中文主稿"


def manuscript_page(html, *, short=False):
    """Keep the article readable offline even when only the HTML is shared."""
    css = (report / "reading.css").read_text(encoding="utf-8")
    css += """
    nav {display:flex;flex-wrap:wrap;gap:.2em .98em;padding:.8em 0;
         border-block:1px solid #bdd2d2;font-size:.9rem;margin:1.6em 0}
    nav a {text-decoration:none;font-weight:600}
    nav a:hover {text-decoration:underline}
    h2 {scroll-margin-top:1.4em}
    figcaption {max-width:895px;margin:.65rem auto 2rem;text-align:left}
    header {margin-bottom:1rem}
    .toplink {position:fixed;right:.65rem;bottom:.7rem;font-size:.83rem;
              text-decoration:none;background:white;border:1px solid #bdd2d2;
              padding:.15rem .65rem;border-radius:.4rem}
    @media(max-width:1120px) {.toplink{display:none}}
    @media print {nav,.toplink{display:none}}
    """
    html = html.replace('<link rel="stylesheet" href="reading.css" />', f'<style>{css}</style>')
    sections = re.findall(r'<h2 id="([^"]+)">', html)
    captions = ("引言", "球面几何", "损失界与渐近律", "首次通过方程", "氘氚算例",
                "有限渡越", "结论", "附录 A　静态谱", "附录 B　一致展开", "附录 C　能量目标",
                "附录 D　过渡律", "附录 E　平行动能", "附录 F　端面下界", "附录 G　二阶系数",
                "附录 H　飞行修正", "附录 I　周期损失锥",
                "附录 J　过渡区计算", "附录 K　联合碰撞模型",
                "附录 L　逐时系数与返回历史", "附录 M　再次越过势垒",
                "附录 N　锥约束与短镜长", "附录 O　过渡区误差证明", "文献", "复算")
    if short:
        captions = ("引言", "首次出射", "镜比收益", "过渡区方程", "氘氚算例", "结论", "文献", "证明与数据")
    entries = list(zip(sections, captions, strict=True))
    details = dict(re.findall(r'<h3 id="([^"]+)">(6\.(?:[789]|1[0-6]))　', html))
    shortcuts = {"6.7": "二阶展开", "6.8": "粒子检验", "6.9": "实际与规则检查", "6.10": "高 q 展开",
                 "6.11": "有限镜比校准", "6.12": "速率扩散与飞行",
                 "6.13": "DT 过渡区", "6.14": "低能停止条件",
                 "6.15": "角散射与损失上界", "6.16": "过渡区一致精度"}
    entries[6:6] = [(key, shortcuts[num]) for key, num in details.items()]
    links = ''.join(f'<a href="#{key}">{caption}</a>' for key, caption in entries)
    nav = '<nav id="contents" aria-label="章节导航">' + links + '</nav>'
    html = html.replace('<h2 ', nav + '\n<h2 ', 1)
    html = html.replace('</body>', '<a class="toplink" href="#contents">返回目录 ↑</a></body>')

    def embed(match):
        image = (report / match.group(1)).read_bytes()
        return 'src="data:image/png;base64,' + base64.b64encode(image).decode('ascii') + '"'

    return re.sub(r'src="(\.\./fig/[^"]+\.png)"', embed, html)


names = ("提高镜比的收益定理", "二阶展开的独立检验", "移动损失锥的首次逃逸积分方程", "镜比与慢化损失的有限参数检验",
         "氘氚磁镜的逃逸谱与能量收支", "磁镜四项验证与主要结论",
         "球面本征模与解析近似的误差分解", "球面粒子模拟与独立验证",
         "Volterra加速与精度", "到端动能与镜比反求定理", "磁镜研究的前作与贡献边界",
         "定理12的证明审计", "定理4和定理6的证明审计",
         "Li论文的几何漂移与磁镜损失复核", "有限势垒磁镜中的快离子损失与镜比收益_中文底稿", article)
for name in names:
    if len(sys.argv)>1 and name not in sys.argv[1:]:
        continue
    source = (report / (name+".md")).read_text(encoding="utf-8")
    if source.startswith("# "):
        title, body = source.split("\n", 1)
        source = "---\ntitle: "+title[2:]+"\nlang: zh-CN\n---\n"+body
    for other in names:
        source = source.replace("]("+other+".md)", "]("+other+".html)")
    label = "主稿 Markdown" if name == article else "推导源稿"
    source += "\n\n[研究目录](README.md) · ["+label+"]("+name+".md)\n"
    proc = subprocess.run(["pandoc", "-f", "markdown+tex_math_dollars+pipe_tables",
                           "-t", "html5", "--mathml", "--standalone", "--wrap=none",
                           "--css=reading.css"], cwd=report, input=source, encoding="utf8",
                          capture_output=True, check=True)
    if "Could not convert" in proc.stderr:
        raise RuntimeError(proc.stderr)
    html = re.sub(r"<annotation .*?</annotation>", "", proc.stdout, flags=re.S)
    html = html.replace("<semantics>", "").replace("</semantics>", "")
    html = html.replace("</head>", """<style>
    body{overflow-wrap:break-word}
    p:has(>math[display="block"]){overflow-x:auto}
    math[display="block"]{width:max-content;margin:.55em auto;overflow:visible}
    h2{font-size:1.32rem;margin-top:2.3em}
    table{max-width:100%}
    </style></head>""")
    assert html.count("<math ") >= source.count("$$")//2
    if name.endswith("_中文底稿"):
        audit = "定理4与定理5查重_从磁镜寿命到首次出射"
        if (report / (audit+".html")).exists():
            html = html.replace('href="'+audit+'.md"', 'href="'+audit+'.html"')
        html = manuscript_page(html)
    elif name == article:
        html = manuscript_page(html, short=True)
    (report/(name+".html")).write_text(html, encoding="utf8")
    print(name, html.count("<math "), "formulas")
