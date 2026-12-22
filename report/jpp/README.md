# Fast-ion escape from magnetic mirrors with a finite potential barrier

**英文研究初稿，尚未投稿。** [直接看 PDF](fast-ion-loss.pdf) · [LaTeX 入口](fast-ion-loss.tex) · [参考文献](references.bib) · [图表的英文文字说明](accessibility.md)

这篇文章追问的是，粒子进入损失锥之后，飞到端面之前还有机会散射回来。这段飞行对提高镜比的收益有多大影响？

先看第 3 页图 1，再对照第 9–10 页的两张表。10 米氘氚算例中，镜比从 50 提高到 100，两个镜比下的飞行修正几乎相消，算出的能量收益相差约 0.00003 个百分点。把问题换成“带走的动能能否低于初生总动能的 5%”，在镜比 39.4 处，同一项修正就改变了答案。第 5 页解释了为什么不能把第一组数字中的相消当成普遍规律。

## 中英文对读

正文按[中文主稿](../有限势垒磁镜中的快离子损失与镜比收益_中文主稿.md)的六节组织。定理编号沿用[中文底稿](../有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)，正文依次讨论定理 6、4、12，便于先理解固定镜长，再看不同镜长如何过渡。PDF 的书签按证明主题命名。

| 阅读位置 | 主要内容 | 英文源码 |
|---|---|---|
| 第 1–5 页，§§ 1–3 | 初生角分布、首次入锥和首次出射、能量收支、镜比收益反例 | [physics.tex](physics.tex) |
| 第 5–8 页，§ 4 | 标量 Volterra 方程、误差界和粒子检验 | [transition.tex](transition.tex) |
| 第 8–11 页，§§ 5–6 | 氘氚算例、5% 判别、速率扩散和物理适用范围 | [applications.tex](applications.tex) |
| 第 11 页起，附录 A | 定理 4，式 (8)。对所有正镜长和时间截断一致的首项。对应底稿附录 D | [proof4.tex](proof4.tex) |
| 第 16 页起，附录 B | 定理 6，式 (6)。固定镜长二阶项、密度估计、严格正性。第 22 页给出系数算法。对应底稿附录 G | [proof6.tex](proof6.tex) |
| 第 23 页起，附录 C | 定理 12，式 (10)。过渡区内累积分布的一致误差。涵盖底稿附录 O.1–O.6 所需的局部密度与逆算子估计 | [proof12.tex](proof12.tex) |
| 第 30 页起，附录 D | 首次入锥的两项展开和极短飞行下的翻倍收益 | [gains.tex](gains.tex) |
| 第 33 页起，附录 E | 周期移除问题的归一化、首项遗漏的对数和周期修正的贡献 | [corollary.tex](corollary.tex) |

审读时可并列打开[定理 4、6 审计](../定理4和定理6的证明审计.md)和[定理 12 审计](../定理12的证明审计.md)。三条定理采用给定的确定性慢化轨道。第 5.3 节改变了碰撞模型，用数值试验检查速率扩散的影响。式 (10) 控制连续方程的累积分布，不能直接用作逐点能谱或离散网格的误差界。

## JPP 投稿核对表

2026 年 12 月 22 日按 Cambridge 官网核对。本文按 *Journal of Plasma Physics* 的 Research Article 准备。以下区分本次公开草稿的处理与将来送审要做的事。

| 项目 | 期刊做法和本稿状态 |
|---|---|
| 栏目与篇幅 | [作者指南](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions)列有普通研究论文。较早的[官方写作指南](https://www.cambridge.org/core/services/aop-file-manager/file/5c2e25e78298584a6eca5c5e/JPP-Guidelines-for-authors-and-submission-template-2020.pdf)建议单段摘要不超过 250 词，普通论文强调简洁，没有统一页数上限。本稿摘要约 200 词，正文至第 11 页，证明和文献与正文合为 35 页。送审前按当时的在线要求再核对篇幅。 |
| 初投 | [稿件准备](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/preparing-your-materials)推荐使用 [JPP 官方 LaTeX 压缩包](https://www.cambridge.org/core/services/aop-file-manager/file/623c8882f3ca9481720413c8)。本稿使用其中的 `jpp.cls` 和 `jpp.bst`。初投主文件为嵌图 PDF，源码留待暂定接收后提供。 |
| 入口和关键词 | 按[在线投稿说明](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/submitting-your-materials)通过 ScholarOne 提交。关键词在系统选，不写入稿件。可考虑 Plasma confinement、Fusion Plasma 和 Plasma simulation。本次未在投稿系统建立稿件。 |
| 署名与评审 | JPP 采用[单匿名评审](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/journal-policies/publishing-ethics)，审稿人能看到作者姓名。公开稿的标题栏只标明研究草稿，替换了模板内的审理状态和日期占位文字。投稿时须按实际贡献确定署名、单位、通讯邮箱和作者顺序，所有通讯作者须关联 [ORCID](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/preparing-your-materials)。 |
| 数学、图表与可访问性 | [格式说明](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/preparing-your-materials)要求首次使用时定义符号，图、表按出现顺序编号并在正文引用。图注置于图下。图件优先用 PDF、EPS 或 TIFF。本稿用 Times 系列字体和数学字形重画了三幅矢量图。另备[三幅图和两张表的英文描述](accessibility.md)，供填写可访问性材料时核对。 |
| 声明 | [稿件准备](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/preparing-your-materials)要求主文件包含涵盖全体作者的利益冲突声明。[第 11 页的声明](statements.tex)保留资助和利益冲突待确认状态。署名人须逐项确认，不能把未知信息填成“无”。 |
| 数据和补充文件 | 期刊鼓励共享数据并推荐 Zenodo。文中链接到[本次英文整理前的计算版本](https://github.com/dinhyi/magnetic-mirror-fast-ion-loss/tree/3d0939c4fdbc12c37ca74cd1cd72c3bea54caae5)。三条证明均在主 PDF 内。若另交补充文件，[投稿说明](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/submitting-your-materials)规定每个文件有独立标题和说明，单件不超过 10 MB。 |
| 公开版本与费用 | [预印本政策说明](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/preparing-your-materials)列明了个人网站、机构库和预印本档案等情形。这里保留带版本记录的 GitHub 工作稿，正式投稿时说明已有公开版本，核对最新政策。JPP 为全开放获取期刊，需按通讯作者所在机构核查[协议、费用和减免资格](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/fees-and-pricing)。 |
| 暂定接收后 | [出版流程](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/publication-process-after-acceptance)要求提供最终主文件，并把 LaTeX 源文件、文献和各图打成一个 ZIP 或 TAR，指定为制作文件。正式排版前恢复期刊标题栏，移除草稿标识并核对所有公式、图件与声明。 |

### AI 的参与和作者审读

[期刊的 AI 规则](https://www.cambridge.org/core/journals/journal-of-plasma-physics/information/author-instructions/preparing-your-materials)要求人类作者能为论文的准确性、完整性和原创性负责。AI 不具备作者资格。仅写一条使用声明，不能代替作者本人的科学判断。

本项目的 AI 工作涉及数学推导、证明检查、数值实现、结果分析、文献检索、中文稿整理、英文改写和作图代码。英文稿在方法、致谢和图注分别说明了这些用途。送审前需要由署名人逐项核查关键推导和实现、核对原始文献、确认输入材料的使用权限，并据记录补齐各阶段的工具版本、日期、访问方式和复现所必需的提示。当前稿件没有代作者作出这些确认。

## 从数据找到图表

| 稿中结果 | 归档输入和复算方法 |
|---|---|
| 图 1 | [轨迹生成器](../../code/mirror_article.py)使用种子 118，散射时间步长 0.00002。特意选取能同时展示入锥、反射、出射和重复计数的单条示例路径。 |
| 图 2a、附录 B.7 | [逐镜比结果](../../data/flight/second_compare.csv)、[外推](../../data/flight/second_summary.csv)、[傅里叶法](../../data/flight/second_fourier.csv)、[拉普拉斯法](../../data/flight/second_laplace.csv)和[复算步骤](../../data/flight/SECOND.md)。无量纲镜长取 0.10。 |
| 图 2b、§ 4.3 | [首项](../../data/flight/dt_local.csv)、[反向轨迹](../../data/flight/dt_transition_mc.csv)、[积分方程](../../data/flight/dt_smooth.csv)、[1000 米检验](../../data/flight/dt_holdout.csv)和[过渡区复算](../../data/flight/EXTENSION.md)。图中纵轴为相对模拟值的有符号偏差。正文对六点的绝对偏差取等权平均。 |
| 图 3、表 1 | 图 3a 按 § 5.1 的系数求交点。图 3b 和表 1 取 [short.csv](../../data/flight/short.csv) 的 `level=4`。表 1 另取 `length_m=10`。损失和收益均以全体初生的总动能归一化。 |
| 表 2、§ 5.2 | [refined.csv](../../data/flight/refined.csv) 的 `level=8`，由镜比 39.2 和 39.4 的未舍入出射值内插得 39.28。首次入锥的 39.53355 和 39.53350 分别由[积分方程](../../data/p1/inverse_fast_roots.csv)和[有限体积法](../../data/p1/inverse_roots.csv)单独求根。 |
| § 5.3、附录 E | [统一碰撞系数与有限渡越](../../data/flight/JOINT.md)、[低能停止条件](../../data/flight/EXTENSION.md)、[过渡区修正的数值核查](../../data/flight/PROOF.md)。 |

## 重新编译

在仓库根目录运行。已有图件随稿提供。编译只依赖 Python 3 标准库和包含 pdfLaTeX、BibTeX 的 TeX 发行版，本次用 TeX Live 2024。

```shell
python report/jpp/build.py
```

[编译脚本](build.py)首次运行下载 Cambridge 原版模板，校验 SHA-256 后把所需文件放在本地 `report/jpp/_build/`。模板按原授权获取，不在此处重新分发。离线时可以给出已下载的原始 ZIP 路径。

```shell
python report/jpp/build.py --template path/to/template.zip
```

若模板版本更新导致校验失败，先比较官网压缩包、类文件和标题栏格式。脚本在引用收敛且没有越界公式等错误后更新 `fast-ion-loss.pdf`。只读稿件无需安装任何依赖。

需要重画图或复核归档结果时，使用[项目依赖](../../requirements.txt)。下面的命令不重跑大样本粒子模拟。第一条会更新三幅图，最后一条重新编译。定理 4 和 6 的脚本还可在安装 SymPy 后加 `--symbolic` 复核五项恒等式。

```shell
python code/jpp_figures.py
python code/checks/audit_theorems4_6.py
python code/checks/audit_theorem12.py
python code/checks/check_release.py
python report/jpp/build.py
```
