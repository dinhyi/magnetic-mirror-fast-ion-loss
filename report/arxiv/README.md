# Fast-ion escape from magnetic mirrors with a finite potential barrier

[阅读英文 PDF](fast-ion-loss.pdf) · [独立 LaTeX 源码包](fast-ion-loss-source.zip) · [主文件](fast-ion-loss.tex) · [参考文献库](references.bib) · [JPP 版](../jpp/README.md)

**Qiu Rui** · 中国科学技术大学核科学技术学院 · [apollonius@mail.ustc.edu.cn](mailto:apollonius@mail.ustc.edu.cn)

这份独立英文预印本已由作者确认署名、单位、联系方式以及主要结论和证明，尚未提交 arXiv 或期刊。正文、附录、图表和参考文献都在同一份 PDF 内。第 13 页说明了生成式 AI 参与推导、计算、查阅文献、写作和制图的范围。

## 阅读顺序

从第 3 页的散射时间变换和第 4 页的图 1 开始。同一条轨迹在展开坐标的第 2 和第 3 个端面之间首次入锥，到第 3 个端面时已经离开锥内，因而反射。到第 4 个端面时再次满足角度条件，这才逃逸。第 5 个端面的灰色圆圈表示让粒子继续自由运动时多算的一次机会。全文的三个定理都在处理这种重复计数。

| 问题 | 本版正文 | 本版证明 | 中文底稿和 JPP 稿 |
|---|---|---|---|
| 镜长固定时，首项之后减去多少重复计数？ | 定理 1，式 (6) | 附录 A，含共用的穿越计数恒等式和二阶系数算法 | 定理 6 |
| 从短镜到长镜，怎样在一个公式中描述累计出射？ | 定理 2，式 (8) | 附录 B | 定理 4 |
| 两个损失都估得很准，为什么差值仍可能失准？ | 命题 1，§3.3 | 正文给出反例，附录 D 推导入锥收益及短飞行条件 | §3.3 的反例 |
| 过渡区保留返回历史后，累计分布能精确到什么程度？ | 定理 3，式 (10) | 附录 C，附录 E 讨论周期清除与下一阶修正 | 定理 12 |

第 13 页有证明导读。核对时可并看[中文主稿](../有限势垒磁镜中的快离子损失与镜比收益_中文主稿.md)、[中文底稿](../有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)、[原定理 4 与 6 审计](../定理4和定理6的证明审计.md)和[原定理 12 审计](../定理12的证明审计.md)。旧稿和脚本中的编号保留原样。

## 哪些结论已有先例

这版引言和 §4.3 把端面判据、过渡尺度和本文计算的量分开讨论。以下是最直接的对读位置，全部 20 条文献见[文献库](references.bib)。

| 对读位置 | 前人结果与本文的关系 |
|---|---|
| [Santarius 与 Callen](https://doi.org/10.1063/1.864235)、[Mesa Dame 等](https://doi.org/10.1016/j.physleta.2025.130631)、[Li 的学位论文](https://theses-dissertations.princeton.edu/entities/publication/9a6df67a-165d-4373-ac7b-30a89e038db8) | 分别涉及能量沉积、慢化时移动的吸收边界、角扩散几何和速率扩散。本文固定球面散射，比较两个停止时刻。§5.3 将速率扩散单列为敏感性检验。 |
| [Kotel'nikov 等，论文集第 309 页起](https://info.fusion.ciemat.es/IAEA/IAEA_1984_VOL2.pdf#page=327)、[Malyshkin 与 Kulsrud，式 (1) 至 (6) 及 (B8)](https://arxiv.org/pdf/astro-ph/0006073) | 端面判断和含对数的过渡尺度已有先例。本文以均匀初生群体为起点，在有限慢化时段求首次出射分布和能量。§4.3 将寿命插值逐时用作局部逃逸率，这是本文构造的对照。由此产生的对数二阶项不能归于原文的所有本征值计算。 |
| [Cohn 与 Kulsrud，式 (33) 至 (37)](https://articles.adsabs.harvard.edu/pdf/1978ApJ...226.1087C#page=9)、[Vasiliev 与 Merritt，§4.1](https://arxiv.org/pdf/1301.3150#page=10)、[Broggi，图 3](https://arxiv.org/pdf/2411.04178#page=8) | 周期清除、单次飞行散射强度和总通量过渡之间的差别都有前人研究。本文将局部问题的解用于随方向变化的实际过端时刻。比较常数项时，改用以锥边为原点的对数会使截距改变 $-\ln q$。 |
| [球面布朗运动的时间约定](https://arxiv.org/pdf/1811.12107#page=3)、[穿越计数](https://doi.org/10.1103/PhysRevE.73.031108)、[一般 Kac–Rice 公式](https://arxiv.org/pdf/2304.07424)、[球面热核](https://arxiv.org/pdf/1802.09385) | §2.1 指明生成元的二倍时间约定。附录 A 针对速度与方向相关的运动，从均匀初始位置直接推导穿越计数，再处理短时间返回。 |
| [Hairer 讲义](https://www.hairer.org/notes/Malliavin.pdf)、[Hairer 的证明](https://www.hairer.org/papers/hormander.pdf)、[Friz 与 Hairer](https://www.hairer.org/notes/RoughPaths.pdf)、[Stepanow，式 (10) 至 (14)](https://arxiv.org/pdf/cond-mat/0306149#page=5) | 附录 A 和 C 写明密度估计用到的分部积分、局部化和支撑定理。附录 A.8 说明方向和轴向位移传播子的勒让德展开与半柔性聚合物计算的联系。 |

## 如何看第 11 页的两张表

表中的能量分母是全体初生粒子的总动能，分子是出射时穿过势垒所携带的平行与垂直动能之和。§5.1 和 §5.2 取 3.5 MeV 初生能量、35 keV 势垒、10 m 两端间距和确定性慢化。

- **翻倍收益**取 [short.csv](../../data/flight/short.csv) 中两个镜比相同分辨率的结果。镜比从 50 提高到 100，出射动能降低 1.170266 个百分点，抽样标准误为 0.000430 个百分点。首次入锥给出 1.170234 个百分点，两处飞行修正几乎抵消。
- **5% 上限**只看单个镜比。取 [target.csv](../../data/flight/target.csv) 和 [refined.csv](../../data/flight/refined.csv) 的六组未舍入数据。$N$ 是入锥时间网格节点数，$J$ 是飞行步进的分辨率参数。每个镜比使用不同随机种子。下表最后一列在该行两个出射值之间线性插值。

| $N$ | $J$ | 每个镜比的续算轨迹数 | 出射动能占比，$R=39.2$ | 出射动能占比，$R=39.4$ | 估计的临界镜比 |
|---:|---:|---:|---:|---:|---:|
| 8192 | 2 | 786432 | 5.00513% | 4.99202% | 39.27826 |
| 8192 | 8 | 786432 | 5.00497% | 4.99223% | 39.27807 |
| 16384 | 8 | 2097152 | 5.00497% | 4.99252% | 39.27981 |

$R=39.4$ 时，首次入锥预测 5.00851%，三档首次出射结果全部低于 5%。三档结果相差至多 0.000504 个百分点，离 5% 最近的一档仍有 0.007477 个百分点的余量。首次入锥单独求根得到 [39.53355](../../data/p1/inverse_fast_roots.csv)，[有限体积法](../../data/p1/inverse_roots.csv)得到 39.53350。

39.28 是数值估计。三档对照同时改变了随机种子，不能把三者的离散程度当作离散化误差上界。可独立核查的较宽界来自 $R=35$ 的[出射下界](../../data/flight/certificate.csv)和 $R=50$ 的[入锥上界](../../data/manuscript/target_certificate.csv)。§5.3 改用同一套完整碰撞系数后，关闭和开启速率扩散分别得到 39.61 与 40.14。比较扩散效应时应使用这一对数值。

## 重编与复算

从[源码包](fast-ion-loss-source.zip)解压到空目录即可重编。压缩包根目录有 10 个 TeX 文件、3 幅矢量 PDF 图和处理好的 `fast-ion-loss.bbl`。连续运行以下命令三次以解析全部引用。无需仓库数据、JPP 模板、BibTeX 或 Python。

```sh
pdflatex -no-shell-escape -halt-on-error fast-ion-loss.tex
```

从完整仓库更新文献或核查数据时，在仓库根目录运行以下两条命令。使用 Python 3 标准库及带 pdfLaTeX、BibTeX 的 TeX 发行版，本次验证环境为 TeX Live 2024。

```sh
python report/arxiv/build.py
python code/checks/check_preprint.py
```

[构建脚本](build.py)先用文献库编译，再解压新包到另一空目录，仅用包内材料重编。它检查编译警告和文件完整性，要求两份 PDF 逐字节相同才更新成果。[数据检查](../../code/checks/check_preprint.py)从归档结果核对两张表、临界镜比、过渡区偏差和参考文献键。所有这些步骤都无需重新运行大样本粒子模拟。

| 结果 | 计算与核查入口 |
|---|---|
| 图 1、2、3 | [英文绘图脚本](../../code/jpp_figures.py)复用种子 118 和归档数据。脚本默认输出到 JPP 目录。两版使用相同图件。 |
| 图 2a 和附录 A.8 | [二阶系数](../../data/flight/SECOND.md)和[外推结果](../../data/flight/second_summary.csv)。选择 `mc_fine` 和镜长 0.10。 |
| 图 2b 和 §4.3 | [六个反向模拟点](../../data/flight/dt_transition_mc.csv)、[首项](../../data/flight/dt_local.csv)、[积分方程](../../data/flight/dt_smooth.csv)、[1000 米检验](../../data/flight/dt_holdout.csv)和[规则检查修正](../../data/flight/transition_predictions.csv)。最大偏差由未舍入数据算得 1.134821 个抽样标准误，本版写为 1.135。 |
| 图 3 和表 1、2 | [飞行模拟方法、输入与运行命令](../../data/flight/README.md)。 |
| 速率扩散及停止条件 | [统一碰撞系数](../../data/flight/JOINT.md)和[继续跟踪到更低能量](../../data/flight/EXTENSION.md)。 |

安装[项目依赖](../../requirements.txt)后可执行以下扩展检查。第一条加 `--symbolic` 时还需 SymPy。

```sh
python code/checks/audit_theorems4_6.py --symbolic
python code/checks/audit_theorem12.py
python code/checks/check_release.py
```

## 公开前的记录

本版本地测试覆盖源文件、编译结果和已有数据。尚未在 arXiv 服务端编译或提交审核。若决定发布，建议主分类为 `physics.plasm-ph`。提交前由作者选择分发许可，按当时的 [TeX 文件说明](https://info.arxiv.org/help/submit_tex.html)、[提交指南](https://info.arxiv.org/help/submit.html)和[审核说明](https://info.arxiv.org/help/moderation/index.html)核对元数据与最终预览。
