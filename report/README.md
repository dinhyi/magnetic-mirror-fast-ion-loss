# 研究资料目录

## 磁镜主线

**中文论文底稿**　[有限势垒磁镜中快离子的球面扩散、首次逃逸与镜比收益](有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md) · [网页阅读版](有限势垒磁镜中的快离子损失与镜比收益_中文底稿.html) · [5% 目标的严格判别](../data/manuscript/target_certificate.csv)

**有限渡越与固定镜长二阶展开**　[图 9 和端面损失](../data/flight/README.md) · [图 10 和二阶系数](../data/flight/SECOND.md) · [与已有寿命公式对照](定理4与定理5查重_从磁镜寿命到首次出射.md)

**Li 全文复核**　[论文、代码与原始计数对照](Li论文的几何漂移与磁镜损失复核.html) · [复算数据](../data/p1/li_comparison.csv) · [三种漂移的极限](../data/p1/li_limits.csv)

**四项 P1 结果**　[提高镜比，能把到端动能压到 3% 吗？](磁镜四项验证与主要结论.html) · [理论证明](到端动能与镜比反求定理.html) · [前作与贡献边界](磁镜研究的前作与贡献边界.html)

[精确本征模与 WKB 误差](球面本征模与解析近似的误差分解.html) · [独立粒子模拟](球面粒子模拟与独立验证.html) · [Volterra 加速与精度](Volterra加速与精度.html) · [数据和复算](../data/p1/README.md)

**氘氚磁镜的三项 P0 结果**　[完整报告](氘氚磁镜的逃逸谱与能量收支.html) · [参数浏览器和谱下载](氘氚磁镜参数浏览器.html) · [源稿](氘氚磁镜的逃逸谱与能量收支.md) · [数据字典及复算](../data/p0/README.md)

在 2337 组参数上比较球面、平直角度与原文解析式。报告给出能量和时间分布、提高镜比带来的分组收益、给定端部动能目标所需的镜比和独立数值检验。

**提高镜比，能减少多少快离子损失和动能损失？** 先看[交互讲解](磁镜能留住多少α粒子.html)，第七节可以比较不同能段的贡献。

[原论文](https://w3.pppl.gov/~fisch/fischpapers/2025/MesaDame.spectrum.PLA2025.pdf) · [研究定位笔记](原文/磁镜球面几何修正与研究定位笔记.md)

| 问题 | 研究记录 | 程序和数据 |
|---|---|---|
| 球面几何如何影响首次逃逸 | [几何漂移与路径比较证明](mirror.html) | [角度求解器](../code/mirror_operator.py) · [能量矩](../data/mirror_energy_budget.csv) |
| 有限镜比下哪些损失率可以排除 | [有限上界与大镜比首项](镜比与慢化损失的有限参数检验.html) | [上界复核](../code/mirror_loss_bound.py) · [三模型数据](../data/mirror_ratio_check.csv) · [对比图](../fig/mirror_ratio_comparison.png) |
| 提高镜比固定倍数，收益怎样衰减 | [一致展开与收益定理](提高镜比的收益定理.html) | [证明源稿](提高镜比的收益定理.md) · [大镜比数值检验](../data/mirror_large_ratio.csv) |
| 固定锥能否兼顾粒子和动能损失 | [误差下限、四组参数与文献核查](二阶展开的独立检验.html) | [检验源稿](二阶展开的独立检验.md) · [拟合结果](../data/mirror_fixed_fit.csv) · [独立对照](../data/mirror_fixed_spectrum.csv) |
| 如何在有限镜比下求逃逸能谱 | [首次逃逸积分方程、分能段收益与误差检验](移动损失锥的首次逃逸积分方程.html) | [求解器](../code/mirror_volterra.py) · [九组复算](../data/mirror_volterra.csv) · [分能段](../data/mirror_volterra_bands.csv) · [逐格能谱](../data/mirror_volterra_spectrum.csv) |
| 算法的精度与速度 | [连续解检验](../code/checks/mirror_volterra_check.py) · [单点计时](../code/checks/mirror_timing.py) | [独立检验表](../data/mirror_volterra_check.csv) · [计时原始数据](../data/mirror_timing.csv) |

## 另存的备选方向

[端点自相似定理 · 归档目录](../端点自相似定理/README.md) 保存证明、局部谱形、弱能量扩散和原版交互图。《原文》研究定位笔记第五节对应的斜率和窄能窗数据在[归档版镜比表](../端点自相似定理/data/mirror_ratio_check.csv)。主线复算与归档互不依赖。

## 复算

从项目根目录运行。代码位于 code，表格写入 data，图写入 fig，阅读版写入 report。已有阅读版可离线打开。下面命令会更新对应结果。

~~~powershell
python -B code/figures.py
python -B code/mirror_first_passage.py
python -B code/mirror_ratio_check.py
python -B code/mirror_loss_bound.py
python -B code/mirror_volterra.py
python -B code/checks/mirror_volterra_check.py
python -B code/checks/mirror_timing.py
python -B code/checks/mirror_large_ratio.py
python -B code/checks/mirror_coefficients.py
python -B code/checks/mirror_fixed_fit.py
python -B code/checks/mirror_fixed_spectrum.py
python -B code/checks/mirror_ratio_figures.py
python -B code/build_mirror_notes.py
python -B code/mirror_guide_src/build.py
~~~

部分早期脚本采用 NumPy 2.4.6。复算主文请使用[仓库根目录的环境](../README.md)。积分方程程序使用 scipy.special.legendre_p_all。绘图需要 Matplotlib，重建阅读版需要 Pandoc。重新计时会覆盖本次机器的计时表。
