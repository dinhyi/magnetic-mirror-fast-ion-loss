# 氘氚磁镜的逃逸谱、镜比收益与精度检验

[阅读研究报告](../../report/氘氚磁镜的逃逸谱与能量收支.html)　·　[离线浏览并导出任一参数的分箱谱](../../report/氘氚磁镜参数浏览器.html)

## 取值和单位

- 共 41 个 xa 和 57 个 R。xa 为势垒参数，Phi_keV = 3500 xa²。初生能量取 3500 keV，时间单位为秒。
- 模型字段 sphere 指原文式 (10) 的球面解，flat 指印刷式 (14) 标量角度更新的连续极限，DE_raw 指式 (36) 原式，DE_monotone 指沿时间取原式留存率的运行最小值。后两行是同一个近似的两种处理。
- 比例均为小数。乘以 100 得到百分数，两份比例之差乘以 100 得到百分点。对于 DE_raw，涉及途中损失的积分保留符号，负分箱不具有概率含义。
- 初生即损失的点质量单列在 prompt。构造全体初生粒子的完整损失谱时，在 3500 keV、0 秒处另加 prompt。闭锥留存 S_end 未发生首次通过，不能并入损失谱。

## 表格

| 文件 | 内容 |
|---|---|
| [scan.csv](scan.csv) | 9348 行，每个参数点各有四行。P 与 W 为途中损失数和中面动能占全部初生数和初生动能的份额。P_all 和 W_all 分别加上 prompt。S_end 为闭锥时的留存。 |
| [spectra.npz](spectra.npz) | 全部点的 128 格损失数、动能矩、时间矩及边界，双精度。各格按慢化顺序排列。 |
| [spectra_examples.csv](spectra_examples.csv) | 19 组逐格结果，含每 keV 的损失密度、条件能谱和每秒的条件时间密度。 |
| [bands.csv](bands.csv) | 势垒 35 keV，R 为 5、50，在 140、350、1000 keV 分段。先用保形三次插值取得细网格累计量的分段端点，再相减。 |
| [model_errors.csv](model_errors.csv) | 每行一个近似处理。minus_sphere 是近似减球面，relative_error 再除以球面值。conditional_TV 是条件概率的分箱总变差，原始有符号式留空。 |
| [gains.csv](gains.csv) | 每个模型 1927 个直接翻倍对和 41 个从 5 到 50 的比较。decrease 为旧值减新值，increase 为新值减旧值。请按 xa、R_from、R_to、model 联合索引。 |
| [gain_errors.csv](gain_errors.csv) | 各近似预测的增减量减去球面预测，正数表示把该项收益估高。 |
| [cohorts.csv](cohorts.csv) | 球面解。additional_initial 为提高镜比后才初生俘获的那组粒子数。retained_new 和 drag_new 给出这一组的闭锥留存及慢化转移。old_gain 后缀对应两种镜比下均初生被困者的增量。 |
| [targets.csv](targets.csv) | xa 为 0.1，两档网格分别求根。left 和 right 为交点镜比减、加 0.01 时的指标值，目标按全体初生归一。 |
| [target_volterra.csv](target_volterra.csv) | 将球面方程反求的镜比带回 Volterra 方程验证，difference 为回代值减目标。 |
| [fixed.csv](fixed.csv) · [fixed_check.csv](fixed_check.csv) | 最优固定损失锥。err 为两个相对误差绝对值中较大者的最小值。shift 使半角正弦的平方变为初始值的 exp(−shift) 倍，新增被困区域起初为空。 |
| [grid_change.csv](grid_change.csv) | 1024×400 和 2048×800 两档扫描的变化量。max_abs_S 比较公共网格，bin 比较相同 128 格。 |
| [reference_check.csv](reference_check.csv) | 9 组、63 行。4096x1600 表示主算法加密，archive4096 表示独立网格球面或反射高斯核平直模型，volterra4096 表示球面首次逃逸积分方程。独立累计曲线未另积能量矩的字段留空。 |
| [独立对照曲线](../mirror_p0_reference.csv) · [原式求和检验](../mirror_p0_de_check.csv) | 独立算法的 129 个累计点与解析式的高阶求和复算。 |

scan.csv 中 mean_E_keV 与 mean_time_s 只统计途中逃逸者。closure_time_s 是闭锥时刻，mean_trapped_to_exit_or_closure_s 对全部初始被困者计时直至逃逸或闭锥。drag 是累计慢化转移，drag_ions 和 drag_electrons 为其两部分。residual 是闭锥余能，barrier 是逃逸粒子克服势垒的总功，terminal_kinetic 是入锥后无碰撞时的到端动能。negative_mass 是细网格负损失量绝对值之和。E_at_min_S_keV 是首次达到最低留存采样值的能量，尾部舍入到相同数值时会提前。balance_max 记录质量、能量和停留时间恒等式的最大数值残差。

## 用 Python 取一组完整数据

在项目根目录运行。数组 dP、dW、dMt_s 的维度依次是 xa、R、模型、能格。边界长度 129，动能递减，时间递增。dW 和 dMt_s 用细网格积分，保留了每个粗格内部的矩。

~~~python
import numpy as np
a = np.load("data/p0/spectra.npz")
i = np.flatnonzero(a["xa"] == 0.1)[0]
j = np.flatnonzero(a["R"] == 50)[0]
k = np.flatnonzero(a["models"] == "sphere")[0]
e = a["E_edges_keV"][i]
t = a["t_edges_s"][i]
dp, dw, dm = [a[key][i, j, k] for key in ("dP", "dW", "dMt_s")]
P, W = dp.sum(), dw.sum()
p_E = dp / P / (-np.diff(e))
p_t = dp / P / np.diff(t)
print(P, W, 3500*W/P, dm.sum()/P)
# 0.201451...  0.036739...  638.31... keV  0.40212... s
~~~

## 复算

从项目根目录运行。数值计算用 Python 3.11、NumPy 1.26.4、SciPy 1.17.1、Numba 0.63.1。表格和绘图还需 pandas 2.3.2 和 Matplotlib 3.10.6，报告由 Pandoc 生成。Numba 0.63.1 与本机另一套 NumPy 2.4.6 不兼容，需给数值脚本选用兼容版本。计算不联网。

~~~powershell
python -B code/mirror_p0_scan.py --workers 10
python -B code/mirror_p0_gain.py
python -B code/checks/mirror_p0_fixed.py
python -B code/checks/mirror_p0_reference.py
python -B code/checks/mirror_p0_de_check.py
python -B code/checks/mirror_p0_precision.py
python -B code/checks/mirror_p0_targets.py
python -B code/mirror_p0_figures.py
python -B code/mirror_p0_browser.py
python -B code/build_mirror_notes.py 氘氚磁镜的逃逸谱与能量收支
~~~

激活仓库根目录所列的环境后，可在 PowerShell 中限制线性代数库的线程数。

~~~powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
~~~

可选的离线页面检查使用本机 Chrome 与 Playwright。运行 node code/checks/mirror_p0_browser.cjs --report，检查参数切换、下载文件、公式、图片及多种屏幕宽度。
