# 氘氚磁镜 P1 计算与复查

[结果总览](../../report/磁镜四项验证与主要结论.html) · [理论证明](../../report/到端动能与镜比反求定理.html) · [已有研究](../../report/磁镜研究的前作与贡献边界.html) · [上阶段数据](../p0/README.md)

## 先看哪些表

- 反求镜比看 [inverse_roots.csv](inverse_roots.csv)。每个目标各有两档分辨率。低于正下限的两种近似没有根，表中不列假值。[inverse_volterra.csv](inverse_volterra.csv) 代回球面根。[inverse_certificate.csv](inverse_certificate.csv) 是分数程序外舍入和上下界的十进制展示。严格不等式由[程序](../../code/checks/mirror_p1_certificate.py)直接用整数和分数判断。
- 渐近式看 [inverse_coefficients.csv](inverse_coefficients.csv)、[inverse_approach.csv](inverse_approach.csv)、[inverse_large_R.csv](inverse_large_R.csv)。分别为系数积分、两种近似接近下限的速度、球面反求渐近律。最后一张表利用 [既有大镜比解](../mirror_large_ratio.csv)。[inverse_curves.csv](inverse_curves.csv) 只用于画图，球面只画到 R=200。
- [本征模分解](../../report/球面本征模与解析近似的误差分解.html)给出 [modes_moving.csv](modes_moving.csv) 与 [modes_fixed.csv](modes_fixed.csv) 的列名和相减次序。前者有 2337 组，后者冻结初生锥口。静态谱见 [modes_fixed_spectrum.csv](modes_fixed_spectrum.csv)。modes_check 系列依次检查直接射击、谱和、加密及尾部处理。
- [粒子模拟](../../report/球面粒子模拟与独立验证.html)中，mc 与 mc_refine 两组的 batches、summary、bins、changes、grid 分别记录批均值、汇总、分箱、配对差与网格。固定测试行 fixed=1 使用解析初态。单独的 [mc_inverse.csv](mc_inverse.csv) 和 [mc_inverse_batches.csv](mc_inverse_batches.csv) 用第三组随机数复核两处镜比。外推与不同步数的结果共享路径。
- [加速检验](../../report/Volterra加速与精度.html)中，[fast_scan.csv](fast_scan.csv) 有三档、每档 2337 行。status 非 ok 的粗网格未产生有效值。[fast_worst.csv](fast_worst.csv) 分指标给最大差。[fast_timing.csv](fast_timing.csv) 保留冷启动、预热、每次运行及中位数。其他 fast 表对应同网格对照、已知解、谱及边界检查。

各表以 0 至 1 的数表示份额，绝对差乘 100 得百分点。时间为秒，能量为 keV，耗时列名有 ms 的为毫秒。xa 为势垒能量与初生能量之比的平方根，R 为镜比。P 和 W 只计途中损失，分母分别为全部初生数和初生总动能。inverse 与 mc_inverse 文件的 K 含初生即损失并扣去势垒，对应 P0 的 terminal_kinetic。**modes 文件的整数 K 是截取的偶模数。** 两类表不要按 K 连接。可按 xa 和 R 连接同一物理参数点，再按 model 和 n 选择方法和分辨率。

## 怎样复算

在仓库根目录运行。已有 P0 的 scan.csv、spectra.npz 和大镜比解无需重算。复算会更新同名文件。本文使用 Python 3.11、NumPy 1.26.4、SciPy 1.17.1、Numba 0.63.1。绘图另用 pandas、Matplotlib 和微软雅黑。报告用 Pandoc 输出 MathML，浏览器离线读取。

~~~powershell
$py='python'
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'

# 有理数判别只需标准库。第二条计算系数、数值根与 Volterra 回代。
& $py -B -X utf8 code/checks/mirror_p1_certificate.py
& $py -B -X utf8 code/checks/mirror_p1_inverse.py
# 用 Volterra 独立求根，输出 inverse_fast_roots.csv
& $py -B -X utf8 code/checks/mirror_p1_fast_inverse.py

# 静态谱及误差分解
& $py -B -X utf8 code/mirror_p1_modes.py
& $py -B -X utf8 code/checks/mirror_p1_modes_check.py
& $py -B -X utf8 code/mirror_p1_modes_figure.py

# 三组路径与配对统计。若只想利用已保存的前两组批均值，单独运行 mc_check。
& $py -B -X utf8 code/mirror_p1_mc.py
& $py -B -X utf8 code/mirror_p1_mc.py --refine
& $py -B -X utf8 code/mirror_p1_mc_check.py
& $py -B -X utf8 code/checks/mirror_p1_mc_inverse.py

# 测速时避免同时跑其他计算
& $py -B -X utf8 code/checks/mirror_p1_fast_check.py --workers 4

# 生成反求曲线与三张图。只重画已有数据时在第一条末尾加 --redraw
& $py -B -X utf8 code/mirror_p1_figures.py
& $py -B -X utf8 code/build_mirror_notes.py 磁镜四项验证与主要结论 球面本征模与解析近似的误差分解 球面粒子模拟与独立验证 Volterra加速与精度 到端动能与镜比反求定理 磁镜研究的前作与贡献边界

# 可选，检查本机 Chrome 排版，需要 Node 和 Playwright
node code/checks/mirror_p1_documents.cjs
~~~

请先激活数值计算环境。首次调用会编译数值函数。测速表中的绝对时间会随处理器、软件和后台负载变化。
