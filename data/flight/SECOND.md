# 固定镜长下的二阶项与图 10

对应[中文底稿第 6.7、6.8 节和附录 G](../../report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)。所有长度均为相邻端面间距。主表使用无量纲线性慢化轨道，右图使用 10 米氘氚算例。两组长度不能直接换算。

## 只重画图和重算外推

在仓库根目录下运行。输入为本目录已有 CSV，程序会重新生成 [second_summary.csv](second_summary.csv) 和 [图 10](../../fig/manuscript/second.png)。需要 Python、NumPy、SciPy、pandas、Matplotlib，重新追踪粒子还需要 Numba。作图沿用原稿的 Microsoft YaHei。

```powershell
python code/mirror_second_results.py
```

## 从头生成数据

各命令顺序执行，最后一步读取此前生成的所有表。下面固定随机种子、每组批次数与步长，单次重跑会重写对应 CSV。每个镜比用独立种子。傅里叶算法里有许多小矩阵，建议单线程运行线性代数库。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
python code/mirror_second_fourier.py
python code/checks/mirror_second_laplace.py
python code/checks/mirror_second_laplace.py --small
python code/checks/mirror_second_mc.py --batches 384 --dt .005
python code/checks/mirror_second_mc.py --batches 1536 --dt .005 --tilt 6.25 --seed 734928 --output second_mc_return.csv
python code/checks/mirror_second_mc.py --batches 2592 --dt .0025 --seed 739034 --output second_mc_fine.csv
python code/checks/mirror_second_mc.py --batches 2592 --dt .0025 --tilt 6.25 --seed 387916 --output second_mc_return_fine.csv
python code/checks/mirror_second_mc.py --batches 3072 --dt .00125 --tilt 7.5 --seed 892353 --output second_mc_return_check.csv
python code/mirror_second_dt.py --workers 8 --batches 256 --level 2
python code/mirror_second_dt.py --workers 8 --batches 384 --level 4 --seed 1209537 --output second_dt_fine.csv
python code/mirror_second_results.py
```

## 数据怎么读

- [按瞬时能量代入长时寿命的对照](second_compare.csv) 由作图程序同步生成。K_loc 以第 6.2 节的逐时代换为出射率，K_h4 用定理 4 的主项作为出射率。两者从留存率 1 开始积分。K_first 和 K_second 是定理 6 的一项、两项近似，K 是粒子结果。

- [傅里叶计算](second_fourier.csv) 和 [拉普拉斯反演](second_laplace.csv) 各有三档。动能系数分别是 B_energy 和 B，粒子数系数分别是 B_number 和 P2。same_sign 和 opposite_sign 区分展开直线上的方向，same_section 表示净位移为零。B_raw、P2_raw 保留反演未加修正的值。pair_slope_energy 仅反映两次穿越的角平均随镜比倒数的变化，求完整三阶系数还需要三次穿越。
- [短间距反演](second_laplace_small.csv) 有两档，B_finite_part 是 $8l^2B_l/D_w-\ln(1/l)$。B_predicted_limit 用角热核直接计算。[短镜长近似](second_small_length.csv) 使用式 (33)，nodes 是每层 Gauss 积分阶数，log_slope 是 $D_w/8$。只需该表可运行 `python code/mirror_second_dt.py --ratios`。
- [普通逆向轨迹](second_mc.csv)、[加密](second_mc_fine.csv) 的不同长度共享同一批随机方向。0.60 的主表使用[稀有返回](second_mc_return.csv)的[加密档](second_mc_return_fine.csv)，另有[改变漂移并再减半步长](second_mc_return_check.csv)。线性算例每批 2048 条。deficit 是 $R^2(C_l/R-K_{R,l})$，pair 是 $R^2 M_2$，overlap 是两者之差。P_ 前缀表示单位权重。K 和 P 由精确首项减去模拟扣除量还原。
- [DT 轨迹](second_dt.csv) 和[加密档](second_dt_fine.csv) 的每批轨迹数为 1024。B_short 来自式 (33)，图 10 右图按此数归一。用独立样本比较 level 2 和 4 的步长与远离锥口时的跳步控制。实际扣除量和成对计数取自相同轨迹，两个量的误差相关。
- 汇总表的 quad 是六个镜比的加权二次外推，linear 是从 64 到 512 四个镜比的加权线性外推。以 $16/R$ 为自变量。权重是各点批均值方差的倒数。se 是抽样标准误，chi2 是加权残差平方和。拟合截距没有强制等于理论值。离散误差、外推偏差和短镜长公式截断误差均未包括在标准误内。

主表三个长度的动能系数为 2.69899860、0.113902008、0.000119882291。两种确定性计算在这三点的最大绝对差为 $1.81\times10^{-12}$ 以内。傅里叶与拉普拉斯算法都使用勒让德基，逆向粒子法不使用这一离散。图 10 的 DT 部分检验极限与系数量级，临界镜比的复算仍用[有限渡越原表](README.md)。

## 图 11、短镜长修正和高 q 周期解

在仓库根目录按以下顺序复算。第一条命令会重算两个分辨率的完整截面和、布朗桥局部检验及 10 米估值。只核验已保存的结果可直接运行最后一条。

```bash
python code/checks/mirror_clock_correction.py
python code/checks/periodic_cone.py
python code/mirror_clock_figure.py
python code/checks/check_release.py
```

- [完整截面和](clock_pairs.csv) 中 B 是实际飞行，B_regular 是初相均匀、锥内以轴向速度绝对值接受的规则检查。weight 为 energy 时用到端动能，number 时计数。该表取 $\kappa=1$，D 等于式 (34) 的 $D_w^*$。difference 是实际减规则，scaled 是 $-48l(B_l-\widetilde B_l)/D_w^*$，finite_slope 是式 (H6) 中实际飞行的 $(8l^2B_l-\mathcal F_l)/(lD_w)$。两档参数依次为勒让德维数 236、266，空间模数 76、88，频率数 1850、2070。检查最短间距时要单独检验差值收敛。
- [同极短程密度差](clock_bridges.csv) 在相同的 262144 条二维布朗桥上取 64、128、256 等分。scaled 是附录 H.5 的配对样本均值除以 $D_w^*/12$，se 为一个抽样标准误，difference_to_fine 和 paired_se 为相对最细网格的配对差和标准误。variable_energy 取 $1/\kappa=1.5-s$。桥的种子为 731043，起点采样用 731044。余弦和共轭势对角度平方展开到十次，沿每条离散桥检验球冠范围和换元残差。这一检验只计算直达密度的跳量。
- [10 米 DT 估值](clock_dt.csv) 中 change 只取 $-D_w^*/(48l)$，relative 除以式 (33) 的短镜长近似。此比值不能用作有限镜比的出射能量误差。
- [周期损失锥](periodic_cone.csv) 中 eta 是前 80 步直接使用贝塞尔核、尾部取 8 次展开的 32 点求积，power 采用 16 点求积和 41 次幂级数。direct4 和 direct7 分别以普通半径 4 和 7 为远场匹配点，直接求解一个周期的传播和清除。lower 和 upper 是定理 8 的界，scaled_3 是 $q^3(\eta-\eta_2)$。大 $q$ 下该列放大浮点相消误差。表中的差值用于数值检验，定理中的界由附录 I 证明。
