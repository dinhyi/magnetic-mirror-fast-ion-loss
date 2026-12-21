# 损失锥对动能的约束与过渡区误差

对应[中文底稿](../../report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)第 6.15、6.16 节，附录 N、O 及[图 16](../../fig/manuscript/log_order.png)。在仓库根目录按下面的顺序运行，依赖见 [requirements.txt](../../requirements.txt)。仓库已有输入和输出，重新运行会覆盖对应结果。

```shell
python code/checks/mirror_cone_penalty.py
python code/checks/mirror_phase_bound.py
python code/checks/mirror_short_flight.py
python code/checks/mirror_short_scan.py
python code/checks/mirror_log_order.py
python code/checks/mirror_energy_frontier.py
python code/checks/check_release.py
```

## 定理 10 和 11，速率可以回升

沿用[低能停止条件](EXTENSION.md)的碰撞系数和初生能量。表中 G 或 P 为出射数除以初生数，K 是越过势垒后的总动能除以初生总动能。乘以 100 才是百分数，后缀 pp 表示百分点。下列浮点结果不含区间认证。

- [cone_penalty.csv](cone_penalty.csv) 由[损失锥程序](../../code/checks/mirror_cone_penalty.py)生成。R_min 是两个规则都遵守的最低镜比。speed_keV 是速率界。cone_keV 和 ode_keV 分别使用式 (N3) 中的导数下界和数值导数。two_slope_keV 另列用上下两个比较斜率所得的较松值。每种停止条件检查五个最低镜比。代码同时检查两档常微分方程容差、界面导数和锥外生成元。
- [energy_frontier.csv](energy_frontier.csv) 由[最优曲线与图 16](../../code/checks/mirror_energy_frontier.py)生成。按 [return_bounds.csv](return_bounds.csv) 每一行的最终出射比例 P 反求式 (N2) 的 c。upper_linear、upper_no_count、upper_curve 分别用式 (M1)、式 (M3)、给定 P 的最优速率界。c_keV 是能量阈值，price_keV 是支持直线系数乘以初生动能。
- [phase_bound.csv](phase_bound.csv) 由[按飞行路程求半群](../../code/checks/mirror_phase_bound.py)生成。固定 [入锥分布](return_flux/) 为 1200 格，再改变速率网格与时间步。K_phase 为式 (N4)，reduction 为相对式 (M3) 的绝对减少量。部分点用稀疏矩阵指数独立核对时间推进。1 千米、10 千米两组计算的是上界。
- [short_flight.csv](short_flight.csv) 由[短镜长程序](../../code/checks/mirror_short_flight.py)生成。每次重建[入锥方程](../../code/checks/mirror_return_flux.py)并复用一次矩阵分解。G、K、joint 分别对应入锥减去实际出射的粒子数、动能、式 (M1) 联合量。parallel 则为实际出射平行动能减去初生锥内零阶项。single 是取最近格点的系数，coef 是两点外推，pred 是系数乘以镜长平方根，obs 是已有飞行模拟的差值，relative 为 pred/obs−1。镜比 40、41、50 的模拟依次取 [fine](return_fine.csv)、[detail](return_detail.csv)、[base](return_base.csv)。三档预测网格共享各自同一组飞行数据。每组只有 10 米一个长度，比较的是首项在这个长度的偏差。
- [short_scan.csv](short_scan.csv) 来自[独立多镜长模拟](../../code/checks/mirror_short_scan.py)。镜比 40，停止能量 8.75 keV，五种镜长，两种步长，直接从 1200 格首次入锥分布抽样。每颗粒子复用原飞行推进器，扣掉本粒子的初生平行动能零阶值再求平均。observed 是实际变化量，scaled 除以镜长平方根，ratio 再除以理论系数。ratio_se 为分组抽样标准误，不含网格误差。每一行均记录种子起点，组号从零起。
- 速率积分和入锥网格沿用原计算的上端反射，式 (N5) 证明使用无上端反射的自由扩散。

## 定理 12，速率按给定轨道下降

[定理 12 的证明审计](../../report/定理12的证明审计.md)逐行核对附录 O。只复核 O.8 时，在仓库根目录运行 `python -B code/checks/audit_theorem12.py`。该程序独立计算四个理论系数，从已有的方程结果反推系数，并按镜比和间距核对 22 个粒子模拟点。它不会重跑粒子模拟或改写数据。

[对数阶程序](../../code/checks/mirror_log_order.py)调用[式 (L2) 求解器](../../code/checks/mirror_dt_smooth.py)的线性慢化选项，使用附录 O.8 的轨道。默认调用仍走原来的 DT 轨道。程序在 q 大于 1000 时按式 (35) 截至二次逆幂，其余使用周期函数插值。定理 12 的全阶比较针对精确周期解及连续方程。

- [log_order.csv](log_order.csv) 中 L 为镜比的自然对数，c=Rl/L。A、B、C、D 用独立高斯求积计算。full 和 off 分别保留和关闭周期修正，leading 和 second 是定理 4 首项和式 (O13) 的两阶积分。measured_C 从 full 减去首项后乘以 L 的平方再减 B ln L，measured_D 把 full−off 乘以 L 的立方。图 16 取 1800 格的 K，delta_ratio 是 measured_D 除以 D。大 L 用于检验展开，未对应实际装置。
- [linear_memory.csv](linear_memory.csv) 将两档网格与 [22 个已有粒子模拟点](transition_mc.csv)比较。mc、se 来自细档模拟，rel_pct 是 100 倍有符号相对偏差。这个对照与图 14 的 DT 轨道分开统计。

改动底稿后，用 `python code/build_mirror_notes.py 有限势垒磁镜中的快离子损失与镜比收益_中文底稿` 重建嵌图网页，再运行最后一条检查命令。
