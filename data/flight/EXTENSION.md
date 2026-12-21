# DT 过渡区与低能停止条件

对应[中文底稿](../../report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)第 6.13、6.14 节和附录 L、M。以下命令在仓库根目录运行，依赖见 [requirements.txt](../../requirements.txt)。已保存全部原始输入和汇总，重新作图可直接从第 3 步开始。需要重算时按顺序执行，脚本会覆盖同名输出。

## 1　高镜比下的 DT 检验

本组使用式 (22) 的确定性慢化与每米散射率。全长为 10 米的六个镜比从一百万到三亿。另一组保持 Rl 和每个时刻的 q 不变，将全长扩大百倍，镜比缩小百倍。这是数值检验的参数选择。10 米、R=40 的有速率扩散算例见第 2 步。

```shell
python code/checks/mirror_dt_transition_mc.py --workers 5
python code/mirror_dt_local.py
python code/checks/mirror_dt_smooth.py
python code/checks/mirror_dt_holdout.py
```

- [dt_transition_mc.csv](dt_transition_mc.csv) 以到端动能加权，逆向采样实际穿越。K_free 统计所有合格穿越，K 只保留首次，K_se 为独立组均值的标准误。level=2、4 分别为每个镜比 128、384 组，每组 1024 条轨迹。参数表、随机种子与轨迹数随结果保存。
- [dt_local.csv](dt_local.csv) 的 global_two 用全轨道的 C、B，local 和 clipped 分别用式 (L3) 的初始对数平滑与截零，bin1 至 bin64 逐次细分时间段。每段先积累相应的两个系数，再取分式。相同积分节点下细分前后的单调性由程序核对。逐时公式的定理针对精确的自由核。
- [dt_smooth.csv](dt_smooth.csv) 中 periodic=1 表示使用周期解，0 表示将式 (L4) 的 δ 置零。主网格取 nodes=3200、power=3.5。rel_pct 为 100 倍的有符号相对偏差，z 为以模拟标准误为单位的偏差。求解器仅为本组 q≥0.11 的参数范围实现，未用它代替工程镜比下的联合飞行。
- [dt_holdout.csv](dt_holdout.csv) 用新的独立轨迹检验 1000 米算例。P 为总出射比例，K 为到端动能份额。model 和 coarse 是 3200 和 1600 格的式 (L2) 解，mc、se 则是该行指定步长的反向实际穿越结果。两种权重使用独立抽样。
- [smooth_linear.csv](smooth_linear.csv) 来自第 3 步的线性慢化检验，复用 [clock_pairs.csv](clock_pairs.csv)。model 和 model_regular 的区别仅在于保留或去掉实际飞行的指数修正。gap_ratio 是两个模型系数之差除以独立算得的实际与规则检查系数之差。

## 2　速率回升和再次越过势垒

本组沿用[联合碰撞计算](JOINT.md)的式 (K1)、(K2)、全长 10 米和势垒 35 keV。x_stop 只改变停止统计的位置。主比较的 x_stop=0.075、0.05 对应 19.6875、8.75 keV。作为基准的 35 keV 初次到达结果已在 joint_one.csv、joint_zero.csv、joint_target.csv 中保存。

```shell
python code/checks/mirror_return_flux.py
python code/mirror_reopen.py --case base
python code/mirror_reopen.py --case fine
python code/mirror_reopen.py --case check
python code/mirror_reopen.py --case roots
python code/checks/mirror_return_detail.py
python code/mirror_return_bounds.py
```

- [return_flux.csv](return_flux.csv) 汇总主对照的 16 个首次入锥解，P 排除初生锥内方向，P_total 包括全部初生方向。adj_minus_back 为同一离散算子与后向求解的差。[return_flux](return_flux/) 保存这些参数和加密参数的入锥速率节点、无条件质量与单列的初生锥内概率。
- [return_base.csv](return_base.csv)、[return_fine.csv](return_fine.csv)、[return_check.csv](return_check.csv)、[return_roots.csv](return_roots.csv) 分别为主计算、网格对照、从初生直接模拟、镜比加密。[return_detail.csv](return_detail.csv) 追加停止能量和交点加密。各表 P 与 K 均以全体初生为分母，后缀 _instant 为首次入锥，_se 为一个抽样标准误。balance 检查净能量变化，未出射者在这个诊断量中取终值 x_stop²−0.01，其实际出射收益 K 始终为零。
- [return_bounds.csv](return_bounds.csv) 的 lam 为式 (M1) 系数，c 为切点归一化能量，H_at_d 为触及势垒后继续跟踪时的单粒子增量上界。K_upper 用式 (M3)，joint_slack 为式 (M2) 左边。source=original 的行来自 35 keV 主网格。第 6.14 节表格采用相同的 n=1200、N=16，35 keV 的对应行取 [joint_one.csv](joint_one.csv)。
- [return_brackets.csv](return_brackets.csv) 在镜比 40.2、40.4 之间插值求 5% 交点，另在停止速率 0.09、0.09125 之间求出射粒子数相等的停止能量。x0、x1 使用插值的实际横坐标，分别是镜比或 keV。各交点为数值估计。联合上界的推导与依赖网格和抽样的两个数值基准分开报告。

## 3　图表与复核

```shell
python code/mirror_extension_results.py
python code/build_mirror_notes.py 有限势垒磁镜中的快离子损失与镜比收益_中文底稿
python code/checks/check_release.py
```

[图 14](../../fig/manuscript/dt_memory.png) 比较过渡区方法及第二组镜长。[图 15](../../fig/manuscript/return_threshold.png) 比较 R=40 下粒子数与动能对低能停止条件的敏感性。图 15 的连线只是邻近取样点的连线。
