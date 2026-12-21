# 过渡区与速率扩散联合计算的复算说明

对应[中文底稿](../../report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)第 6.11、6.12 节和附录 J、K。两个问题分别用线性慢化检验轨道与 DT 实际单位算例。后者直接模拟端面穿越，无需套用线性轨道上的精度。以下从仓库根目录执行，使用 Python 3、NumPy、SciPy、Numba、pandas 和 Matplotlib。生成图片需要可用中文字体。随机轨迹按组指定种子，线程数可按机器调整，同一组内各间距或各能段共用轨迹。

## 1　线性慢化与过渡区

```shell
python code/checks/mirror_transition_mc.py --workers 6 --coarse 512 --fine 1280
python code/mirror_transition.py
```

复用[二阶系数与短镜长复算说明](SECOND.md)中的 [clock_pairs.csv](clock_pairs.csv)、[second_compare.csv](second_compare.csv)，以及[原有检验](README.md)的 [transition8.csv](transition8.csv)、[transition12.csv](transition12.csv)。当前仓库包含这些输入。

- [transition_mc.csv](transition_mc.csv) 为反向实际穿越的模拟。每档 6 个镜比、6 个间距，level 为 1、2 时最大步长分别为 0.0025、0.00125。每个镜比的六个间距复用同一批路径。P 和 P_total 均为全体初生中的总出射比例，K 为越过势垒后带走的动能占初生总动能的份额。后缀 _se 为一个抽样标准误，不计步长误差。
- [transition_predictions.csv](transition_predictions.csv) 使用细档，按 weight 的 K、P 分列成行。transition 为 4Rl/ln R。leading 是定理 4 首项，local 是逐时替入寿命并乘留存因子，hazard 是首项也乘留存因子。free 为 C/R，raw 为定理 6 二阶截断，pade 为式 (J1) 左式。regular 是求出全部规则检查，regular_coarse 是低阶求积。matched 用式 (J1) 右式，short 将系数差换成定理 7 的短镜长首项。
- [transition_errors.csv](transition_errors.csv) 为按轨道、区域、权重和算法汇总的相对偏差百分数，逐点等权。region 为 transition 时取 0.25 至 4，含边界。T=0.5 是正文 22 点，T=0.25 是[另 12 点](transition_large.csv)，后者用式 (H6) 估算 B。另有 [18 点较长间距对照](transition_long.csv)，直接与第 6.8 节已有动能模拟比较。

## 2　统一碰撞系数与全长 10 米飞行

所有联合计算使用文献 [3] 式 (7)、表 1 和 [4] 表 5.1 的密度，时间单位按附录 K.1 换算。首次降至 35 keV 停止，速率上端 x=1.2 反射。在维持相同拖曳与角散射的条件下，开关同时控制速率扩散和它产生的漂移。这里只包含均匀直段与薄端区。图 9 的高能近似另见 [README.md](README.md)。

### 首次入锥与模拟

```shell
python code/checks/mirror_hit_flux.py
python code/checks/mirror_hit_target.py
python code/mirror_joint.py --output joint_zero.csv --seed 932014 --workers 8 40,0,4096,8,6144 50,0,4096,8,3072 39,0,4096,8,2048 41,0,4096,8,2048 5,0,4096,8,2048 40,0,4096,16,3072 40,0,4096,8,256,1
python code/mirror_joint.py --output joint_one.csv --seed 2877014 --workers 9 40,1,800,8,6144 50,1,800,8,3072 39,1,800,8,2048 41,1,800,8,2048 5,1,800,8,2048 40,1,1200,16,4096 40,1,800,8,512,1
python code/mirror_joint.py --output joint_coarse.csv --seed 662001 --workers 5 40,0,2048,2,384 50,0,2048,2,384 5,0,2048,2,384 40,1,400,2,384 50,1,400,2,384 5,1,400,2,384 40,1,800,2,1024 40,1,800,8,1024,0,10,0 40,1,800,16,2048
python code/mirror_joint.py --output joint_target.csv --seed 4721005 --workers 8 39.5,0,4096,8,1536 39.7,0,4096,8,1536 39.8,0,4096,8,1024 39.9,0,4096,8,1024 40,0,4096,24,4096 40,1,1600,24,4096 40.1,1,1200,8,3072 40.2,1,1200,8,3072 40.35,1,1200,8,1024 40.45,1,1200,8,1024
python code/mirror_joint.py --output joint_check.csv --seed 6922712 --workers 6 40,1,800,16,768,1 40,0,4096,16,384,1 40,1,800,8,3072,0,10,0
python code/checks/mirror_joint_bands.py
```

每个逗号分隔的算例依次给出镜比、速率扩散开关、入锥求解网格、飞行步长等级、1024 条轨迹为一组的组数。后三个可选项为从初生直接模拟的开关、全长（米）、步内布朗桥下端检测开关，缺省为 0、10、1。每个命令内的算例顺序参与随机种子的分配。首次运行需编译，最高速率网格需要求解约 127 万个内部节点的稀疏系统。

- [首次入锥核验](hit_flux_checks.csv)和[临界镜比加密](hit_flux_target.csv)中，P 只计初生被困后入锥，P_total 包括初生锥内组。[入锥分布目录](hit_flux/)中的压缩文件保存速率节点 x_hit、相应的无条件概率质量 masses 及单列的初生锥内概率 prompt。速率扩散关闭时联合模拟改用确定性慢化下的移动锥有限体积解。
- [joint_zero.csv](joint_zero.csv) 和 [joint_one.csv](joint_one.csv) 各自前 5 行为主网格。两文件及其余 joint 文件中的 P 均计全部初始方向，K 为减去势垒后的总出射动能份额。P_instant、K_instant 按首次入锥计算，P、K 按实际穿越计算，K_parallel 为出射时的平行动能份额。数值均用 0 到 1 的份额表示，乘 100 对应百分数，差值乘 100 对应百分点。
- restart 从入锥继续模拟，birth 从初生直接推进。upward_fraction 和 positive_part 分别给出出射动能高于起始可用动能的概率及超出部分的期望，分母均取全体初生。两种方法的起点分别为入锥和初生，故这两列不能直接互比。K_balance 沿途积累动能的条件平均变化，balance_check 为 K 减 K_balance。这个收支核验复用相同路径，含有限步弱修正与最后一步近似。
- [joint_coarse.csv](joint_coarse.csv) 和 [joint_check.csv](joint_check.csv) 用于加密、直接从初生跟踪和关闭步内检测的对照。[joint_target.csv](joint_target.csv) 含 5% 两侧的额外镜比点和 R=40 最细档。[joint_bands.csv](joint_bands.csv) 重放主网格和最细网格的 R=40 轨迹，low 为低于 50 keV 取 1、至 150 keV 线性降到 0 的权重，high 为余量。脚本核对两组之和是否还原原始 P 和 K。

### 汇总、作图与检查

```shell
python code/mirror_joint_results.py
python code/build_mirror_notes.py 有限势垒磁镜中的快离子损失与镜比收益_中文底稿
python code/checks/check_release.py
```

[四组对照](joint_contrast.csv)中的 speed_at_10m 是有扩散减无扩散，transit_off 与 transit_on 都是实际出射减去首次入锥，interaction 是后者减前者，interaction_se 仅合并独立抽样方差。[临界镜比](joint_roots.csv) 中 length_m=0 表示首次入锥，R_linear 为 R_lo 和 R_hi 之间按 K 线性插值的交点。区间不是严格误差包围。[图 12](../../fig/manuscript/transition.png) 与[图 13](../../fig/manuscript/joint.png) 由同一程序输出。
