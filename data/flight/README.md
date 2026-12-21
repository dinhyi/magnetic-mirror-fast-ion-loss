# 有限渡越的计算与检验

[损失锥约束、短镜长与过渡区的高阶检验](PROOF.md) 对应第 6.15、6.16 节及图 16。

[DT 过渡区、低于势垒后继续追踪及图 14、15](EXTENSION.md) 对应第 6.13、6.14 节。两个问题分别使用式 (22) 和式 (K1) 的系数。

对应[中文底稿](../../report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md)第 6 节、图 9 与附录 D 至 F。文件中概率和动能份额用 0 到 1 之间的小数表示。表格中乘 100 后为百分数，两个份额之差乘 100 后为百分点。对自由穿越计数，允许同一粒子多次贡献，计数的期望可以超过 1。

新增计算见[定理 6、7 和 8 及图 10、11](SECOND.md)与[过渡区修正、速率扩散和有限渡越联合模拟及图 12、13](JOINT.md)。联合模拟统一使用麦克斯韦背景碰撞系数。以下说明保留图 9 的原始计算口径。

## 图 9 的计算口径

- DT 算例使用式 (22)，初始速度取 12990000 米每秒，势垒 35 keV，初生动能 3500 keV。输入的长度为两个端面之间的全长。空间均匀、方向各向同性、慢化确定，散射持续到首次合格穿越或闭锥。没有模拟平滑端区、速率扩散和热化后的运动。
- 初生即在锥内只是一组初始条件。这组粒子在有限渡越下也必须实际抵达端面才算出射。P_exit 含全部初始方向，不能与原稿排除初生锥内的 P 直接比较。P_instant_total 等于原稿的 q_R + P。
- K 表示全体到端动能份额，K_parallel 只取磁场峰值处的平行分量。后缀 born 指初生在锥内，other 指初生时被困。各组份额都除以全体初生总量。parallel_ratio_other 是被困组内部的平行动能占比。reduction 为瞬时值减有限飞行值。leading 为式 (27) 的积分，free_count 为式 (26) 的相应积分。
- 第 6.5 节的表格用 [refined.csv](refined.csv) 的 level=8 行。每行 1024 或 1536 个独立组，每组 2048 个抽样。组内对初始条件的分布函数分层，并在层内随机取样。se 是组均值之间的标准差除以组数的平方根。临界镜比取 39.2 和 39.4 两点的线性插值。只有 [certificate.csv](certificate.csv) 和正文式 (23) 提供严格判别。

## 复算

从仓库根目录执行。实测环境为 Python 3.11.10、NumPy 1.26.4、SciPy 1.17.1、Numba 0.63.1、pandas 2.3.2、Matplotlib 3.10.6，中文作图用 Microsoft YaHei。最后一条构建命令另需 Pandoc。参数可调小以节约时间，复现文中数字请使用下列完整命令。证书脚本只依赖 Python 标准库。运行会重写同名计算输出。

~~~text
python code/mirror_flight.py --workers 10 --output dt.csv 5,1,2,256,restart 5,10,2,256,restart 5,100,2,256,restart 40,1,2,256,restart 40,10,2,256,restart 40,100,2,256,restart 50,1,2,256,restart 50,10,2,256,restart 50,100,2,256,restart 100,1,2,256,restart 100,10,2,256,restart 100,100,2,256,restart
python code/mirror_flight.py --workers 10 --seed 17564011 --output compare.csv 50,10,1,160,restart 50,10,4,160,restart 50,10,8,160,restart 50,100,1,160,restart 50,100,4,160,restart 50,100,8,160,restart 50,10,2,192,birth 50,100,2,192,birth 50,10000,1,64,restart 50,10000,2,64,restart 50,10000,4,64,restart
python code/mirror_flight.py --workers 10 --seed 480071 --output target.csv 35,10,2,256,restart 39,10,2,384,restart 39.2,10,2,384,restart 39.4,10,2,384,restart 39.2,10,8,384,restart 39.4,10,8,384,restart 50,10,8,640,restart 50,10,2,640,restart
python code/mirror_flight.py --workers 10 --seed 798423 --nodes 16384 --output refined.csv 39.2,10,8,1024,restart 39.4,10,8,1024,restart 5,10,8,1024,restart 50,10,2,1536,restart 50,10,8,1536,restart 50,10,16,1536,restart
python code/mirror_flight.py --workers 10 --seed 847203 --output short.csv 5,0.01,4,256,restart 5,0.1,4,256,restart 5,1,4,256,restart 5,10,4,256,restart 5,100,4,256,restart 50,0.01,4,256,restart 50,0.1,4,256,restart 50,1,4,256,restart 50,10,4,256,restart 50,100,4,256,restart 100,0.01,4,256,restart 100,0.1,4,256,restart 100,1,4,256,restart 100,10,4,256,restart 100,100,4,256,restart
python code/checks/mirror_flight_transition.py --workers 10 --groups 64
python code/checks/mirror_flight_transition.py --workers 10 --groups 64 --level 8 --seed 714643 --output transition8.csv
python code/checks/mirror_flight_transition.py --workers 10 --groups 256 --powers 4 --level 12 --seed 398863 --output transition12.csv
python code/checks/mirror_flight_certificate.py
python code/mirror_flight_results.py
python code/build_mirror_notes.py 有限势垒磁镜中的快离子损失与镜比收益_中文底稿
~~~

## 如何检查偏差

1. [dt.csv](dt.csv) 覆盖四个镜比、三个长度。[compare.csv](compare.csv) 单独改变步长，并对 10、100 米从初生直接出发。[target.csv](target.csv) 与 [refined.csv](refined.csv) 用不同随机种子和两档命中网格夹查临界镜比。每个 DT 参数组依次给出镜比、全长、细分等级、独立组数和初始抽样方法。每个文件从所列种子开始，第 j 组参数用初始种子加 100000j，再按抽样组序号递增，序号从零起。
2. restart 方法以球面 Volterra 求解的每格首触质量为权重，在时钟格的中点开始飞行，按配对差回推总损失。birth 方法从初生开始，直接统计出射，瞬时值只作对照。两个算法共用运动推进器。每步在切平面取两个正态增量再映回球面。近端面且接近锥口时以轴向距离为步进变量，强制落到下一个端面，时钟用梯形步长。离锥口远时用相对锥边角距离下界的平方限制时间步，以两个半步和 Simpson 公式更新位置，略过其间截面。后者有小概率漏检，步长检验同时收紧该限制。抽样标准误不含这些离散误差。
3. [short.csv](short.csv) 用于检验固定镜比下的平方根项。[parallel.csv](parallel.csv) 独立列出 8192 和 16384 节点的积分系数与模拟之比。图 9 左图用 16384 节点系数。数值系数由自由求解得到的首次入锥谱积分，未从飞行模拟反推。
4. [transition.csv](transition.csv)、[transition8.csv](transition8.csv) 使用另一条线性慢化轨道，q 这一列仅在这几份文件中表示 4κRl/ln R。位置均匀、方向各向同性时，自由截面穿越的方向按通量加权。均匀抽取时刻 s 和动能标记 p，乘以 Tζ(s)/(2Rκl)，在该端面反向追踪到初生，只保留此前没有合格穿越的权重。利用球面扩散相对于均匀分布可逆、正负方向对称，此法无需使用入锥谱。反向步进时锥口会扩大，故远离锥口的步长按最大可能锥口限制。图 9 右图用 level=8。两档粒子数相同、种子不同，过渡区个别点偏差超过三倍合并标准误。差别最大的 R=10000、q=0.25 处，用 [transition12.csv](transition12.csv) 再细分并增加四倍样本，总概率与理论首项之比三次依次为 1.152、1.181、1.169。只用该实验检验趋势。
5. [certificate.csv](certificate.csv) 用分段静态锥和角位移上界包围实际出射。720 格速度积分的下界用于式 (30)，360 格独立成立。末列按小数点后 10 位向下截断。上界沿用[原判别](../manuscript/target_certificate.csv)。
