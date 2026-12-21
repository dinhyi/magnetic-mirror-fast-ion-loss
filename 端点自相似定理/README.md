# 端点自相似定理

这里保存了损失锥闭合前的局部谱形、证明稿、数值检验和相关的弱能量扩散计算。归档日期为 2026 年 12 月 14 日。按当时版本保留共用程序和数据，便于以后单独复算。主线计算不依赖本目录。

**先读 [磁镜端点定理](report/磁镜端点定理.html)**。这份稿子讨论确定性慢化、首次入锥即吸收的球面方程，包含主阶、第一项修正和两个可检验的精确解。[推导源稿](report/磁镜端点定理.md) 便于继续改写。早期记录里的“候选”或“待证明”反映写作当时的进度。

## 按内容查找

| 内容 | 说明与程序 | 数据或图 |
|---|---|---|
| 首项与修正项 | [修正项检验](code/mirror_endpoint_correction.py) · [原版对数网格求解器](code/mirror_ratio_check.py) | [修正项与外推值](data/mirror_endpoint_correction.csv) · [含端点斜率和窄能窗的完整表](data/mirror_ratio_check.csv) |
| 初态、镜比与收敛 | [移动边界程序](code/mirror_endpoint.py) | [数值表](data/mirror_endpoint.csv) |
| 球面与平直角度的比较 | [首达时间早期推导](report/mirror.html) · [程序](code/mirror_first_passage.py) | [斜率](data/mirror_slope_comparison.csv) · [能量矩](data/mirror_energy_budget.csv) |
| 弱能量扩散 | [早期选题记录](report/index.html) · [局部问题](code/mirror_diffusion.py) · [有限能区](code/mirror_global.py) | [局部结果](data/mirror_diffusion.csv) · [有限能区结果](data/mirror_global.csv) |
| 当时的物理判断 | [带低能段交互图的原版讲解，第七节](report/磁镜能留住多少α粒子.html#tip) · [有限参数检验，第四节](report/镜比与慢化损失的有限参数检验.md) | [镜比扫描](fig/mirror_ratio_comparison.png) · [原交互图截图](fig/排版检查/mirrorguide-shape.png) |

## 复算

以本文件所在的《端点自相似定理》为工作目录。四个子目录分别放程序、图、数据和文档。使用 Python、NumPy、SciPy、mpmath。重建阅读版还需要 Pandoc，绘图需要 Matplotlib。下面各行可单独使用，执行时会写入归档内的相应结果。

~~~powershell
python -B code/mirror_endpoint.py --help
python -B code/mirror_endpoint_correction.py
python -B code/mirror_first_passage.py
python -B code/mirror_ratio_check.py
python -B code/mirror_diffusion.py
python -B code/mirror_global.py --help
python -B code/build_endpoint_note.py
python -B code/mirror_guide_src/build.py
~~~

其中两条带 --help 的命令先列出输出选项，供保留原表、另存试算时使用。归档版与主线版的 mirror_ratio_check.py 输出字段不同，复算修正项时请使用本目录内配套的版本。
