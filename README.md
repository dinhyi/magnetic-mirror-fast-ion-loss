# 有限势垒磁镜中的快离子损失与镜比收益

**提高磁镜比，能让多少快离子留到慢化结束，又能让多少动能转移给背景等离子体？**

本仓库保存中文研究底稿、推导、数值程序和复算数据。研究区分粒子第一次进入损失锥与第一次实际穿过端面，比较球面俯仰角扩散、平直角度近似和逐时本征模近似。

[阅读中文底稿](report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md) · [研究资料目录](report/README.md) · [固定镜长二阶展开与图 10](data/flight/SECOND.md) · [文献对照](report/定理4与定理5查重_从磁镜寿命到首次出射.md)

## 从哪里开始

| 想了解的问题 | 阅读入口 |
|---|---|
| 两个损失锥加起来占多少立体角？ | [损失锥几何交互图](report/损失锥几何.html) · [俘获与慢化讲解](report/磁镜能留住多少α粒子.html) |
| 怎样从首次入锥求出逃逸能谱？ | [一维 Volterra 方程](report/移动损失锥的首次逃逸积分方程.md) · [数值检验](data/p1/README.md) |
| 镜比和势垒共同改变时，损失怎样变化？ | [氘氚参数浏览器](report/氘氚磁镜参数浏览器.html) · [41 × 57 组参数和能谱](data/p0/README.md) |
| 飞行过程中再次散射会改变什么？ | [端面出射和能量分配](data/flight/README.md) · [有理数下界](data/flight/certificate.csv) |
| 固定镜长的二阶系数能否从粒子模拟中测出？ | [二阶系数汇总](data/flight/second_summary.csv) · [逐时寿命与首次出射对照](data/flight/second_compare.csv) |

GitHub 上可以直接读 Markdown。查看公式排版和交互内容时，请[下载仓库](https://github.com/dinhyi/magnetic-mirror-fast-ion-loss/archive/refs/heads/main.zip)，解压后在浏览器中打开 [HTML 底稿](report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.html) 或上表中的交互页面。仓库内的网页可以离线使用。

## 研究范围

底稿采用确定性慢化、球面角扩散和给定约束势垒。有限渡越模型假设初生位置均匀、中央段均匀、端区很薄。以初生动能 3.5 MeV、势垒 35 keV、全长 10 米的氘氚算例为例，要求到端动能低于初生总动能的 5% 时，数值估计的临界镜比约为 39.28。独立的界能区分镜比 35 与 50 两个端点。该结果适用于底稿给定的模型和参数。

![固定镜长二阶系数的谱计算与粒子模拟对照](fig/manuscript/second.png)

左图使用无量纲线性慢化轨道检验二阶系数。右图使用 10 米氘氚轨道和极大镜比考察渐近极限。工程算例的临界镜比由有限镜比计算给出。具体见底稿第 6 节和附录 G。

## 复算

使用 Python 3.11，在仓库根目录创建虚拟环境。下列命令采用 PowerShell。

~~~powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -B code/checks/check_release.py
python -B code/mirror_second_results.py
~~~

Linux 或 macOS 可用 `source .venv/bin/activate` 激活环境。第一项检查读取已存的结果，核对论文配图、文档链接、能谱维度和二阶系数。第二个程序从现有数据重新生成图 10、外推表和寿命对比表。完整的谱计算、粒子追踪与随机种子见[复算说明](data/flight/SECOND.md)。重算会覆盖相应的输出文件。

作图使用 Microsoft YaHei，可将脚本中的字体换成本机可用的中文字体。重建阅读版需安装 Pandoc，并在仓库根目录执行以下命令。

~~~powershell
python -B code/build_mirror_notes.py 有限势垒磁镜中的快离子损失与镜比收益_中文底稿
~~~

浏览器排版检查是可选步骤。安装 Node.js 后，执行 `npm install --no-save playwright` 和 `npx playwright install chromium`，再运行 `node code/checks/mirror_manuscript_document.cjs`。也可通过环境变量 `CHROME_PATH` 指向已有的 Chrome 可执行文件。

## 目录

| 路径 | 内容 |
|---|---|
| [code](code/) | 球面扩散、Volterra 求解、粒子追踪、能量矩和作图程序 |
| [code/checks](code/checks/) | 独立数值对照、有理数界、排版和文件检查 |
| [fig](fig/) | 论文与阶段报告中的科研图 |
| [data](data/) | 模拟表格、分箱谱、收敛记录和复算说明 |
| [report](report/) | 主稿、专题推导、文献核查和离线网页 |
| [端点自相似定理](端点自相似定理/README.md) | 早期独立研究归档，内含当时的程序、图、数据和证明稿 |

当前版本为研究底稿。阶段性报告保留当时的假设和计算口径，主线结论以中文底稿为准。引用的论文通过原始出处访问。
