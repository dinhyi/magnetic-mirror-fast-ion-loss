# 有限势垒磁镜中的快离子损失与镜比收益

**快离子第一次进入损失锥，离真正逃出磁镜还有多远？** 研究比较这两种损失判据，并计算提高镜比能给背景等离子体多留下多少慢化能量。

| 文稿 | GitHub 阅读 | 离线阅读 |
|---|---|---|
| 独立英文预印本，尚未上传 arXiv | [对读说明、文献与数据复核](report/arxiv/README.md) · [LaTeX 入口](report/arxiv/fast-ion-loss.tex) | [预印本 PDF](report/arxiv/fast-ion-loss.pdf) · [独立源码包](report/arxiv/fast-ion-loss-source.zip) |
| 英文研究初稿，尚未投稿 | [JPP 格式、LaTeX 源码与复算说明](report/jpp/README.md) | [英文 PDF · 含定理 4、6、12 的完整证明](report/jpp/fast-ion-loss.pdf) |
| 中文主稿 | [物理问题、主要结果和算例](report/有限势垒磁镜中的快离子损失与镜比收益_中文主稿.md) | [主稿 HTML](report/有限势垒磁镜中的快离子损失与镜比收益_中文主稿.html) |
| 完整底稿 | [定理、附录和数值检验](report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.md) | [底稿 HTML](report/有限势垒磁镜中的快离子损失与镜比收益_中文底稿.html) |
| 定理 4 和定理 6 的证明审计 | [88 项逐行核对与镜比收益反例](report/定理4和定理6的证明审计.md) | [审计报告 HTML](report/定理4和定理6的证明审计.html) |
| 定理 12 的证明审计 | [48 项逐行核对与修订依据](report/定理12的证明审计.md) | [审计报告 HTML](report/定理12的证明审计.html) |

独立预印本按出现顺序编号，定理 1、2、3 依次对应中文底稿和 JPP 稿的定理 6、4、12。下文沿用中文底稿的编号。

定理 4 和定理 6 分别对应主稿式 (8) 和式 (6)，证明见底稿附录 D 和 G。主稿第 3.3 节构造了一列方阱，说明两个镜比下的损失首项都正确时，翻倍收益仍可能被大幅低估。[公式与数据复算](code/checks/audit_theorems4_6.py)

定理 12 对应主稿第 4.2 节的式 (10)。完整陈述见底稿第 6.16 节，证明见附录 O.1–O.6。审计报告按修订前后的底稿行号列出核对结果。[附录 O.8 独立复算](code/checks/audit_theorem12.py) · [研究资料目录](report/README.md)

在 10 米氘氚方阱的确定性慢化算例中，镜比从 50 提到 100，实际到端动能从初生总动能的 4.442% 降至 3.271%。两个镜比的飞行修正几乎相消。但在镜比 39.4 时，修正足以改变是否达到 5% 目标的判断。主稿第 5 节给出参数和数据。下表定理及图号沿用完整底稿的编号。

## 从哪里开始

| 想了解的问题 | 阅读入口 |
|---|---|
| 两个损失锥加起来占多少立体角？ | [损失锥几何交互图](report/损失锥几何.html) · [俘获与慢化讲解](report/磁镜能留住多少α粒子.html) |
| 怎样从首次入锥求出逃逸能谱？ | [一维 Volterra 方程](report/移动损失锥的首次逃逸积分方程.md) · [数值检验](data/p1/README.md) |
| 镜比和势垒共同改变时，损失怎样变化？ | [氘氚参数浏览器](report/氘氚磁镜参数浏览器.html) · [41 × 57 组参数和能谱](data/p0/README.md) |
| 飞行过程中再次散射会改变什么？ | [端面出射和能量分配](data/flight/README.md) · [有理数下界](data/flight/certificate.csv) |
| 固定镜长的二阶系数能否从粒子模拟中测出？ | [二阶系数汇总](data/flight/second_summary.csv) · [逐时寿命与首次出射对照](data/flight/second_compare.csv) |
| 过渡区能否用定理 6 校准有限镜比计算？ | [逐点预测](data/flight/transition_predictions.csv) · [算法偏差](data/flight/transition_errors.csv) · [图 12](fig/manuscript/transition.png) |
| 开启速率扩散后，飞完 10 米会改变 5% 判别吗？ | [四组对照与复算](data/flight/JOINT.md) · [临界镜比](data/flight/joint_roots.csv) · [图 13](fig/manuscript/joint.png) |
| 允许降到势垒以下的粒子再次出射，判断会变吗？ | [停止条件与过渡区复算](data/flight/EXTENSION.md) · [数值上界](data/flight/return_bounds.csv) · [图 15](fig/manuscript/return_threshold.png) |
| 角向约束能收紧多少动能上界？过渡首项漏掉了什么？ | [定理 11、12 的数值检验与复算](data/flight/PROOF.md) · [图 16](fig/manuscript/log_order.png) |

GitHub 上可以直接读 Markdown。查看公式排版和交互内容时，请[下载仓库](https://github.com/dinhyi/magnetic-mirror-fast-ion-loss/archive/refs/heads/main.zip)，解压后在浏览器中打开 [HTML 主稿](report/有限势垒磁镜中的快离子损失与镜比收益_中文主稿.html) 或上表中的交互页面。仓库内的网页可以离线使用。

## 研究范围

模型采用均匀初生、中央段均匀、端区很薄的方阱。主稿先在确定性慢化下研究出射时间、重复穿越和能量损失，再用统一碰撞系数检查速率扩散的影响。给定的 5% 动能目标只用于比较模型。

![进入损失锥、反射与首次穿过端面的同一条示例轨迹](fig/manuscript/article_path.png)

上图的绿色区域是损失锥。只有下图中展开位置通过整数截面，且此时方向仍在锥内，粒子才离开磁镜。灰色部分是为了计算重复穿越而保留的假想轨迹。

## 复算

使用 Python 3.11，在仓库根目录创建虚拟环境。下列命令采用 PowerShell。

~~~powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -B code/checks/check_release.py
python -B code/checks/audit_theorems4_6.py
python -B code/checks/audit_theorem12.py
python -B code/mirror_article.py
python -B code/mirror_second_results.py
~~~

Linux 或 macOS 可用 `source .venv/bin/activate` 激活环境。前三项检查只读已有数据。`check_release.py` 核对论文配图、文档链接、能谱维度和二阶系数。`audit_theorems4_6.py` 用解析积分核对过渡首项，并从存档数据重新外推固定镜长的二阶系数。`audit_theorem12.py` 独立计算附录 O.8 的四个理论系数，并核对 56 行方程结果和 22 个粒子模拟点。

若要额外核对定理 4 和定理 6 的五个符号恒等式，可用 `python -m pip install sympy==1.14.0` 安装可选依赖，再运行 `python -B code/checks/audit_theorems4_6.py --symbolic`。

后两项会覆盖相应的输出文件。`mirror_article.py` 重建主稿图 1–3 并核算镜比翻倍收益与交点。`mirror_second_results.py` 从现有数据重新生成完整底稿的图 10、外推表和寿命对比表。谱计算、粒子追踪与随机种子见[二阶系数复算说明](data/flight/SECOND.md)和[定理 12 复算说明](data/flight/PROOF.md)。

作图使用 Microsoft YaHei，可将脚本中的字体换成本机可用的中文字体。重建阅读版需安装 Pandoc，并在仓库根目录执行以下命令。

~~~powershell
python -B code/build_mirror_notes.py 有限势垒磁镜中的快离子损失与镜比收益_中文底稿 有限势垒磁镜中的快离子损失与镜比收益_中文主稿 定理4和定理6的证明审计 定理12的证明审计
~~~

浏览器排版检查是可选步骤。安装 Node.js 后，执行 `npm install --no-save playwright` 和 `npx playwright install chromium`，再运行 `node code/checks/mirror_manuscript_document.cjs`。加上 `--article` 检查中文主稿。也可通过环境变量 `CHROME_PATH` 指向已有的 Chrome 可执行文件。

## 目录

| 路径 | 内容 |
|---|---|
| [code](code/) | 球面扩散、Volterra 求解、粒子追踪、能量矩和作图程序 |
| [code/checks](code/checks/) | 独立数值对照、有理数界、排版和文件检查 |
| [fig](fig/) | 论文与阶段报告中的科研图 |
| [data](data/) | 模拟表格、分箱谱、收敛记录和复算说明 |
| [report](report/) | 主稿、专题推导、文献核查和离线网页 |
| [端点自相似定理](端点自相似定理/README.md) | 早期独立研究归档，内含当时的程序、图、数据和证明稿 |

主稿用于通读，完整底稿保留技术推导、数值检验与文献对照。早期报告保留当时的假设和计算口径。引用的论文通过原始出处访问。
