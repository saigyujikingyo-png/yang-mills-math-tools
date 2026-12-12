# 第 58 轮　真实 Wilson 两端、网格分解与热噪声后的预测

**进展。** 同一原场上，可把传播损失分解到两条相反的端臂和一段共同观测的中带。中带可以按空间尺度和噪声时间分组，各项非负。对固定紧连通单李群，在整张四维原细格上还得到一个使用真实面能涨落的新上端。令 \(c\) 是 \(-\Delta_G\) 在单边上的首个非零本征值，\(N\) 为所观察原图的顶点数。独立群热噪声给定时间 \(t\)，若
\[
                       N e^{-4ct}\le\beta^{2+\eta},
                           \qquad 0<\eta<1/80 ,
\]
任意中心化、绝对值至多一的规范不变原读数的预测平方一致趋零。这个噪声时间是一个分析参数。

**物理问题尚缺什么。** 在同一有界低窗源、物理周期、真空和传播长度上，需要 (17) 的整表损失率，或 (27) 中达到固定比例损失前的方向曲率积分上界。均未证明。对称性和无钉方差估计不足以填补缺失的假设。没有新增各向同性生产样本或连续正质量隙声明。

| 顺序 | 阅读入口 | 核查对象 |
|---|---|---|
| 1 | [HORIZON](math_tools/handoffs/2026-12-12/grid-innovation/HORIZON.md)、[STRIP](math_tools/handoffs/2026-12-12/grid-innovation/STRIP.md) | 每个保留支撑无悬端，原四维偶周期粗直边的两种极端尺度。基本 \(SU(2)\) 中间格距可至 \(c_*\beta^{1/16}\)，粗端起点为 \((3/2+\epsilon)\beta\log L\) 个格步 |
| 2 | [ORTHOGONAL](math_tools/handoffs/2026-12-12/grid-innovation/ORTHOGONAL.md)、[DEFICIT](math_tools/handoffs/2026-12-12/grid-innovation/DEFICIT.md) | 同一对预测的平方分解，无网格层数损失。逐相低窗反证条件在 (17) |
| 3 | [ARMS](math_tools/handoffs/2026-12-12/grid-innovation/ARMS.md) | 两臂精确分开。只给各子表 Gram 和正定总交叉时，(30) 在 Hilbert 空间放宽上最优 |
| 4 | [ORBIT](math_tools/handoffs/2026-12-12/grid-innovation/ORBIT.md)、[WILSON](math_tools/handoffs/2026-12-12/grid-innovation/WILSON.md) | 高噪声试验先保留四圈，再用真实原作用的远壳条件面涨落证明 (20) |
| 5 | [CURVATURE](math_tools/handoffs/2026-12-12/grid-innovation/CURVATURE.md) | 真预测沿群热噪声必须经历的放大，以及按预测平方首次减半停止的条件判据 |
| 6 | [来源、两侧与数据边界](math_tools/handoffs/2026-12-12/grid-innovation/SOURCES.md) | 公开文献、指定构造、反例与使用顺序 |

## 独立证明和反向检验

* [粗直边条件方差](math_tools/handoffs/2026-12-12/bulk-next58/README.md)使用半开胞、两副本交换和短时间带。对基本三球还给直边卷积的热核分解及粗边真实后验的强梯度上端。
* [保钉壳检验](math_tools/handoffs/2026-12-12/conditioned-shell58/README.md)用四维高斯曲率和长管显式区分带钉及无钉传播。在真实紧群上按保钉的规范变换剔除森林方向。
* [角导数的有隙反例](math_tools/handoffs/2026-12-12/cut-kernel58/README.md)保留 \(SU(2)\) 真电步和可缩矩形差源。特制长磁走线模型中真窄带的角导数平方归一后比一步损失大 \(\sqrt\beta\) 阶。磁作用、空间图与四维基本面模型不同。

## 复算

在项目根执行以下命令。主入口只用标准库，四份合订回放还需 NumPy 和 SciPy。所有检查在本地计算，不请求新测量。

~~~sh
python3 -B math_tools/handoffs/2026-12-12/grid-innovation/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-next58/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/conditioned-shell58/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/cut-kernel58/check.py
~~~

发行包解压后可直接用下面的命令隔离回放四组。非交换有限群、Gram 和桥的算术用分数，热导数差分检验仅作数值校准。一般群、渐近标度和物理极限须按证明稿核实。

~~~sh
python3 -B replay-all.py
~~~
