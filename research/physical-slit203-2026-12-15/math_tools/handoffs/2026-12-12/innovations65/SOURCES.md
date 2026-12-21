# 原件、文献与可复核范围

## 1　实际原件

本轮重新将以下十一份本地文件逐项与[十月固定提交的 SHA-256 清单](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256)核对，均通过。没有重编译 Lean。新增等式、轨道估计和门槛均为纸面证明。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 和 [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141)。真实概率为正边概率 Haar 乘积乘 Wilson 权再归一，几何面只计一次，使用给定忠实酉表示和实归一迹。第 (E2) 式有六个原面项，Gaussian 独立漂移的系数另计。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L124)、[History.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L233)、[Construction.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44)、[Colors.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L36-L184) 和 [WilsonBridge.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20)。沿原轨迹端点 \(\beta(N,p,N)\) 取格且保留原普通周期和原尺度对齐。(D1)–(E1) 只需简单群上的 \(\beta\asymp\log(1/a)\) 与真实单面二矩，后者由 [TUBES (1)](../coherent-tube/TUBES.md) 给出。
* [Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 和 [KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166) 确定原律和回拉的支撑条件。由[相与提取接口](../relative-pressure61/INPUT.md)、[原带代理](../innovations60/README.md)和 [BAND (15)](../arc-pressure62/BAND.md) 接开窗反证。本文只使用分离词的既有收敛，在同一原格对实际函数作乘积、条件期望和噪声附加。没有将推送核对任意不分离乘积视为乘法同态。

## 2　外部工作与本轮使用

本轮在 2026-12-12 定向查阅以下原文。

* Guo、Shamai、Verdú 的[高斯信道互信息与均方误差，定理 2](https://arxiv.org/pdf/cs/0412108#page=3)处理有限功率向量输入。这里的 \(W\) 在每个原格有界，按两个条件分布之差得到 (C1)。[check.py](check.py) 在两态模型把轨道后验的平方均值积分与互信息作独立比较。该文未提供所需 Wilson 最大特征值上尾。
* Chen、Eldan 的[局部化方案](https://arxiv.org/pdf/2203.04163#page=3)以概率测度鞅和协方差控制 Markov 链混合。本轮精度插值的具体路径来自真实 Wilson 面配方，(A3) 只计轨道条件均值的协方差，(A8) 的系数还用到终点左右条件独立。一般对数凹或自旋系统上的混合结论没有用于原群。有限检验包含 [LIMITS §1](LIMITS.md) 的稀有指示量。
* Watson 的 [SU(2) 不变变量和 Mandelstam 约束](https://arxiv.org/pdf/hep-th/9408174#page=4)以基矩阵、实部和三维向量分析离散符号。本轮 [ORBITS](ORBITS.md) 用过完备的局部表，在每个顶点处理框架和相邻顶点的相对旋转。离散周期号的数目取决于边界拓扑和已给的局部环，不能由另一套独立变量的符号计数直接推断。复算比较短路迹求出的旋转与直接四元数作用。

[D1](SMALL.md) 的两份共同活边分支、[E1](LOWER.md) 的单键二差以及 [H3](BRIDGE.md) 的两端规范散度有理比较均在本目录内给出完整论证。与[第 64 轮](../innovations64/README.md) 的核对见 [AUDIT](AUDIT.md)。

## 3　离线复算

从项目根目录运行

    python3 -B math_tools/handoffs/2026-12-12/innovations65/check.py

仅用 Python 标准库，不联网、不写文件、不读外部样本。SHA-256 为
870721955babbd4ab5dcfd9a222661722244ee3343edd09597fc1e882cd0feb3。

* (A3)–(A8)、(C1) 的双自旋模型用数值积分核对，轨道协方差积分为 0.1916111579，归一保留率为 0.1901389801。另验稀色上尾、确定精度的线性高斯方向及 (F6) 有限更新的凸性。
* 用非均匀三态正转移，在 \(18\) 步圆上枚举 (C2) 的六片联合律。条件信息为 0.16698094217，16 个二阶差与条件信息一致。以有向源检查 (G1)–(G3)，另核 [LIMITS §3](LIMITS.md) 的完整图例子。
* 300 组四元数的 2700 项旋转坐标重构通过。模二面矩阵在四维盒边界和三维环面的第一上同调维数分别为 0 和 3。两副本积分用四元数八元子群，在三个平行边的 4096 个联合状态上逐分支检查 (D2)–(D8)。该有限检验不代替连通群的解析推导。
* (E1) 用球面 Haar 径向积分核对孤边曲率，最后一组归一值约为 \(-0.4983394\)。(E4) 的三边响应以 17 次单位根的有限积分核对。
* (H3) 的四个上界使用精确有理数，最后才转为十进制输出。两组读数约为 \((1.624527759250,1.622801019859)\) 和 \((1.264718147880,1.264822576821)\)。
* [TAIL (J1)–(J4)](TAIL.md) 以 [TILT (3)](../neutral-growth/TILT.md) 的固定大倍率比较接到 [REPLICA (H3)](../innovations64/REPLICA.md)。用两根二元边、四步不交换转移检验 256 个稀疏改耦合组合，并另核次序统计量的平方和上端。
