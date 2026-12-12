# 第 73 轮　原 Wilson 转移的第三、四阶系数

在三空间周期 \(L_i\ge4\) 上取紧连通单群、忠实酉表示及归一实迹度量。每根空间边先除电 Haar 积分。\(V=\prod_i L_i,\ L=\max_i L_i,\ h=(\beta V)^{-1/3}\)。在 \(L=\beta^{o(1)}\) 下，[BLOCK (1125)–(1130)](BLOCK.md) 给每个固定慢簇、各中心标号的真实谱展开
\[
 -\log(\lambda_{b,\chi}^{[E]}/\Lambda)
     =h E-h^3s+\operatorname{eig}_b(h^2 B_{2,E}+h^3 B_{3,E}+h^4 B_{4,E})
                      +O_E(\operatorname{poly}(L)h^5).
\]
\(E\) 是 \(H=K+Q\) 的本征值，\(K=-\Delta/2,\ Q=\sum_{i<j}|[x_i,x_j]|^2/2\)。按实升序含重数取小矩阵特征值。形状在紧集内时
\[
  B_{4,E}=\frac{11C_{\rm Ad}}{72\pi^2}V\log L\,E I_E+O_{A,E,G}(V).
\]
减去该对数后除以 \(V\)，有依实际长宽比连续的有限项，误差 \(O_{A,E,G}(L^{-2})\)。这组短盒结论没有给出固定物理长度的谱极限或质量隙。

## 阅读顺序

* [FRAME (1086)–(1090)](FRAME.md) 列坐标、归一和形式系数的适用条件。原格谱输入见 [SPECTRUM](../spatial-well71/SPECTRUM.md)、[SERIES](../spatial-shape72/SERIES.md)、[REDUCE](../spatial-shape72/REDUCE.md)。
* [METRIC (1091)–(1097)](METRIC.md) 从核密度取出真实二阶电项和快中点商度量。[MOTION (1098)–(1103)](MOTION.md) 分开端点本征向量和半步向量，给逐动量 Born–Huang 代价、中点修正和快激发回返。
* [PROJECT (1104)–(1110)](PROJECT.md) 保留原真空标量 \(s\)，证明三次非标量里没有额外快形状项。[KINETIC (1111)–(1116)](KINETIC.md) 将常边磁势、慢动能中点、对称时间步和快回返合并。三次非标量只有两次二次势的慢回返依赖形状。
* [MAGNETIC (1117)–(1124)](MAGNETIC.md) 计算实际非交换磁 Hessian 和商度量。在移动快基态的慢坐标中，动能和磁能各有 \(C_{\rm Ad}V\log L/(2\pi^2)\) 乘 \(K/4,5Q/12\) 的对数。压到整个慢等能空间后，伸缩交换子消失。
* [BLOCK (1125)–(1131)](BLOCK.md) 给完整谱簇、能级差以及与 [Lüscher 1983，式 (69)–(72b)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 的对照。到此只需本目录由原核定义的 \(s\) 与 \(R_{\rm el}\)，不需同轮的真空分解。
* [ANGULAR (1132)–(1137)](ANGULAR.md) 在 [同轮 MOMENT (E28)](../small-coulomb73/MOMENT.md) 给出的电矩恒等式上简化真实动能，汇合四次矩阵，给逐方向主项及有速率的有限部。
* [RUN (1138)–(1142)](RUN.md) 将立方 \(d_L=D_L/L\) 展开到 \(L^{-6}\)，证明同一裸耦合取五个尺寸可稳定提取对数。按 [STEP (27)](../spatial-anisotropy73/STEP.md) 归一，有限权趋于 \((1,-85,1428,-5440,4096)/2835\)。极限前仍要用精确尺寸解权。

## 来源与复算

原定义用 [第 68 轮 SOURCE](../bulk-eight68/SOURCE.md) 固定的十月 OpenAI-YM 快照，转移归一见 [第 71 轮 TRANSFER](../small-flat71/TRANSFER.md)。李代数与文献常数的单位见 [第 72 轮 LUSCHER](../small-shape72/LUSCHER.md)。所列文献只用于比较。这里是数学推导和独立数值核验，未作 Lean 形式化。

在本目录运行

    python3 -B runproof.py
    OPENBLAS_NUM_THREADS=1 python3 -B check.py

第一条仅需 Python 标准库，以有理数及整数区间检验 \(-2.274362591\le ac-2b^2\le-2.274362583\) 和权的精确极限。第二条需 NumPy，含第一条。可加 --standalone 跳过相邻目录链接，或加 --source-root 及提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的源码根核验三份上游文件的 SHA-256。

[check.py](check.py) 校验 57 个连续公式号、括号、交叉链接，同时离散卷积核，求重叠曲率、二次 Hermite 回返和两类内簇的有限矩阵误差比。动能另以三档斜率核对球面平均。[magnetic.py](magnetic.py) 从 \(SU(2)\) 的矩阵指数直接构造面二阶导数，再拼装 Fourier 块、规投影及四次迹。球面积分保留 24 个方向，四档半径上核对 (1134)。这些浮点检查只用来发现归一、符号和次数问题。
