# 第 71 轮　原 Wilson 小盒的低能谱、中心通量和可收缩环

固定紧连通单 Lie 群、忠实酉表示及其归一实矩阵内积。标准四维周期 Wilson，三个空间周期 \(4\le L_i\le\beta^{1/100}\) 按格步计，\(V=L_1L_2L_3\)，\(\beta\to\infty\)。包括固定空间、任意长宽比和非单连通群。时间方向用原 Gauss 转移。没有切换成连续时间作用。

## 结果与限序

令
\[
 \kappa=(\beta V)^{-1/3},\qquad
 H=-\tfrac12\Delta_{\mathfrak g^3}+
             \tfrac12\sum_{i<j}|[x_i,x_j]|^2
 \quad\text{作用于}\quad L^2(\mathfrak g^3)^{\operatorname{Ad}G}.
\]
记其重复计数的谱为 \(0<E_0<E_1\le\cdots\)。\(T_\beta\) 每条电边除以单边 Haar 积分，另记 \(\Lambda\) 为非零格动量的真高斯振子积 (5)。

* [谱极限 (19)–(27)](math_tools/handoffs/2026-12-12/spatial-well71/SPECTRUM.md) 对每个中心特征标 \(\chi\) 和每个固定 \(j\) 给
\[
 -\log(\lambda_{j,\chi}(T_\beta)/\Lambda)=\kappa E_j+o(\kappa).
\]
中性真空与该扇区第一激发的格隙为 \(\kappa(E_1-E_0+o(1))\)。当 \(n\kappa\to t>0\)，同一真空归一热迹趋于 \(|Z(G)|^3\operatorname{Tr}e^{-t(H-E_0)}\)，投中性时去掉 \(|Z(G)|^3\)。
* [中心分裂 (1042)–(1043)](math_tools/handoffs/2026-12-12/small-flat71/CENTRE.md) 在固定空间给每个非平凡中心特征标到真空的相对隙 \(e^{-\Theta_L(\sqrt\beta)}\)。若群中心非平凡，它决定全空间第一尺度。忽略中心会把两种隙混在一起。
* [原圈读数 (34)–(40)](math_tools/handoffs/2026-12-12/spatial-well71/READOUT.md) 只需三根共基点整轴绕圈的交换子和二重交换子。每条路同伦平凡。固定形状的多项式可读尽每个低能簇，含重数。基本 \(SU(2)\) 可化为可收缩环半迹的有限线性组合。一般群可选一份复表示的迹及其共轭。中心中性传播上端由 (40) 给出，对整个归一态空间和所有非负格时距同时成立。
* 另有一份[四维局部比较](math_tools/handoffs/2026-12-12/pressure-probe71/README.md)，沿用第 70 轮 \(\sqrt\beta\) 大小的有界形状四维盒。在其规定的 Gaussian 比较律下，任意 \(o(\beta)\) 条确定边的边缘在全变差下收敛。对非交换群，有 \(O(\beta)\) 规模的分离模板。这条附录有单独的几何条件，没有用于上述谱证明。

## 论证与复算

1. [中心以外的禁区](math_tools/handoffs/2026-12-12/small-flat71/README.md)保留全部伴随平移，覆盖非环面平坦连接。原支撑上端和加权定位都以 \(\Lambda\) 为单位。
2. [根切片](math_tools/handoffs/2026-12-12/small-frame71/FRAME.md)和[窄核](math_tools/handoffs/2026-12-12/small-frame71/NARROW.md)处理真实群 Jacobian 及电核。单个同宽高斯乘一个小系数不足以逐点控制偏差，见[反例](math_tools/handoffs/2026-12-12/small-frame71/OBSTRUCTION.md)。
3. [快动量 (1)–(10)](math_tools/handoffs/2026-12-12/spatial-well71/FAST.md) 用同时共轭消去快基态上的线性项。[整井压缩 (11)–(17)](math_tools/handoffs/2026-12-12/spatial-well71/LOCALIZE.md)把每个中心特征标分别送到一个慢空间。[慢算子 (1)–(25)](math_tools/handoffs/2026-12-12/small-valley71/README.md)控制沿对易方向逃逸、谱计数和高能尾。
4. [来源和尺度](math_tools/handoffs/2026-12-12/spatial-well71/SOURCES.md)对照小体积预测、连续振子和实际原格。完整证明是数学文稿，未整体形式化。读数、尺寸不等式、矩阵谱和反例的有限复算使用 Python 3 与 NumPy。固定项目根下运行主检查
~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-well71/check.py
~~~
下载版解压后在包根用下式跑全五组检查，无需联网或新链。
~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

**适用边界。** \(1/100\) 是证明所用的保守幂次。指定对数裸轨迹上 \(a\beta^{1/100}\to0\)，连 \(a/\kappa\) 也趋零。绕圈的支撑占整个小空间盒。没有把这些词等同于指定相中固定物理支撑的稠密局域源。无限体积和细化下的物理正质量间隙仍开放。
