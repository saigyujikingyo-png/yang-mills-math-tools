# 压缩迭代的跨扇区泄漏

这个命题是独立的 Hilbert 空间估计。来源启发是 F-sweep 的 Simultaneous sweeps 与 F-surgery 的同一最高极点系数比较。普通 Wilson 的作用与宽度过滤必须单独构造。

## 命题

设 \(K\) 是 Hilbert 空间 \(H\) 上的收缩。设 \(E\) 为保留空间的正交投影，\(Q=I-E\)，\(A=QKQ|_{QH}\)。对于 \(v\in QH\)、整数 \(k\ge 1\)，有精确关系

\[
 QK^k v-A^kv
 =\sum_{j=1}^{k-1}A^{k-1-j}QKE\,EK^jv. \tag{1}
\]

如果 \(\|Ax\|\ge \sigma\|x\|\) 对每个 \(x\in QH\) 成立，其中 \(0<\sigma\le1\)，那么

\[
 \sigma^k\|v\|
 \le \|QK^k v\|
 +\sum_{j=1}^{k-1}\|A^{k-1-j}QKE\,EK^jv\|. \tag{2}
\]

记 \(\alpha=\|QKE\|\)、\(\beta=\|EKQ\|\)。不依赖 \(v\) 的简化式为

\[
 \|QK^k v\|\ \ge\
 \left[\sigma^k-\alpha\sum_{j=1}^{k-1}\min(1,j\beta)\right]\|v\|
 \ \ge\ \left[\sigma^k-\tfrac{k(k-1)}2\alpha\beta\right]\|v\|. \tag{3}
\]

因此，当同一个 \(K,E\) 对候选 \(v\ne0\) 给出 \(\|QK^kv\|\le\rho\|v\|\) 时，\(\rho+\alpha\sum_{j=1}^{k-1}\min(1,j\beta)<\sigma^k\) 排除该候选。实际源上也可以直接用式 (2) 的逐项量。若 \(\|EKE\|\le\tau<1\)，又有 \(\|EK^jv\|\le\beta(1-\tau^j)\|v\|/(1-\tau)\)，可代入式 (2) 以减小累积成本。

## 证明

令 \(x_j=QK^jv\)、\(y_j=EK^jv\)。精确递推是 \(x_{j+1}=Ax_j+QKE\,y_j\)，\(y_{j+1}=EKQ\,x_j+EKE\,y_j\)，且 \(x_0=v,y_0=0\)。迭代第一式给出 (1)。\(\|A^k v\|\ge\sigma^k\|v\|\) 来自对始终处在 \(QH\) 的压缩迭代重复使用下界。第一式和三角不等式给出 (2)。收缩性给出 \(\|x_j\|,\|y_j\|\le\|v\|\)，第二式依次给出 \(\|y_j\|\le j\beta\|v\|\) 和含 \(\tau\) 的几何级数估计。代回即得 (3)。

若 \(0\le K\le I\) 且自伴，还有不依赖跨块成本的比较。对单位 \(v\in QH\)，正压缩 \(A\) 的下奇异界等价于 \(A\ge\sigma I\)。谱 Jensen 给出

\[
 \|QK^k v\|\ge\langle v,K^k v\rangle
 \ge \langle v,Kv\rangle^k
 =\langle v,Av\rangle^k\ge\sigma^k.
\]

这里要求实际选定作用正且自伴。只知道原 Wilson transfer 是正自伴，不能让额外拼接、带符号作用或重加权之后的 \(K\) 自动继承这个条件。

## 精确反例

在 \(\mathbb R^2\) 取 \(Q\) 为第一坐标、\(E\) 为第二坐标，

\[
 K=\tfrac12\begin{pmatrix}1&1\\-1&-1\end{pmatrix}.
\]

\(K\) 的算子范数是 1，\(A=\tfrac12 I|_{QH}\)，然而 \(K^2=0\)。式 (1) 在 \(k=2\) 时记录 \(A^2=(1/4)I|_{QH}\) 与第一次往返产生的 \(-(1/4)I|_{QH}\) 抵消。只测 \(A\) 的一步下界和 \(K^k\) 的小范数会错删非零方向。

尺度增长时也会出现该问题。取

\[
 K_\epsilon =
 \begin{pmatrix}1-\epsilon^2 & \epsilon\\-\epsilon & 1-\epsilon^2\end{pmatrix},
 \quad 0<\epsilon<1,
 \quad k_\epsilon=\left\lfloor\frac{\pi}{2\epsilon}\right\rfloor.
\]

其范数为 \(\sqrt{1-\epsilon^2+\epsilon^4}\le1\)，\(\alpha=\beta=\epsilon\)，\(\sigma=1-\epsilon^2\)。把矩阵视作复数乘法，转角大小 \(\arctan(\epsilon/(1-\epsilon^2))\sim\epsilon\)。因此 \(\sigma^{k_\epsilon}\to1\)，而 \(QK_\epsilon^{k_\epsilon}Q\to0\)。即使单步跨块趋零，宏观 \(O(\epsilon^{-1})\) 步内的往返仍可能主导该压缩算式。

## COL-96/97 的实测接口

在同一个原始 Wilson 概率空间和源范数中记录候选保留投影 \(E\)、遗漏方向 \(v\) 和单个候选辅助作用 \(K\)。对于自然的粗观测可用同一实际联合分布下的条件期望定义 \(E\)。若切换到源平方权重，须在该权重下重建正交性和收缩性，再报告实际的 \(\{\|EK^jv\|\}\) 或两向块界 \((\alpha,\beta)\)。不能把某个 \(B\) 边缘的总变差小、固定箱的 Perron 唯一性、或某种候选近根小残差直接代入。对 \(k\asymp a^{-1}\) 的简单充分条件是 \(\alpha\beta=o(a^2)\) 且 \(\sigma^k\) 有正下界，或证明式 (2) 有更弱的真实源加权总成本。现场可证的量包括同一压缩作用的下奇异界、迭代尾、以及离开再进入保留空间的两向成本。

使用的公开原文是 [F-sweep.tex 337–429](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-sweep.tex#L337-L429) 和 [F-surgery.tex 1–60](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-surgery.tex#L1-L60)。

## 复现

在本目录运行 `python check-f381-sweep-leakage.py`。脚本对 625 个有理收缩矩阵、两个泄漏反例和两态物理时间差分进行了 25,785 组精确检查。尺度反例的极限由上文的解析计算给出。
