# 第 103 轮　一个短圆的半平移与指定相的共同谱隙

**本轮给出充分条件。四维 Wilson 的共同正质量间隙仍未证明。** 现在每个尺度只要比较一只短圆的两种读法。旧的两圆判据保留。下面的整数动量、均方及稀有低模研究分别注明能控制的量。

## 只需观测一个半周期平移

取 \(u_n=2^nu_0\)，空间长 \((4,8,32)u_n\)，时间长 \(u_n\)。从同一普通原圆读取两张完整对径片，联合律为 \(p_n(x,y)\)，将第二片沿最长空间轴平移 \(16u_n\) 得 \(p'_n\)。定义
\[
 \rho_n=\int\sqrt{p_n p'_n},\qquad B_N=-\sum_{n_0\le n<N}\log\rho_n .
\]
等价地，\(\rho_n\) 是原半移缝配分与普通配分的比。取同一个群、原历史、表示和两层相容提取，每个固定的有限前缀先按原手续取极限。固定前缀与精度后，对充分晚的外盒，再对依外盒而定的充分细格。空间网格与半移要相容，保留全部中心和 Gauss 方向，不能在各尺度单独挑有利子列。

按[半移定理 (1)](math_tools/handoffs/2026-12-14/physical-extremal103/README.md) 的原格正性、整动量和[指定相回传前提](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)，只须
\[
         \sum_N \frac{\exp[-(11/15)B_N]}{1+B_N}=\infty .
\]
例如存在固定 \(c>0\)，最终 \(\prod_{n_0\le n<N}\rho_n\ge cN^{-15/11}\) 即可。由此得到一个共同的严格初值，某个 \(T_0>0,\ h=k+1\) 满足 \(\mathcal D_k(T_0)<e^{-112h}\)，所有指定支撑相中的正谱下界至少 \(16h/T_0\)。真空能量先归零。回传使用的是同一组完整谱的上游假设。

| 可选的额外资料 | 合用的证明 |
|---|---|
| 同一批短圆沿有界间隔子列有 \(\log[K_n(1)/K_n(2)]\to0\) | [SIGNED](math_tools/handoffs/2026-12-14/physical-extremal103/SIGNED.md) 和 [SPARSE](math_tools/handoffs/2026-12-14/physical-extremal103/SPARSE.md) 允许 \(\liminf B_N/\log N<102514/23955\) |
| 原短圆根核 \(A=\sqrt p\) 逐项取根，三次和四次谱矩可得 | [CUBIC (24)–(26)](math_tools/handoffs/2026-12-14/physical-rigid103/CUBIC.md) 用 \(U=(1-(\operatorname{Tr}A^3)^2/\operatorname{Tr}A^4)/\operatorname{Tr}A^4\)。最终 \(U\le1/10\) 使普通短圆首根归一全迹有界，再加 \(U\) 或 \(1-\rho\) 的前缀平均下极限为零即可 |
| 可得两种同盒时长的完整联合律 | [第 102 轮级数判据的 Lean 核验](math_tools/handoffs/2026-12-14/physical-bridgelean103/README.md) 单独使用 \(256/45\)。[旧主卷](math_tools/handoffs/2026-12-14/physical-stiff102/README.md) 的时间键读取半径条件另计 |

上面的半移亲和度是总体量。粗化会升高亲和度，从压缩读数直接下控原值会发生反向错误。[单臂试验](math_tools/handoffs/2026-12-14/physical-armseam103/README.md) 给实际换缝时需要的校正和短距离反例。本轮没有取得指定轨迹的上述输入。

## 证明与反例索引

* [ROWS](math_tools/handoffs/2026-12-14/physical-rigid103/ROWS.md) 与 [POWER](math_tools/handoffs/2026-12-14/physical-rigid103/POWER.md) 分离非零整动量的热权和平台重数。[三角比较](math_tools/handoffs/2026-12-14/physical-flataudit103/README.md)、[两圆辅助表](math_tools/handoffs/2026-12-14/physical-affinex103/README.md)、[有限群反例](math_tools/handoffs/2026-12-14/physical-cosineaudit103/README.md) 限定可用的谱假设。
* [PURITY](math_tools/handoffs/2026-12-14/physical-rigid103/PURITY.md) 比较相邻尺度同源的逆纯度。[ONE](math_tools/handoffs/2026-12-14/physical-turnaudit103/ONE.md) 给第一次半移改进，[可选长边](math_tools/handoffs/2026-12-14/physical-puritycoef103/README.md) 讨论所用的时长。半移定理再用两次对角与坐标去缝。
* [双圆与非交换校正](math_tools/handoffs/2026-12-14/physical-tensor103/README.md) 和[切口审计](math_tools/handoffs/2026-12-14/physical-cutaudit103/README.md) 处理有限格共同预测。[带荷矩形](math_tools/handoffs/2026-12-14/physical-maxwell103/README.md) 和[增长距离的静力](math_tools/handoffs/2026-12-14/physical-forceaudit103/README.md) 检查了另一个尺度。这里没有把随格距一起收缩的时长用于物理正隙。

## 原场上附加一个协变高斯环会多付多少

固定实正交表示，没有共同不动向量。令 \(k\) 为单位向量轨道的最小实维数。空间各边至少 \(s\) 格，时间至少 3 格，空间体积 \(V\)。在普通原场的同一张片 \(X\) 上，取空间协变拉普拉斯 \(A_X\)。[低模定理 (14)](math_tools/handoffs/2026-12-14/physical-rigid103/LIFSHITZ.md) 对 \(\beta=O(\log s)\) 给出计数及热迹首常数。[任意体积证明](math_tools/handoffs/2026-12-14/physical-lifeend103/README.md) 将适用范围扩至 \(\log(1+\beta)/\log s\to\gamma<1/2\)。
令 \(f=s^{3/4}(\log s)^{1/4}\)，\(j_X\) 为时长 \(s,32s\) 的归一高斯环对径数据的负对数亲和度，则
\[
 \frac{-\log(E j_X/V)}{f},\quad
 \frac{-\log[(-\log E e^{-j_X})/V]}{f}
 \ \longrightarrow\ \frac{4\pi}{3}[2k(1-2\gamma)]^{1/4}.
\]
见[独立检查](math_tools/handoffs/2026-12-14/physical-lifeaudit103/README.md)、[抗磁比较](math_tools/handoffs/2026-12-14/physical-rigid103/DIAMAGNETIC.md)、[圆游走凸性及 Lean 核验](math_tools/handoffs/2026-12-14/physical-diaaudit103/README.md)、[条件归一和带电反例](math_tools/handoffs/2026-12-14/physical-ghost103/README.md)。附加观测后的费用为原 \(J\) **加上** \(-\log E_{\rm mid}e^{-j_X}\)，其中中间律由原两端的归一几何平均决定。该常数在 \(SU(2)\) 伴随表示取 \(k=2\)，圆群的带电实二维表示也有 \(k=1\)。这项小量本身不能给出原 \(J\) 的上界。

## 一个独立的余弦和问题

[五页英文稿](math_tools/handoffs/2026-12-14/physical-chowla103/chowla.pdf) 给出以下纸面推导。对任意 \(N\) 个互异正整数 \(m_i\)，
\[
 -\min_x\sum_i\cos(m_i x)>(N/164)^{1/3}.
\]
[正文与常数表](math_tools/handoffs/2026-12-14/physical-chowla103/README.md) 也允许系数有小幅偏移。见[文献比对](math_tools/handoffs/2026-12-14/physical-idemaudit103/SOURCES.md)、[预解核方法](math_tools/handoffs/2026-12-14/physical-horizon103/README.md)、[对偶改进](math_tools/handoffs/2026-12-14/physical-mean103/README.md)、[双尺度证明](math_tools/handoffs/2026-12-14/physical-wavelet103/README.md)。这个独立结果尚待外部审阅。对 Wilson 谱的[移用条件](math_tools/handoffs/2026-12-14/physical-chowla103/TRANSFER.md) 包括正性、频率与尾权限制。

## 复算

从发行包根运行

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B replay-all.py
```

共 22 个目录，余弦稿另跑一次移用检查。脚本核代数、有限实例、程序约束和指定的 Lean 命题。四维极限与实谱物理输入仍需依正文核对。见[本轮来源](math_tools/handoffs/2026-12-14/physical-rigid103/SOURCES.md)及[主目录输出](math_tools/handoffs/2026-12-14/physical-rigid103/CHECKS.txt)。没有新增生产链。
