# 第 292 轮　由同圈信息和预算差识别峰头能差

2026-12-30。四维原基本表示 \(SU(2)\) Wilson 作用，正边概率 Haar，保留空间片与真实时间键。结论均为 [A277.1–15](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 产生的主峰上必要条件。普通 S1 为标准空间全尾 \(X_jJ_j=O(1)\)，尚未证明。只有另假定固定正紧空间族的全零三动量根在趋零窗无界、沿普通上升引理用同一提取，才取 [Traces 首节](math_tools/handoffs/2026-12-15/physical-profile292/Traces.md) 的立方 \(X,L=\log X,m,T,c\)。每个有限物理前缀先列出形状、余量、片位和分母，同史先细化再扩原外盒，最后走物理层。固定网的混合位置由预定菜单给出。实谱只用于标量估计，转移的正性只在真整步调用。

## 1　只需整圈和半圈的检验

取[细网空号支](math_tools/handoffs/2026-12-15/physical-profile292/Profile.md) \(P\)，\(\mu\) 为未筛选峰圆，\(F=[i_\mu(z_0:z_{T/2})]_0^L/L\)。这里 \(z_v\) 是真实时间片，\(i_\mu\) 为同一圆的实得对数密度比。对单位周期上的预置窗口 \(D\) 定义
\[
 U_D=\frac1n\sum_{j/n\in D}
 \left(\frac{[i_\mu(z_{ja}:z_{(j+8)a})]_0^L}{L}-F\right)_+ .
\]
只需要整片或对应的四步和六步环。首、二矩均可用 \(2E_\mu\) 替换 \(E_P\) 并付 \(o(1)\)。以整圈长度归一，设 \(V=\operatorname{Var}_P U_{[0,1)}\)，\(B=\operatorname{Var}_P(U_{[0,1/2)}-U_{[1/2,1)})\)。

1. \(V\to0\) 时每个固定正长度窗的分数平均都集中，两种预算的最优曲线一致接近。
2. \(V\) 有正余量而 \(B\to0\) 时，仍可能保留一个非退化的整圈随机常数。此时 \(cT\le L-\eta\)，有第二份全零动量根 \(Tw_2=O(1+\log m)\)，允许真空重数。
3. \(B\) 有正余量时，有两份低根 \(p,q\) 满足
\[
      Tw_p,Tw_q\le2\log m+O(1),\qquad
           0<c_0\le T(w_q-w_p)\le C_0.
\]
单个重根无法承担该信号。\(w_i\) 是立方边长单位的传递能。没有指定哪一根是真空。

这三项在所需子列上判读。[WP1–6](math_tools/handoffs/2026-12-15/physical-profile292/Windows.md) 给出独立入口。以 \(L^2\) 作预算单位，在相同原片对上比较平均预算和固定码本能降低多少条件互信息。时距 \(3/32\) 时两条最优收益曲线从零到一的面积差乘四就是窗口方差，直接用未筛选圆则乘八。其余整数矩可由加权面积得到，所有有理窗的曲线一起确定极限随机测度。[WP7–14](math_tools/handoffs/2026-12-15/physical-profile292/Recover.md) 把顶端低能差上的加权测度反演出来。有限个预算和窗口可用移位矩阵在有余量时下控互相分离的非零能差数。即使没有优化任何通信方案，原片上的有界分数也给同一检验。没有从可见部分推回全谱。

## 2　时间、空间、更新三个层次

* [PI1–65](math_tools/handoffs/2026-12-15/physical-profile292/Identity.md) 给 \(8a\le d\le T/2\) 的整片曲线 \(2I_\mu(z_0:z_d)=L+e^{-cd}\mathcal H+o(L)\)，对任意 \(d\) 保持同一个原分母。给两条完整臂时可以保留两个间隙的贡献。对一组缺固定正空间带的局部盒，给出整条补弧上端、同号后验、四方向同时可读的费用以及保住平移阵列的真更新秩。第 117 轮 T5 只控热权。这里沿用 A277.14 的另一次计重，不把 T5 当作窄带宽度证明。
* [PV1–8、13](math_tools/handoffs/2026-12-15/physical-profile292/Prune.md) 还需文首列出的近层、无严格初值和聚点前件。在可收缩几何，令 \(n_0=m^{2-\epsilon}\)，单猜错误至少为 \(n_0/X\) 的常数倍，截断信息缺额至少为 \(n_0\log(n_0)/X\) 的常数倍。回到主峰的[逐样本秩检验 PV9–12](math_tools/handoffs/2026-12-15/physical-profile292/Tail.md) 不需这些额外聚点前件。这里的谱是保留更新的谱，不能充当时间传递谱。两份核查分别见 [Verify](math_tools/handoffs/2026-12-15/physical-profile292/Verify.md) 和 [Audit](math_tools/handoffs/2026-12-15/physical-profile292/Audit.md)。
* [TP1–23](math_tools/handoffs/2026-12-15/physical-profile292/Traces.md) 处理缺带盒和整片混排、多处驻留段、真实时间谱头。WP 的峰头反演使用 [TP10](math_tools/handoffs/2026-12-15/physical-profile292/Trace.md) 和 [TP12–20](math_tools/handoffs/2026-12-15/physical-profile292/Head.md)，含有负元的谱余项不能作为正概率处理。各页同名局部记号按页首定义，例如这里 \(B\) 为半圈差方差，PI62 的 \(B\) 为单位圆盒片信息。

## 3　界限和复算

[四轴有限局域模型](math_tools/handoffs/2026-12-15/physical-profile292/Obstacle.md) 未给同一 Wilson 历史。[双峰头模型](math_tools/handoffs/2026-12-15/physical-profile292/Control.md) 的所有正时间转移都逐元正，能承载宏观波动。因而只靠正时间半群无法排除第三项。必须另证原作用不容许这些读数，或找出与同史换轴矛盾的测量。本轮没有排尽全零根、证明低温上端或通过单尺度 32。

按[三类对照](math_tools/handoffs/2026-12-15/physical-profile292/Identity.md)使用。紧致 \(U(1)\) 或三色 Maxwell 的方盒 \(x=Y\) 与固定 \(Y,\ x\to\infty\) 的纵向 \(2\pi/x\) 模分开。固定形状的尺度不变有限热表没有这里发散的 \(X\)，不能借此排除 Banks–Zaks 候选或热边界 \(\mathcal N=4\)，更不适用带符号超迹。固定物理短边 \(Z_c=1/T_c\) 的三维 Ising 临界检验不能换成同比扩大的立方峰列。新的波动检验均未证明能把四维真实动力学从三类模型中分开。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。[原核](math_tools/handoffs/2026-12-15/physical-profile292/first.py)、[交叉表](math_tools/handoffs/2026-12-15/physical-profile292/verify.py)、[多片](math_tools/handoffs/2026-12-15/physical-profile292/head.py)、[预算](math_tools/handoffs/2026-12-15/physical-profile292/gains.py)、[能差](math_tools/handoffs/2026-12-15/physical-profile292/recover.py) 五个入口均不启动新场。预算复算含 36,864 份整数优化、1,092 个极化式和 320 组独立积分。能差复算含 324 组正传递窗口、270 组二阶差分及 840 个有理矩阵子式。[Lean 4.32](math_tools/handoffs/2026-12-15/physical-profile292/Audit.lean) 核对 51 条有限和及标量，不覆盖测度极限或上游假设。工具链缓存只读，三座冻结库不动。
