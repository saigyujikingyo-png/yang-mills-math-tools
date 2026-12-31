# 第 315 轮　原峰右侧的完整纵动量矩与首指数折点

2026-12-31。承接 [#314](math_tools/handoffs/2026-12-15/physical-farangle314/README.md)。本轮只用同一历史上的解析和实谱条件。工作对象为四维各向同性纯基本表示 \(SU(2)\) Wilson，正边概率 Haar、反边取逆、每一正面一次，权为 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。一直保留真实时间键、整 Gauss 迹、实际整数重数、通量、指定支撑相和按各行实际四体积的共同减法。输入逐条列在 [F0](math_tools/handoffs/2026-12-15/physical-fullmoment315/Moment.md)、[P1](math_tools/handoffs/2026-12-15/physical-fullmoment315/Tilt.md)、[W1](math_tools/handoffs/2026-12-15/physical-fullmoment315/Sweep.md) 及 [A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)。特别保留普通 S1、\(X_nJ_n=O(1)\)、短时及下穿峰选取条件。每个固定有限物理菜单及分母在同一相容偶步原格兑现，先依原提取取晚外盒及其内充分细格，得到同史实表才延伸实参数。先固定充分大 \(m\)，再取下穿峰的任一充分晚层，最后才可对角增大 \(m\)。

## 此轮排除了什么

设 \(h=h_n=X+O(1)\)，原峰长边 \(T\sim m\log h\)。沿短轴 \(x\) 作时间，记 \(k\) 为长边的真实有符号纵整数，按所有副本计
\[
 \mathcal M(Y,x)=\frac{\sum k^2e^{x\mu_i(Y)}}{Z(Y,x)},\qquad
 Z(Y,x)=\sum_i e^{x\mu_i(Y)}=\sum_i e^{Y\lambda_i(x)},\qquad
 A(x)=\max_i\lambda_i(x).
\]
未写的两短边一般取一。此前严格的三次幂上端需要在 \(e^{bT}\) 截断。本轮给出三个范围不同的结论。

1. **原峰右侧已无需截断。** 固定 \(X_+>1\)，先选充分大的 \(m\)，对全部 \(1+C_0\log T/T\le x\le X_+\) 有 \(\mathcal M(T,x)\le C T^3\)。[F0–10](math_tools/handoffs/2026-12-15/physical-fullmoment315/Moment.md) 保留两次同角换基的实际时间和长边。[All G1–3](math_tools/handoffs/2026-12-15/physical-fullmoment315/All.md) 用实轴消失矩核把升阶不等式推至全频。[Signed](math_tools/handoffs/2026-12-15/physical-fullmoment315/Signed.md) 提供带符号的替代检验。
2. **不再允许整段六次幂饱和。** 置 \(L=\log h\)。在任意预定短边正紧段和任意 \(0<c<C\) 内，[W1–8](math_tools/handoffs/2026-12-15/physical-fullmoment315/Sweep.md) 给
\[
        \int_I\sup_{cL\le Y\le CL}\mathcal M(Y,x)\,dx=O(L^5).
\]
可以在同一盒的三种短边换轴上同时使用。沿任何固定短边坐标线，达到 \(\eta L^6\) 的点可用 \(O(\eta^{-1/2})\) 个长 \(O(1/(L\sqrt\eta))\) 的区间覆盖，\(K/L\le\eta\le C_2\)，见 [S1](math_tools/handoffs/2026-12-15/physical-fullmoment315/Sharp.md)。不需在长边上预选时间网。原峰邻域还有一张由普通首簇构造、只有 \(O_m(\log T)\) 段单调区间的共同上包络，见 [H2–9](math_tools/handoffs/2026-12-15/physical-fullmoment315/Horizon.md)。
3. **持续饱和须在首指数处出现折点。** 在原形状取局部一致极限 \(A_\infty\)，设左右斜率之差为 \(\Delta\)。[H10–14](math_tools/handoffs/2026-12-15/physical-fullmoment315/Curvature.md) 给出
\[
 \limsup\frac{\mathcal M(T,1)}{T^6}\le
 \frac{\Delta^2}{16\pi^2}.
\]
还须有 [R1–8](math_tools/handoffs/2026-12-15/physical-fullmoment315/Rigid.md) 的同一三维支撑向量，第一坐标落在两侧斜率的严格内部且有负的统一上端。若只测普通盒，在 \(s=T^{-1/2}\) 有 \(A(1+s)+A(1-s)-2A(1)=O_m(T^{-1})\)，则已有 \(\mathcal M(T,1)=O_m(T^5)\)。[R9](math_tools/handoffs/2026-12-15/physical-fullmoment315/Power.md) 另列有限层的可核费用。按副本计的普通首、次根之差为 \(g\)，有 \(\mathcal M(T,1)\le C_m T^5(1+T/(1+T\min(g,1)))\)。[等号稿](math_tools/handoffs/2026-12-15/physical-fullmoment315/Head.md) 还把 \(\Delta\) 缩到正极限热权支撑上的斜率直径。该式正等号迫使三组热权为 \(1/4,1/2,1/4\)，压缩后的两矩阵交换。

## 证明线路及边界

[原峰混合二阶导 P1–8](math_tools/handoffs/2026-12-15/physical-fullmoment315/Tilt.md) 先对同一 \(x\) 插值**未归一化**的纵矩。左侧早热时间必须扣去整个平台。右侧已由有限首簇主导，用矩阵指数的二次变分保留所有非对角项。两端的首指数线性抵消，得到 [G1–2](math_tools/handoffs/2026-12-15/physical-fullmoment315/Profile.md) 中全实轴上的方差下障碍。W1 进一步统一可比长边的方差。S1 只取三个普通首指数，以双边矩阵序及热权证明，不要求首根单重。[H1](math_tools/handoffs/2026-12-15/physical-fullmoment315/Peak.md) 独立区分 \(Z(T_x,x)=2h\) 与 \(Y\ge2\) 上的热容极大时刻，后者为 \(T_x+4/(T_xA(x)^2)+O_m(T^{-2})\)。这里用 A277.2 的簇控制，未从 [#117 T5](math_tools/handoffs/2026-12-15/physical-heat117/TRANSITION.md) 推计重。

[标量对照](math_tools/handoffs/2026-12-15/physical-fullmoment315/Model.md)、[多次折返的矩阵和正键反例](math_tools/handoffs/2026-12-15/physical-fullmoment315/Folds.md) 以及 [Horizon 末段](math_tools/handoffs/2026-12-15/physical-fullmoment315/Horizon.md) 检查三种过强推论。只有方差与实角正性时，仍能在宽 \(1/T\) 的区间内留下高 \(T^6\) 的尖峰。F5 是待证的多层比较。单一收缩次序和任意大块的矩阵代数均不足。

**未闭合的物理输入。** 以上只削掉远频矩在右侧、整段或无折点处的部分逃逸方式。尚未在一般原峰给完整三次幂，未排除全零堆积，也未给原低温费用或 Scale114 有限纵长 32。紧致 \(U(1)\) 或三色自由 Maxwell 的纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(2\pi\)，固定 \(Y\) 让 \(x\to\infty\) 时给零。没有从短边平均切换这两个限序。本轮的热迹、凸性与有限层几何未排除 Banks–Zaks 或热边界 \(\mathcal N=4\) 的共形标度。固定 \(Z_c=1/T_c\) 的三维 Ising 临界行为也不能由区间例外集估计排除。尚无原物理正隙结论。

## 复算与外部核对

本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。五入口的顺序为 [moment](math_tools/handoffs/2026-12-15/physical-fullmoment315/moment.py)、[tilt](math_tools/handoffs/2026-12-15/physical-fullmoment315/tilt.py)、[rigid](math_tools/handoffs/2026-12-15/physical-fullmoment315/rigid.py)、[core](math_tools/handoffs/2026-12-15/physical-fullmoment315/core.py)、[horizon](math_tools/handoffs/2026-12-15/physical-fullmoment315/horizon.py)。[Checks](math_tools/handoffs/2026-12-15/physical-fullmoment315/Checks.md) 列第一项的对照表。core 另含 5940 组有理式、7200 个跨热时比较、5760 组三点矩阵界、288 组二阶导和 48 组双斜率浓缩测试。矩阵和热容的浮点测试仅用于查错。[Lean 4.32](math_tools/handoffs/2026-12-15/physical-fullmoment315/Audit.lean) 严格核验标量配方、权、插值、分差和区间计数，未形式化同史几何、解析延拓、谱选取或弱收敛。

本轮核对 [OpenAI 数学仓库固定树](https://github.com/openai/math/tree/0364b3e06d1c3b91010358658966a9ae79491f15)。[格点 Yang–Mills 流的稳定性稿](https://arxiv.org/pdf/2612.48297) 第七节的临界小初差和 [张量重整化综述](https://arxiv.org/pdf/2612.06189) 中的张量收缩可分开试验，均未作为本轮定理输入。当前最直接的下一个检验是固定斜盒上多层传递的复谱虚部。单测普通谱不足以决定它。
