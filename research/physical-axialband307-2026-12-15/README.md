# 第 307 轮　换轴后的深负能窗、整数循环与大动量

2026-12-30。沿 [#302](math_tools/handoffs/2026-12-15/physical-peakturn302/README.md) 的同史下穿立方峰。新增 [C1–12](math_tools/handoffs/2026-12-15/physical-axialband307/Cycles.md) 可在一个接近 \(1/T\) 宽的共同能窗内，按根的整数重数排成余类循环。另有 [S27](math_tools/handoffs/2026-12-15/physical-axialband307/Windows.md) 在同一批根上保留深负指数、两个精确横向零、二次量级的长轴整数下端、热概率和重数。两批未必相同。

## 假设及限序

四维纯 \(SU(2)\) 基本表示各向同性 Wilson，正边概率 Haar，反边取逆，每面权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\) 一次。真实时间键、全 Gauss 迹、平移通量和整数重数、共同四体积减法和指定支撑相均保留。用 [A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#290](math_tools/handoffs/2026-12-15/physical-relay290/INPUT.md)、[原换轴和剪切前提](math_tools/handoffs/2026-12-15/physical-axialband307/Short.md)。沿普通全尾 S1 的 \(X_jJ_j=O(1)\)，用 A277.2 的固定正紧实表控制与 A277.5 的标记上升，反设 A277.4 的固定正紧形状中全零三维动量近零根计重无界。每层先列有限物理前缀及所需精度、分母和余量，在同一原提取中对充分晚外盒取充分细相容整步，然后升物理层。取固定充分大整数 \(m\)，选任意晚下穿峰及所需子列，末了才对角送 \(m\) 增长。

以立方边为一，\(X,L=\log X,T\sim mL\) 用 A277.3、9 的本地量。令
\[
    Z(T,x)=\sum_i e^{T\lambda_i(x)}=\sum_j e^{x\mu_j(T)},\qquad
    p_x(j)=e^{x\mu_j(T)}/Z(T,x).
\]
\(x\) 为一根短边，换轴后空间是 \((T,1,1)\)。\((k,l)\in\mathbb Z\times\mathbb Z^2\) 为该空间的三个平移动量整数。\(A_n(T)=\max\mu_j(T)\)，归首能量 \(E_j=A_n(T)-\mu_j(T)\) 非负。这里的负带是 \(\mu<0\)，共同减法不能改。\(B_n\) 按 [Short](math_tools/handoffs/2026-12-15/physical-axialband307/Short.md)，含 \(1/3\)、原峰换轴均值及两向压力项。

## 三个可以分别反查的条件

1. [T1–7](math_tools/handoffs/2026-12-15/physical-axialband307/Tilt.md) 给出左倾时长的峰头热尾、减去端点后的指数极限及重复时长的幂和检验。[证明](math_tools/handoffs/2026-12-15/physical-axialband307/Proof.md) 与 [小窗](math_tools/handoffs/2026-12-15/physical-axialband307/CellsTilt.md) 保留例外集。连续混合可由三时长排除一部分，见[例子](math_tools/handoffs/2026-12-15/physical-axialband307/Checks.md)。[R1–15](math_tools/handoffs/2026-12-15/physical-axialband307/Ranks.md) 先以旁观斜空间和 [横角二阶代价](math_tools/handoffs/2026-12-15/physical-axialband307/Transverse.md) 保证两个横向整数同时为零的热概率下端，再由[保留全部平移的整数换基](math_tools/handoffs/2026-12-15/physical-axialband307/Twist.md) 和[窗口反演](math_tools/handoffs/2026-12-15/physical-axialband307/Cells.md) 处理两种权。另见[直接插值](math_tools/handoffs/2026-12-15/physical-axialband307/Large.md) 和[独核](math_tools/handoffs/2026-12-15/physical-axialband307/Audit.md)。
2. [S1–7](math_tools/handoffs/2026-12-15/physical-axialband307/Project.md) 在原峰直接给双横零概率。[S8–14](math_tools/handoffs/2026-12-15/physical-axialband307/Seams.md) 给同一固定负带上的能量频带与余类指数误差。把这一条用于**累计整数计数**，按 [C1–8](math_tools/handoffs/2026-12-15/physical-axialband307/Cycles.md) 的谱根排序与带限上下测试，得到 C9–12。对 \(Q=o(hT),\ h=o(1)\)，存在一只共同宽 \(h\) 的深负窗，两个横向整数逐根为零，其中对每个 \(2\le q\le Q\) 和每一 \(r\bmod q\)，根数、原短边热权均为各自总量的 \((1+o(1))/q\)。该箱总根数至少 \(X^{1+B_n}e^{c_m R_*}\)，原热权至少 \(e^{-C_m R_*^2/T}\)，其中 \(R_*=\eta_n T\) 且 \(\eta_n\downarrow0\) 充分慢。每个 \(q\) 独立能把箱内 \(1-o(1)\) 比例的根排成同能量精度的完整 \(q\) 循环。在**未倾斜的原峰**还可直接在 C9 的稍宽带保住多项式热权。循环对角能量的交换子范数至多 \(h\)。只在谱空间实现了这些配对。
3. [S15–21](math_tools/handoffs/2026-12-15/physical-axialband307/Angular.md) 以实有理缝作插值，[S22–30](math_tools/handoffs/2026-12-15/physical-axialband307/Windows.md) 先在实际带内筛选再撤权。一个固定深带的同一批根满足
\[
 -D_mT\le\mu\le-B_n L-c_mT,\quad l=0,\quad |k|\ge c_mT^2,\quad
 \#\ge X^{1+B_n}e^{c_mT},\quad p_1\ge e^{-C_mT}.
\]
   [S31–35](math_tools/handoffs/2026-12-15/physical-axialband307/Bias.md) 给趋零偏置的截断指数矩下端。未把两个横向整数为零误作全部三维动量为零。实际长向动量 \(2\pi k/T\) 在这里仅被迫达到 \(T\) 阶，相应能量也可达 \(T\) 阶。

## 仍需证明的物理部分

若所有足够晚候选在上述任一条件上失败，可排除所用堆积反设。还缺这样的 Wilson 动力学上端，也没有从能窗循环得到原片局部可读的分类。下列对照均不能借本轮推出正隙。

* 紧致 \(U(1)\) 还须处理通量。三色 Maxwell 方盒 \(x=Y\) 上 \(Y E=2\pi\)，固定 \(Y,Z\) 后取 \(x\to\infty\) 则 \(YE=2\pi Y/x\to0\)。后者不蕴含紧形状内的堆积。
* 对 Banks–Zaks 和热边界 \(\mathcal N=4\)，固定比例共同放大若热表有界，则无本轮高秩前件。抽象正谱和整数反演本身不区分物质内容与边界条件。
* 固定 \(Z_c=1/T_c\) 的 Ising 解禁闭临界点可有大响应。其 \(Z_c/u_j\to0\)，不能换作四轴同比的任意晚下穿段。

未给普通 S1、单尺度 32 或指定相共同正隙。三库及七件原快照未改动。

## 离线复算

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。四入口为 [时长](math_tools/handoffs/2026-12-15/physical-axialband307/tilt.py)、[横角](math_tools/handoffs/2026-12-15/physical-axialband307/ranks.py)、[实角](math_tools/handoffs/2026-12-15/physical-axialband307/short.py)、[整数配对](math_tools/handoffs/2026-12-15/physical-axialband307/count.py)。最后一项核 48,000 个切口与箱、81,920 次独立重排、57,627 次移位、19,494 个余类节点；17,604 个包络取值只作浮点校验。[Lean](math_tools/handoffs/2026-12-15/physical-axialband307/Audit.lean) 只证 21 条标量和有限和式，逐一检查公理。谱延拓、带限估计、物理输入及极限未整体形式化。无新生产链。
