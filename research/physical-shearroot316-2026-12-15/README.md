# 第 316 轮　两条中线的联合平衡与完整纵向二阶矩

2026-12-31。沿 [#277](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#310](math_tools/handoffs/2026-12-15/physical-longangle310/README.md)、[#312](math_tools/handoffs/2026-12-15/physical-angleshift312/README.md) 至 [#315](math_tools/handoffs/2026-12-15/physical-fullmoment315/README.md) 的同一历史。长边 \(T\)，另外三边 \(x,y,z\) 留在预定正紧盒，热时间 \(x\)。\(k_i\) 是沿长边的真实整数，\(\mu_i\) 是共同实际体积减法后的指数。对充分晚层和充分大 \(T\)，
\[
 \boxed{\quad\frac{\sum_i k_i^2 e^{x\mu_i}}{\sum_i e^{x\mu_i}}
                      \le C T^3 .\quad}
\]
这包括原热容峰心和两侧。此前 [#315 F0](math_tools/handoffs/2026-12-15/physical-fullmoment315/Moment.md) 只在峰右离开 \(O(\log T/T)\) 边界层后给全频三次幂。现在无需删去任何大整数，亦无需沿短边积分。给定任何实际位移 \(o(T^{-1/2})\)，普通迹与平移迹之比趋于一。

## 最短证明路线

1. [Mixed M3–M8](math_tools/handoffs/2026-12-15/physical-shearroot316/Mixed.md) 在原剪切格上构造带整重数的复层根 \(r_i(b)\)。沿 \(A=(1,b), C=(b,1)\) 穿层，从有理分步的真迹识别倒根。只在零倾角使用普通正谱，正的面权不保证一般剪切层自伴。
2. [Window W3–W5](math_tools/handoffs/2026-12-15/physical-shearroot316/Window.md) 识别一次竖层的二次幂迹。[Mirror (2)–(7)](math_tools/handoffs/2026-12-15/physical-shearroot316/Mirror.md) 把竖层的两半再分，在**一个共同空间**上调平含三组指标的两只正矩阵。取实有理小倾角，得到
\[
 \sum_i |r_i(b)|^s\le
       e^{|b|a} Z\big(s(1-b^2)-|b|,1\big),
 \qquad s\in\mathbb Q,\quad s(1-b^2)>|b| .
\]
\(a\) 是普通单位短截面的首指数。此处写热时间为一。[Recheck](math_tools/handoffs/2026-12-15/physical-shearroot316/Recheck.md) 独立复核指标、周期格、简并和共同空间的范数界。
3. [End E2–E10](math_tools/handoffs/2026-12-15/physical-shearroot316/End.md) 只用上一步的 \(s=2\)。在有限格先扣去二次幂迹实部，保留平方虚部的总和，再作下极限。取 \(H=2+h_n,\ |b|\le c/H\)，有 \(\sum(\Im r_i)^2\le C\)。用 \(r^2(1-r)\) 去平台，正则行列式在任意固定圆盘一致有界。整时的奇导数为零，得以消去正实极点。实差商和小盘粗界把代价压到任意预定 \(H^\varepsilon\)。
4. [End E11–E12](math_tools/handoffs/2026-12-15/physical-shearroot316/End.md) 把混合导数送回普通真平移，消去热容和未知交叉导数。非整数长边只需一张邻近整数表。超大平台用普通凸性和 [A1](math_tools/handoffs/2026-12-15/physical-longangle310/Axis.md) 补齐。[Wide W16–17](math_tools/handoffs/2026-12-15/physical-shearroot316/Wide.md) 给紧盒统一性与小位移结论。

## 反查与独立支路

保留发现联合平衡之前的必要性检验，文中的待付矩阵界以本目录 [Mirror](math_tools/handoffs/2026-12-15/physical-shearroot316/Mirror.md) 与 [End](math_tools/handoffs/2026-12-15/physical-shearroot316/End.md) 为准。[Prism](math_tools/handoffs/2026-12-15/physical-shearroot316/Prism.md) 给第一次切割，[Cylinder](math_tools/handoffs/2026-12-15/physical-shearroot316/Cylinder.md) 展示单腿平衡的代价。[Charge](math_tools/handoffs/2026-12-15/physical-shearroot316/Charge.md) 和 [Finite](math_tools/handoffs/2026-12-15/physical-shearroot316/Finite.md) 从复谱穿越反推所需的短圆余量。[Branches](math_tools/handoffs/2026-12-15/physical-shearroot316/Branches.md)、[Lifts](math_tools/handoffs/2026-12-15/physical-shearroot316/Lifts.md)、[Family](math_tools/handoffs/2026-12-15/physical-shearroot316/Family.md)、[Review](math_tools/handoffs/2026-12-15/physical-shearroot316/Review.md) 分别检验分母、对数及多重根计数。[Center](math_tools/handoffs/2026-12-15/physical-shearroot316/Center.md) 处理零倾角的真实重建，[Marked](math_tools/handoffs/2026-12-15/physical-shearroot316/Marked.md) 保留一个标记，[Packet](math_tools/handoffs/2026-12-15/physical-shearroot316/Packet.md) 检验脱离真实换轴后只看有限根的局限。这些支路不作为额外假设。

## 适用范围

原四维各向同性纯基本表示 \(SU(2)\) Wilson，正向边概率 Haar，反向取逆，每个正向面计一次。完整时间键、Gauss 迹、平移、通量、整数重数、指定支撑相与共同四体积减法均保留。普通 S1 的同史实表、紧盒、短时、\(X_n J_n=O(1)\) 等上游输入沿用原稿。每批先定有限物理布局、分母和精度，再取充分晚外盒与盒内充分细格，实表上变长及升物理层。峰应用先定充分大的 \(m\) 再取晚峰。没有将有理分母无界的极限移到原格之前。

这个上端对全零动量根的个数没有约束。它还允许极少的热权在极大的整数上。固定 \(Y\) 令 \(x\to\infty\) 时，三色 Maxwell 的纵模 \(2\pi/x\) 可以趋零，方盒 \(x=Y\) 则有 \(Y E=2\pi\)。本轮二阶界无法排除这类模式、紧致 \(U(1)\)、Banks–Zaks 或热边界 \(\mathcal N=4\) 的共形行为，也没有控制 \(Z_c=1/T_c\) 的三维 Ising 临界盒。没有证明低温费用、有限纵长 32 或原相正隙。

## 核算与来源

本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。13 个入口覆盖整数周期格、反射、复根与标量估计，含浮点对照。[Audit.lean](math_tools/handoffs/2026-12-15/physical-shearroot316/Audit.lean) 核验 51 条有限和或标量声明及依赖公理。整个谱极限与四维物理前提未形式化。未改动原三座封箱，未开生产链。

[既有 32 份公开件](math_tools/handoffs/2026-12-15/physical-shearroot316/Published.md) 按固定提交登记。复查 [OpenAI 12 月 25 日数学更新](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15) 后，本轮取用的数学输入仍是上列同史原稿与本目录的有限格证明。外部结果没有替代 Wilson 的动力学估计。
