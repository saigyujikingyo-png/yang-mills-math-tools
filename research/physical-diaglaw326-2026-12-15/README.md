# 第 326 轮　保留两根横向真整数的临界带限

2026-12-31。沿 [#277 A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 的普通 S1 无界支、全零近零堆积反设及其下穿峰。四维各向同性基本表示 \(SU(2)\) 原 Wilson 作用，完整原 Gauss 迹、真实时间键、真实平移及所有整数重数。斜切用同奇偶层的两步正核与半面高斯。保留指定相和实际四体积减法。每组相容几何、分母和偶步先在有限菜单内固定，再按原提取加细与扩盒，在同一历史的实表计算后升层。用 [#325](math_tools/handoffs/2026-12-15/physical-twoarc325/README.md) 的记号。固定充分大的 \(m,\ Y/T\asymp1,\ x=1+v/T,\ |v|\le v_0\)，\(a\to 1/m>0\)。观察对象是反设给出的峰列。

## 能排除的行为

以 \(e^{aYx}\) 归一，删 [#322 R1](math_tools/handoffs/2026-12-15/physical-hardzero322/Review.md) 真平台批与 [#325 One (L1)](math_tools/handoffs/2026-12-15/physical-twoarc325/One.md) 的至多固定份全零根。记普通表的其余热权 \(p^\circ(k,L)\)，纵整数 \(k\)，横整数 \(L\in\mathbb Z^2\)。取任意固定 \(\epsilon>0\)，固定光滑窗 \(\phi\) 在 \(|t|\le1+\epsilon\) 等于一，在 \(|t|\ge1+2\epsilon\) 等于零。令 \(\check\phi(y)=\int\phi(t)e^{-2\pi i t y}dt\)。则
\[
 \boxed{\quad
 \sum_{k,L}\left|p^\circ(k,L)
       -\frac1Y\sum_j \check\phi((k-j)/Y)\,p^\circ(j,L)\right|
                            \le C Y^{-\delta},\quad\delta>0.\quad}
\]
因此按每个横整数对分别挑选纵平移 \(n_L=o(Y)\)（一致），整表绝对差之和趋零。对任意随横整数选择的中心，物理动量格 \(2\pi k/Y\) 平移后铺满小格，每个模糊收敛子列还有局部 \(L^1\) 收敛。[Global (G1)–(G10)](math_tools/handoffs/2026-12-15/physical-diaglaw326/Global.md) 给出证明。带限逼近允许有符号卷积核，没有在每个横标签内单独归一。

[Sharp (S1)–(S10)](math_tools/handoffs/2026-12-15/physical-diaglaw326/Sharp.md) 的独立推导进一步允许 \(\epsilon=r\) 按层趋零。若 \(r\log Y\to\infty\)，用固定剖面缩放过渡区，外带误差为 \(O(Y^{-\sigma}+Y^{-r})\)，\(\sigma>0\)。从 \(F-C\) 换到 \(p^\circ\) 时 (G1) 的常数误差至多再乘 \(1+O(\log^2 Y)\)，已并入第一项。没有证明 \(r\log Y=O(1)\) 时的边界结论。

## 证明分工

1. [Diag](math_tools/handoffs/2026-12-15/physical-diaglaw326/Diag.md) 先在无横空间缝的斜矩形上用整数倍网、计重及插值比较。独立稿 [Twist](math_tools/handoffs/2026-12-15/physical-diaglaw326/Twist.md) 同时处理两条横空间缝，在任意压强差下以 \(a\) 归一，给出三张移位网共用的实际平台减数与同面积正方形读数。
2. [Net](math_tools/handoffs/2026-12-15/physical-diaglaw326/Net.md) 用 [#320 Full](math_tools/handoffs/2026-12-15/physical-subarc320/Full.md) 的纵向尾控制网间误差。三网留下分母有固定上界的有理角小窗。正系数反例说明仅凭这一步不能覆盖全圆。
3. [Near](math_tools/handoffs/2026-12-15/physical-diaglaw326/Near.md) 和 [Lift](math_tools/handoffs/2026-12-15/physical-diaglaw326/Lift.md) 先处理有限横群和斜纵整数。[Joint (J1)–(J10)](math_tools/handoffs/2026-12-15/physical-diaglaw326/Joint.md) 比较两网公共子群，去横混叠。所有固定小分母中至少为二的窗均有联合负幂上端。
4. 分母一仍含主信号。Global 第一节在 \(1/d\) 网换轴，分开热权变化和相位变化。只在固定谱上用高阶插值，逐角色以有限群同序比较再恢复三根真整数。Sharp 改用一条固定 \(1/B\) 缝消去整行，窗口按 \(1/\log Y\) 切段求和。

## 边界与复算

排除的是峰余谱的细振荡。尚未排除真平台内部全零堆积、动量不紧或四维低温费用过大。紧 \(U(1)\) 及三色 Maxwell 须另核平坦角与通量，方盒 \(x=Y\) 的 \(Y(2\pi/x)=2\pi\) 与固定 \(Y\) 后 \(x\to\infty\) 得零分开。Banks–Zaks 或热边界 \(\mathcal N=4\) 若固定形状同比放大时热表有界，不满足发散峰的输入。固定解禁闭短周期 \(Z_c=1/T_c\) 后三向放大的 Ising 临界限序也不同。没有在这些模型上用带限直接推隙，未证明真实 Wilson 普通 S1 或全相正隙。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。五个标准库入口含整数、有理、有限群和少量浮点检验。[Audit.lean](math_tools/handoffs/2026-12-15/physical-diaglaw326/Audit.lean) 的 28 条声明只核有限标量，包括列变换、网距、支配、插值误差缩放及平移合并。真实谱、极限交换、复解析与上游前件均保留为纸面推导或输入。无生产链。沿用 12 月 31 日同一轮外部检索，本文无新增外部定理输入。
