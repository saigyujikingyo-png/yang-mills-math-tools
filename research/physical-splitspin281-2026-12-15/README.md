# 第 281 轮　重合位置的一次联合右乘

2026-12-29。[方向与径向](math_tools/handoffs/2026-12-15/physical-splitspin281/Haar.md) · [小面、路径与原场](math_tools/handoffs/2026-12-15/physical-splitspin281/Shift.md) · [拆图判据](math_tools/handoffs/2026-12-15/physical-splitspin281/Forest.md) · [正负幂](math_tools/handoffs/2026-12-15/physical-splitspin281/Powers.md) · [保角与单方向](math_tools/handoffs/2026-12-15/physical-splitspin281/Route.md) · [大频率核查](math_tools/handoffs/2026-12-15/physical-splitspin281/High.md) · [选轴核查](math_tools/handoffs/2026-12-15/physical-splitspin281/Axis.md) · [来源及复算](math_tools/handoffs/2026-12-15/physical-splitspin281/INPUT.md)

上一轮只靠同步平移测不到同点两只群元的相对实迹。本轮允许它们在原地共读**同两张邻面**，用两面交换子同时右乘全部输入。每槽只需选正向或逆向。即使所有槽都在同一点，按固定比例分开每对符号列，就能检验对各槽独立 Haar 平均前后的完整差。

## 1　直接可用的式子

普通四维各向同性基本表示 \(SU(2)\) Wilson，全部原键、时间键和 Gauss 积分，正面一次。单位长度 \(k\) 步，总格数 \(k^{O(1)}\)，\(L=\log(2k)\)，\(B=1+\beta\)。活动维数 \(D=2,3,4\)，相应周期至少 \(C_N L^{1/D}\)。用 [M1](math_tools/handoffs/2026-12-15/physical-splitspin281/Shift.md) 的活动盒。槽 \(i\) 头尾偏移 \(d_i,a_i\)，独立 Haar 输入 \(g_i\)，真边同步搬运为 \(g_i\mapsto U_{x,y}^{a_i\, -1}g_iU_{x,y}^{d_i}\)。比较各基点上同一 Hilbert 空间值读数 \(F_x\)。真实输出可取**联合**密度的平方根。\(D_{\rm syn}\) 为原场平均的搬运差范数平方按正边求和除基点数。\(V_H\) 是原场和基点平均的去全 Haar 均值平方范数。

每盒在同头端的任意两槽，正负号 \(\epsilon_{x,i}\) 不同的比例至少 \(\rho>0\)。可用 \(O(\log(2+h))\) 行预表，\(h\) 为同头端最大槽数，也可看原场选符号。对 \(h\le k^A\) 可令每个基点只用一行。记
\[
 q_{x,i}=Q_{x+d_i}^{\epsilon_{x,i}},\qquad
 v_{x,i}=\epsilon_{x,i}\frac{B\,\Im Q_{x+d_i}}
                        {\sqrt{1+B^2|\Im Q_{x+d_i}|^2}} .
\]
\(Q\) 是 M1 的两张相反象限小面的群交换子。记 \(D_q\) 为一次联合右乘 \(g_i\mapsto g_iq_{x,i}\) 的读数差平方，\(D_v\) 为 \(g_i\mapsto g_i\exp(sv_{x,i})\) 在零处的导数平方。都按同一真场、基点及 Haar 积分。若逐场总均方至多一，且**全群**总梯度平方的均值至多 \(k^p\)，由 [R7–8](math_tools/handoffs/2026-12-15/physical-splitspin281/Route.md) 对任意固定 \(N>0\)
\[
 \boxed{\displaystyle
 V_H\le C_{N,\rho,p} L^\gamma
    [L^{2/D}D_{\rm syn}+\min\{B^2 D_q,D_v\}]+O(k^{-N}),
 \qquad \gamma=2\log2/\log\xi<2.275,\quad \xi^3=\xi^2+\xi+1.}   \tag{SP1}
\]
\(\xi>1\)。先对各自的共同事件用块界，再对 \(4J\) 截尾。单方向导数对**整个输出**作一次。对 WB 允许的联合条件试验，按 [H7](math_tools/handoffs/2026-12-15/physical-splitspin281/Haar.md) 用投影力的平方均值除四，必须保留所有交叉。到 Haar 混合输出律的平均 Hellinger 平方在 \(V_H,2V_H\) 之间，平均 TV 至多 \(\sqrt{2V_H}\)。

若有 \(B=O(L)\) 且两个差有固定负幂余量，便可去除方向、角度、相对实迹和全部更高阶联合信息。若只知角方向的正则性，应保留 [#280 O1](math_tools/handoffs/2026-12-15/physical-allspin280/Orbit.md) 的结论或另付共同平滑费用，不能直接对全部自旋截尾。SP1 的系数不含槽数，常数可依赖规模幂与固定分离率。符号表可逐场选择，不能依赖正在积分的独立 Haar 输入、输出或代表正在重抽的私键的未给信息。

## 2　检验的范围

| 原场可作的操作 | 用哪一条结论 |
|---|---|
| 只有同步移动 | [H12](math_tools/handoffs/2026-12-15/physical-splitspin281/Haar.md) 在森林上足够。每个环都有精确漏向 |
| 部分槽不动或符号列重复 | [拆图 (1)](math_tools/handoffs/2026-12-15/physical-splitspin281/Forest.md) 与 [R7](math_tools/handoffs/2026-12-15/physical-splitspin281/Route.md) 保留各同码合并类，只有拆图无环才保证全部平均 |
| 同头端用互异非零整数次幂 | [P2](math_tools/handoffs/2026-12-15/physical-splitspin281/Powers.md) 不多付最高次幂系数，实际角度可能大 |
| 只许读同一对邻面，角度保持原值 | [R1–4](math_tools/handoffs/2026-12-15/physical-splitspin281/Route.md) 只对轴作共轭，允许同头端用整数零。或用 R7 的正负号 |
| 可另外按槽独立随机取轴 | [R6](math_tools/handoffs/2026-12-15/physical-splitspin281/Route.md) 无需角谱截尾和对数幂，需按整个随机操作计费 |

单点自环 \(F=\Re g\) 的同步差为零，Haar 方差 \(1/4\)，右差仅 \(O(B^{-2})\)。故不能把 SP1 的小角右差按单位费用使用。两个相同码自环上的 \(\Re(g_1g_2^{-1})\) 还让两差同时为零。高频处只对每个固定整数作结论，不能放大成在全体无界整数中任意选取。

## 3　仍缺的 Wilson 输入

本轮排除的是一组测试的联合盲向。要消去 [#279 的公共号](math_tools/handoffs/2026-12-15/physical-turnclock279/README.md)，仍须先给出一个真实试验，使这些号的可见性确实落在受检变量的 Haar 方差中，并把同步差和至少一种整批右差压小。把输入取为与号完全无关的辅助变量时，方差本就为零。直接用未投影力的 [H9](math_tools/handoffs/2026-12-15/physical-splitspin281/Haar.md) 通常要按面积付费。没有证明统一低温费用、单尺度 32 或质量隙。

* 紧致 \(U(1)\) 与三色 Maxwell 的 \(Q=1\)，单自环字符即反例。方盒 \(x=Y\) 的 \(2\pi/Y\) 不妨碍固定 \(Y\) 后 \(x\to\infty\) 的 \(2\pi/x\to0\)。
* Banks–Zaks 和热边界 \(\mathcal N=4\) 对照没有 M4 所用的纯面条件积律。即使另有同样的方向判据，也未排除与所有操作无关的中性共形观测。
* 有限物理盒的 \(Z_c=1/T_c\) 上三维 Ising 方向可保留在这类中性读数中。无跨临界点的均匀声称。保留同一裸史和指定相，对每个固定有限正形状及正热长，先在各充分晚外盒取足够细格，随后送外盒和物理层，固定实表后才伸长纵轴。
