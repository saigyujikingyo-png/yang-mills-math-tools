# 第 289 轮　墙上的角场怎样进入两个热窗

2026-12-30。接 [RB19–21](math_tools/handoffs/2026-12-15/physical-fourpath286/Bridge.md)、[HG2–4](math_tools/handoffs/2026-12-15/physical-hinge284/README.md)、[ST4](math_tools/handoffs/2026-12-15/physical-stagger285/Stagger.md)。本轮处理普通 S1 有界支，允许读改动层附近的未改墙键。给出由一对非负原场词替代的充分条件，以及一种会在原圆出现、但在热窗配对中失去质量的选址方式。

## 1　两端用同一控制

记每单位物理长度含 \(k\) 格，\(L=\log k,\ \rho=\beta/L=O(1),\ \beta\to\infty,\ \ell=1+\log\beta,\ R\asymp\sqrt{\beta/\ell}\)。取二幂 \(R\)。沿 [原历史与口径](math_tools/handoffs/2026-12-15/physical-wallcap289/Boxes.md) 先固定物理菜单和两个正热窗，过同一提取再升物理层。只在一堵真墙上的预定层改时间键，层间全局循环格距至少 \(40R+100\)。控制、所用原键和边界留在有固定正余量的短时间带内。原表的规平均要满足 SKT6，直接给左乘表时只能用未改控制决定表值。逐层校正共同中心号后记转动为 \(g_i\)，下端切向键为 \(V_e\)。计所有改层
\[
 E=2\sum_{e=ij}|g_iV_e-V_eg_j|^2,\quad
 \theta_i=\arccos\Re g_i,\quad m=\sum_i\theta_i^2 .
\]
下面任一充分条件给同一裸格上的 \(G_+,G_-\ge0,\ G_++G_-\le1\)，横宽至多 \((R+4)\lceil k^{3/4}\rceil\)，时间带两头各增至多 \(20R+40\) 格。对通过筛选的原表 \(K_{\rm in}\)，写 \(\tau\) 为整层中心翻转，\(V_G\) 为原开段按 \(G\) 加权的核。有
\[
 \|\Pi_1(K_{\rm in}-V_{G_+}-V_{G_-}\tau)\Pi_2\|
   \le C_p(k^{-1/12}+Rk^{-1/4}+k^{-p/2}+k^{-\eta}).               \tag{W1}
\]
\(p>0\) 事先给定，\(\eta>0\) 与小常数依固定余量等选取。共同截断只付一次。不同掩膜可以有不同的词。接 [SKT1](math_tools/handoffs/2026-12-15/physical-socket261/README.md) 时，仅对在原记录上不可区分的完整原列组传递相应的中心混合，系数和至多一。去掉输出窗、令和恰为一均另有条件。

## 2　直接可用的筛选

* **单个后选位置。** 在某一层只动一只切向方盒，核心半边 \(n\)，可在看完未改控制和 \(g\) 后任选位置。令 \(h=\log(1+\rho n^2)\)。若
\[
       n^2\le L,\qquad \rho n^4\le C L h,\qquad h E\le c ,
                                                                    \tag{W2}
\]
则有 W1。小到 \(\rho n^2\le1\) 时直接付首墙即可。另有 \(\rho n^4\le C L\ell,\ \ell E\le c\) 的版本。见 [CR1、CR10](math_tools/handoffs/2026-12-15/physical-wallcap289/Review.md)。
* **许多分离的方盒。** 每套内核心的四倍放大盒同层互不相交。规定 \(H\ge1\)，预置至多 \(\exp(C_0HL)\) 套位置，实际表可按近处控制和表值选择一套。盒内转角可在原格上任意依赖这些变量。只要
\[
      H^2\ell E\le c,\qquad
      \rho\sum_{i:\,\rho n_i^2>H^2\ell} n_i^4\le C_0 H^2 L\ell ,  \tag{W3}
\]
就有 W1。只需计入被求和的盒，小盒保持空环即可。若 \(H\ge\sqrt{\beta/\ell}\)，RB19 已收。允许 \(H=1,\ \rho\asymp1,\ n_i\asymp L^\zeta,\ 0<\zeta<1/4\) 时预置 \(k^{O(1)}\) 套，每套有 \(O(L^{1-4\zeta}\ell)\) 个分离位置。[WC1–11](math_tools/handoffs/2026-12-15/physical-wallcap289/Cap.md) 先证明统一面能与选址估计，[CR3–11](math_tools/handoffs/2026-12-15/physical-wallcap289/Review.md) 用更短的法向深度和实际角平方放宽，包含 W2、W3。若盒子在全格任意独立后选，也可取 \(H\) 为盒数，或直接核 [AJ1](math_tools/handoffs/2026-12-15/physical-wallcap289/Joint.md) 的非均匀代价。计数可以改为所选几何与原面价的互信息，此时误差另加 CR8。
* **无支撑条件。** 检查 [IB2](math_tools/handoffs/2026-12-15/physical-wallcap289/Background.md) 的同一份正二次型是否足够小。允许在一个转动的对数中同时用 [WA1](math_tools/handoffs/2026-12-15/physical-wallcap289/Wall.md) 的过去墙平移差、[AS1](math_tools/handoffs/2026-12-15/physical-wallcap289/Spectrum.md) 的下端协变谱和一个直接付费的剩余项。固定小背景和小盒的非交换乘积按 [IP1–9](math_tools/handoffs/2026-12-15/physical-wallcap289/Product.md) 原顺序处理，需要两次换元，不能把指数积改成可交换和。
* **允许盒外有任意转动。** 若 \(\ell E\) 足够小，且至少固定正比例的 WA1 由固定数目的半边 \(L^\alpha,\ \alpha<1/4\) 的盒子所承担，用 [IL1](math_tools/handoffs/2026-12-15/physical-wallcap289/Local.md) 和 WA3。该结论不要求把盒外角幅压小。免支撑的真实条件检验见 [IC3–9](math_tools/handoffs/2026-12-15/physical-wallcap289/Center.md)。它需要原控制下的两个端点条件副本，若只获得消失的方向尾概率，W1 的末项相应改为消失量。

## 3　删去的分支及未完处

[RC4–8](math_tools/handoffs/2026-12-15/physical-wallcap289/Radial.md) 和 [SP1–9](math_tools/handoffs/2026-12-15/physical-wallcap289/Spike.md) 在 \(\beta\asymp L\) 给出尖峰。允许读近处原键时，在原场中几乎总能选到 \(E\asymp\kappa^2/\ell^3\)、而过去墙费用 \(\mathcal A_R\asymp \kappa^2 L\) 的位置。对这些成功配对，任意固定 \(\kappa>0\) 都有 [WI2](math_tools/handoffs/2026-12-15/physical-wallcap289/Boxes.md) 的正幂质量上端。只看原场出现概率会误判。

[IA1–13](math_tools/handoffs/2026-12-15/physical-wallcap289/Arcs.md) 用真实两端分别补齐内部，[IS1–17](math_tools/handoffs/2026-12-15/physical-wallcap289/Score.md) 用真实作用的一阶导数之差检测共同过去墙上的二次极小值。大导数只在一端换元。余下的角场按 [IW4–10](math_tools/handoffs/2026-12-15/physical-wallcap289/Slot.md) 回到开核。给定同一控制，用径向截断，Jacobian 对数有 [WD1–5](math_tools/handoffs/2026-12-15/physical-wallcap289/Det.md) 的全层上界
\[
             |\log J_z|\le C_p z^2(1+\log R)m
                              \le C'_p z^2 L\ell E.               \tag{W4}
\]
第二步在 IL2 的原下端好集和相应小能量内使用。因此在 \(\ell E=o(1)\) 时，即使全部改层都参与，也可把该项做成 \(o(L)\)。对弥散支，尚未把 IS9–13 中配到真实大体积面的误差降到所需量级。这是原作用上仍要解决的步骤。未证明低温统一上界或物理质量隙。

其它证明及复算见[核查与适用范围](math_tools/handoffs/2026-12-15/physical-wallcap289/INPUT.md)。局部条件和推导编号沿用各页。W1–4 限本稿。
