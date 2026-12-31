# 第 290 轮　三张原片分清整圈同号与局部驻留

2026-12-30。沿第 277 轮主峰。**同一只未筛选的 Wilson 峰圆有三种可相互校准的读数**。其中最短的一种只要三张片，同一轴两侧的互信息密度各算一次，按样本先相减再取绝对值。取半衰间距时，其均值的四倍是空号支驻留先验的截断熵，误差 \(o(L)\)。另一种只在一条给定整圈侧壁的柱内读两片。第三种把同一批标签送回原来的短桥和空间小盒。以下是排除某一类三维零动量堆积的必要条件，缺少相反方向的 Wilson 上端。

## 一　同一历史和物理限序

采用 [A277.1–15](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 及 [核查清单](math_tools/handoffs/2026-12-15/physical-relay290/Audit.md)。四维各向同性基本表示 \(SU(2)\) 原场，每根正边用概率 Haar，反方向读逆，面权 \(e^{-\beta(1-\operatorname{ReTr}U_p/2)}\) 各计一次。保留原时间键、完整 Gauss 迹、动量通量整数及全部重数、指定支撑相、换轴与平移、共同四体积减法和原上升输入。普通全尾 S1 在标准空间 \((4,8,32)\) 要求 \(X_jJ_j=O(1)\)，本稿没有验证它。先固定有限物理前缀、预设周期、网距、位置、分母和余量，在原外盒作相容整步细限，按同一提取扩外盒，最后升物理层。逐点正核、分色和条件分布都在相容实际格上使用。

若某固定正紧形状窗有 A277.4 的趋零能窗全零动量计重无界，则可选任意晚的立方主峰。以下限于这些峰，空间边长归一，真空归一热迹为 \(K\)，
\[
 X=K(1)^2/K(2),\quad L=\log X\ge e^{5m},\quad
 c=\log[K(1)/K(2)]\sim1/m,\quad T\sim mL,\quad m\to\infty.
\]
#117 T5 单独只给热权。用的是 A277.14 的 \(o(1/T)\) 窗和真短时正核。[原正核比较](math_tools/handoffs/2026-12-15/physical-peakrelay277/BRIDGES.md) 与 [SR4](math_tools/handoffs/2026-12-15/physical-relay290/Time.md) 的每次细分都要用同一个空间和同一套端色，\(B_\pm\) 同谱反查不能替代这一步。第 289 轮有界支的 \(L=\log k\) 在此不使用。

令 \(\mu=\mu_T\)，以 [SR4–6](math_tools/handoffs/2026-12-15/physical-relay290/Time.md) 的细网距 \(a=s/q,\ s\in[1/2,1)\) 取足够大的固定二幂 \(q\)。证明内以 \(P,P_+\) 记整圈报告分别为空和非空的条件律，各支概率 \(1/2+o(1)\)。正开窗先验 \(p_i\) 为峰头端权与第 \(i\) 个正向量的内积平方。只加总通过 SR4 的号，
\[
             \mathcal H=\sum_i p_i\min\{L,-\log p_i\},\qquad
             0\le\mathcal H\le (1+o(1))L .
\]
零权项为零。不加先验均匀、无重访或独立重置的假设。

## 二　三张片和一条柱

\(i_\mu(A:B)\) 表联合密度对两边缘积的实得对数比，方括号 \([\,]_0^L\) 为截入 \([0,L]\)。预选 \(r\) 使 \(car\to h\in(0,\infty)\)。取完整片 \(x_t\)，或每片全部四步、六步环，置
\[
 Q_\pm=[i_\mu(x_0:x_{\pm ra})]_0^L,\quad
 Q_2=\max(Q_+,Q_-),\quad Y=|Q_+-Q_-|,\quad \psi(h)=2e^{-h}-e^{-2h}.
\]
[两臂](math_tools/handoffs/2026-12-15/physical-relay290/Triple.md)及[三片读法](math_tools/handoffs/2026-12-15/physical-relay290/Observed.md)给
\[
 \begin{aligned}
 2E_\mu Q_\pm &= L+e^{-h}\mathcal H+o(L),&
 2E_\mu Q_2 &= L+\psi(h)\mathcal H+o(L),\\
 E_\mu Y &=(e^{-h}-e^{-2h})\mathcal H+o(L),&
 E_\mu|i_\mu(x_0:x_{-ra},x_{ra})-Q_2| &=o(L).
 \end{aligned}                                                   \tag{RL1}
\]
两侧均值相同。若先取均值再相减，信号为零。半衰位置 \(h=\log 2\) 使最后一个差分系数达到 \(1/4\)。

取预定空间带 \(C\)，宽 \(w\in(0,1)\)，绕满另两轴和时间，整圈侧壁给切向边。在带内只读时刻 \(0,ra\) 的两张私截面 \(A,B\)。给侧壁后令 \(p\) 为 \(\mu\) 的条件联合密度，以同一条件律独立重抽 \(A',B'\)，取
\[
 S=\left[\min\left\{\log\frac{p(A,B)}{p_A(A)p_B(B)},
                 \log\frac{p(A,B)p(A',B')}{p(A,B')p(A',B)}\right\}\right]_0^L.
\]
定义 \(G_{C,+}\) 为 \([0,ra]\) 中全部不同细网点对的此得分的最小值，反向同法。按[CC4–6](math_tools/handoffs/2026-12-15/physical-relay290/Scores.md)、[CC14–15](math_tools/handoffs/2026-12-15/physical-relay290/Observed.md)，在 \(h=\log2\)
\[
 \boxed{\quad E_\mu S\ \ge E_\mu G_{C,+}\ \ge wE_\mu Y-o(L),
 \qquad E_\mu\max(G_{C,+},G_{C,-})\ \ge\tfrac32wE_\mu Y-o(L).\quad} \tag{RL2}
\]
给第一份整场后各自重抽的边缘必须正确。右式的较大者也可换为 [RCY1](math_tools/handoffs/2026-12-15/physical-relay290/Column.md) 的一次三截面得分，误差 \(o(L)\)。因此当 \(E_\mu Y/L\) 有正余量时，一条预设带中的**最小**得分也必须留下正比例。固定 \(h\) 的其它系数、空间平移平均逐样本式及三向格室的截墙费用见 [CC](math_tools/handoffs/2026-12-15/physical-relay290/Through.md)。[TR1–2](math_tools/handoffs/2026-12-15/physical-relay290/Traverse.md) 将整圈平均的局部读数同同一份样本上短距离和对径的整片差分比较，允许在事件上积分。见[时间及空间的两种平均](math_tools/handoffs/2026-12-15/physical-relay290/INPUT.md)。

## 三　只看固定原桥

改在时间 \(0,3/32\) 读两片上的四、六步环，真信息密度记 \(A_T\)。取 [#282](math_tools/handoffs/2026-12-15/physical-slab282/README.md) 同一组 \(d=1,2,3\) 刀和两盒位置。以 \(S_{\rm br}\) 为各刀真交换得分之和，以 \(S_{{\rm box},T}\) 为该峰圆上两盒真交换得分。每次须保留已有条件，先前移掉的边积分。由 [AR13–15](math_tools/handoffs/2026-12-15/physical-relay290/Halving.md) 和 RL1，在 \(h=\log 2\) 有
\[
 \begin{aligned}
 E_\mu(A_T-S_{\rm br}-S_{{\rm box},T})_+ &= o(L),\\
 E_\mu A_T &= L/2+2E_\mu Y+o(L),\\
 E_\mu S_{\rm br}&\ge (L-I_{\mu_1}(U:V))/2+2E_\mu Y-o(L).
 \end{aligned}                                                   \tag{RL3}
\]
末行由峰圆的未截断两盒互信息恰为单位圆的一半到 \(o(L)\)，以及真分数至多互信息加一。即使 \(Y\) 很小，桥与两盒合计也要付 \(L/2-o(L)\)。在 \(E_\mu Y\) 为正比例时，RL2 和 RL3 同时成立。二者为同源必要条件，不累加成两份独立贡献。

[AR1–2](math_tools/handoffs/2026-12-15/physical-relay290/Tests.md) 给出在同一对端片上允许普通单位圆比较后的满额门槛。[SR1–3](math_tools/handoffs/2026-12-15/physical-relay290/Clockwork.md) 给单中片一次切割及两向、三向网墙的替代。[CT1–28](math_tools/handoffs/2026-12-15/physical-relay290/Visits.md) 处理回访、补弧、小分母和相对中心。筛掉的号不能任意重新纳入，见[同序反查](math_tools/handoffs/2026-12-15/physical-relay290/Counterexample.md)。[输入、资料和复算](math_tools/handoffs/2026-12-15/physical-relay290/INPUT.md) 给出各稿适用范围。没有把指定连续片附近的稀有试验解释成真实质量下端。
