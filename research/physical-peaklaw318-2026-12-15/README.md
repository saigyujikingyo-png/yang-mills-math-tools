# 第 318 轮　下穿峰的完整联合律和任意固定正倍数的短圆

2026-12-31。承接 [#316](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md) 和 [#317](math_tools/handoffs/2026-12-15/physical-momenttower317/README.md)。本轮排除一种可能的逃逸。在长圆上看不到的有限首簇，不能缩到固定正倍数后重新贡献任何一个固定阶的纵向动量矩。下文所有结论都以同一张普通实表为条件。

## 输入与直接读数

采用 [#277 A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#302 Heat (13)](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md) 的普通 S1、三维全零标记低根堆积反设及最后下穿选择。四维各向同性基本表示 \(SU(2)\) Wilson 原作用，正边概率 Haar，同一实际四体积减法。保留原时键、真实平移与换轴、全 Gauss 迹、整数重数、偶步、通量和指定支撑相。给定有限物理菜单、分母与误差后，充分晚的外盒内取充分细原格，沿同一提取得实表，再升层。先固定充分大的 \(m\)，后取晚层。本页内的小倍数极限放在物理层极限之后。

立方三条短边以一为单位，长边为 \(Y=\tau T\)，下穿峰 \(T\sim m\log X\)，平台 \(h=X+O(1)\)。交换长边为时间时首指数 \(a\to1/m\)，沿短轴作时间时同一谱给 \((\mu_i,k_i)\)，其中 \(k_i\) 为沿长轴的真实整数。两种切法只配迹。置
\[
       R_i=\frac{2\pi k_i}{Y\sqrt T},\qquad V_i=\frac{\mu_i}{T}.
\]
1. [Turn (1)](math_tools/handoffs/2026-12-15/physical-peaklaw318/Turn.md) 以相邻的**不同**头根的间隔 \(g\) 截到一，给
   \(E k^2\ge c_m T^2\max(1,g\log T)\) 于原峰，首根允许重复。若仅有二次幂，每条相应子列都必须有距首值 \(O_m(1/\log T)\) 的不同根。该式仍容许 \(E k^2/T^3\to0\)。
2. [Energy (21)–(25)](math_tools/handoffs/2026-12-15/physical-peaklaw318/Energy.md)、[Real (27)](math_tools/handoffs/2026-12-15/physical-peaklaw318/Real.md)、[Moments (28)](math_tools/handoffs/2026-12-15/physical-peaklaw318/Moments.md) 与 [V1 核对](math_tools/handoffs/2026-12-15/physical-peaklaw318/Audit.md) 给长段的有限根表、实倍数与任意固定阶未截断动量矩。普通舍去的正指数簇与余尾的误差先逐阶估计，不能在发散阶数上用同一常数。单重固定间隔时另见 Moments (33)–(34)。
3. [中心计数 Z1](math_tools/handoffs/2026-12-15/physical-peaklaw318/Central.md)、[三轴迁移](math_tools/handoffs/2026-12-15/physical-peaklaw318/Window.md) 和 [复热时复核](math_tools/handoffs/2026-12-15/physical-peaklaw318/CenterAudit.md) 给固定窗中全零整数的计重与热权，离 \(h\) 都只有 \(O_m(e^{aY}/\sqrt Y)\) 的绝对差。于是可从原谱直接删掉这批中心根，剩下真实正测度。即使 \(h\gg e^{aY}\) 也适用。
4. [Below B1–8](math_tools/handoffs/2026-12-15/physical-peaklaw318/Below.md) 与 [两块消去的独立证明](math_tools/handoffs/2026-12-15/physical-peaklaw318/Eliminate.md) 将范围扩为每个 \(\tau>0\)，正紧段上一致。具体地，按同一子列，对实 \(u,w\)
   \[
   e^{-aY}\left(\sum_i e^{\mu_i}e^{iuR_i+wV_i}-h\right)
       \longrightarrow J_\tau(u,w)=\sum_{j=1}^r e^{\tau\eta_j(u,w)}.
   \]
   右边由正有限测度 \(\nu_\tau\) 实现。特征多项式的 \(j\) 次系数只含 \(u^p w^q,\ p+2q\le 2j\)。允许根合并。证明高阶矩的同一组实衰减率不会在短段放大，使用了任意固定高阶和常系数递推。三重根测试说明，偏置二阶导可带到长边的三次幂，须保留次数对簇大小的依赖。已在 B5 的应用中修正。
5. [Vary](math_tools/handoffs/2026-12-15/physical-peaklaw318/Vary.md)、[Joint](math_tools/handoffs/2026-12-15/physical-peaklaw318/Joint.md)、[Positive](math_tools/handoffs/2026-12-15/physical-peaklaw318/Positive.md) 及[条件分布表](math_tools/handoffs/2026-12-15/physical-peaklaw318/Classification.md) 分类点质量、直线和二维部分。二维密度属于弱 \(L^3\)，一般不能换为强 \(L^3\)。原稿在 \(\tau\ge1\) 给出。纯用正测度和有限根组的分解由 B1 同样给每个 \(\tau>0\)，需要实频率逐点非负的 V14 等仍按原时段使用。

## 物理层之后再取短时

在 \(u=0\)，\(\eta\) 是厄米矩阵 \(-\Gamma+wJ\) 的特征值。令 \(s\) 遍历 \(J\) 的不同特征值，\(\Gamma_{st}\) 为对应子块。[ColdLaw C2–11](math_tools/handoffs/2026-12-15/physical-peaklaw318/ColdLaw.md) 证明，首一特征多项式最高两阶在 \((z,u^2,w)\) 上由原子能量线的多项式乘积给出。特别是
\[
  \nu_\tau\{V\notin\tau\,\operatorname{spec}J\}
       =\tau^2\sum_{s<t}\|\Gamma_{st}\|_{\rm HS}^2+O(\tau^3).
\]
若 \([\Gamma,J]=0\)，整个多项式分裂。[Gap G1–3](math_tools/handoffs/2026-12-15/physical-peaklaw318/Gap.md) 还给出分块判据。如果某一个允许时长、两相邻热斜率之间出现非空开区间的能量空白，则该处两侧分块在所有时长上精确成立。全体扩散二次系数为零时，[Segments S1–8](math_tools/handoffs/2026-12-15/physical-peaklaw318/Segments.md) 把去点后的首项写成相邻点之间的均匀线段的非负组合，余下二维质量至多三次阶。长段实频率非负加上所有正时长的正测度，仍允许 C8 的共轭复系数，也容许全零速度和扩散。这里的例子只检验有限根表公理。

## 反查与复算

* 本稿没有在 #117 T5 的一般热权条件中加入体带宽度。窄窗来自 A277.14 及其原格短时正核；同谱 \(B_\pm\) 不能替代真实正传递与整数幂缝。未得排除全零堆积所需的动力学矛盾。
* 紧致 \(U(1)\) 的通量、三色 Maxwell 仍须独验。纵模 \(2\pi/x\) 在方盒 \(x=Y\) 乘 \(Y\) 为 \(2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 为零。没有互换两限。若 Banks–Zaks 或热边界 \(\mathcal N=4\) 的同比紧盒热迹有界，就没有本轮的发散平台。固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界盒缺少同一历史的同比假设。这里没有另证 \(X_nJ_n=O(1),b_n\to0\)、单尺度 32 或指定相正隙。
* 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。七个程序核换基、根簇与递推、正核频率窗、快慢消元、窗迁移、齐次分解和线段。37 个 Lean 4.32 声明只核标量式，三标准公理白名单。有限复算不代替连续证明或上游历史。外部来源沿用[同日第 316 轮记录](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md)，没有新引外部定理。下一步在同截面分离有界真能量、宏观动量零和真实零整数，并试消去相隔压强差的中频余量。
