# 第 242 轮　只给固定矩形两底，一条时间带就要无限的两墙信息

2026-12-27，主控，式号 STR。[输入与复算](math_tools/handoffs/2026-12-15/physical-strain242/INPUT.md) · [单条带直接比较 GRP](math_tools/handoffs/2026-12-15/physical-grip242/README.md) · [短长圆换律 LCT](math_tools/handoffs/2026-12-15/physical-contiguity242/README.md)

**主检验见 §6，STR43–49。** 原横周 \(T\) 固定，取任意一只**固定**宽 \(0<d<T\)、高 \(0<h<4\) 的 \(tx\) 矩形，绕满 \(y,z\)。给定两横底后，两端墙联合对条件边缘积的真信息密度，在 \(J\ne0\) 上要超过任意有限门槛。只要对一只这样的真矩形在该标记下证明一个固定正质量的有限上包，就能排除本文的合取。此前 [EC31](math_tools/handoffs/2026-12-15/physical-gap208/README.md) 检验的是绕满整个时间圈的墙，那里明确留了截成一条时间臂的问题。

最快的读法是 §1 的假设、[GRP16](math_tools/handoffs/2026-12-15/physical-grip242/README.md)、§6 的真回程倒数与 STR27。无需看加密，也不需附加近一奇异值。另一条路线给出长盒中的定量系数，包括热熵、细分时增量和看场后选择的费用。短盒换律完成后，固定带已足以得到定性结论。

**加密版本。** 把物理时间圆切成 \(n\) 段，每段高约 \(4/n\)。取 \(x\) 方向一条**固定正宽** \(d<T\) 的柱，绕满 \(y,z\)。在这条柱上，

* 先给出 \(n\) 个时刻的全部横底 \(f\)，包括与左右墙相交的横键；
* 把左右两墙各自所有剩余坐标连同各带时间键打包为 \(l,r'\)；
* 用原圆联合律 \(P_T\) 读
\[
 i_T=\log\frac{p_T(l,r'\mid f)}{p_T(l\mid f)p_T(r'\mid f)} .
 \tag{STR1}
\]

给 \(f\) 后，预测器可以在每一墙内任意联合使用所有时间带。没有假定不同带的错误独立。下端也不要求按时间局部生成。本文证明一个物理必要条件，
\[
 \boxed{\displaystyle
 \lim_{c\downarrow0}\limsup_{n\to\infty}\limsup_{\rm v}
 P_T\{J\ne0,\ i_T<c n^2\}=0 .}
 \tag{STR2}
\]
\(J\) 为 [EA4–6](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 的横向标记。\(i_T\) 用**未加标记的真圆**作分母。特别是真正的两墙条件互信息至少按 \(n^2\) 增长。下端在先传物理极限再加密的意义下成立。只用本柱给定的有限几何，不必另测长条。所用的长圆只在证明中出现。

[第 241 轮](math_tools/handoffs/2026-12-15/physical-resolvent241/Extra.md) 的上包作用于单条带，需控制额外的带权正迹。[GRP](math_tools/handoffs/2026-12-15/physical-grip242/README.md) 给单带两端及各段对数分数的和。STR2 把全部时间段并成**一个**读数，使用整墙的原联合分母。一般表上同一份信息可逐带重复出现，不能把单条带下端直接相加。

## 1　同一历史和两次分组

沿 [THN1–8](math_tools/handoffs/2026-12-15/physical-thinning240/README.md)、[LP11](math_tools/handoffs/2026-12-15/physical-loops241/README.md)、[LCT §1](math_tools/handoffs/2026-12-15/physical-contiguity242/README.md)，保留四维各向同性基本表示 \(SU(2)\) Wilson 普通圆。正向键各取概率 Haar，反向用逆。正面各乘一次 \(\exp[-\beta(1-\operatorname{ReTr}(U_p)/2)]\)。保留所有时间键、点规、动量、中心扇区、整数重数、普通 Gauss 全迹、指定支撑相及共同四体积减法。物理应用均在以下合取上。

1. 同一原裸史，标准空间 \(4,8,32\) 的单位热长热秩 \(X_j\) 有界，普通全尾 S1 的 \(X_j\sum_i p_{ji}(X_jp_{ji}-1)^2=O(1)\)。\(p_{ji}\) 为标准普通热概率。
2. 同一 DAP10 正峰列，\(u_j^4P(\infty,u_j,u_j,u_j)\) 有正上极限，\(u_j=2^j u_0\)。
3. 沿 \(x\) 的每个首分量内，[BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的单片固定开窗信号消失。

这些条件未证明在原场同时成立。先固定一切正物理长度与间隔、有限菜单、读数、精度及相容分母。各单位 \(u_j\) 有 \(k\) 格，取共同晚外盒和各盒充分细原格的内限后升物理层，用 \(*\) 表示，EA4 标记精度再送零记 \({\rm v}\)。之后才增盒长和片数。逐格可用依赖已知律和底的任意可测读数。若要取子列，所有共用的形状沿共同提取。格上时间分点可逐个就近取整，仍用实际各带的格高。一直保留两底及四维作用，辅助扩散时间不进入 STR1。

### 1.1　长圆的布局

先在 \((t,x,y,z)=(4,L,8,32)\) 工作。沿 \(t\) 的真空归一传递为 \(S\)，\(Z_s=\operatorname{Tr}S^{sk}, K=Z_4\)，\(H\) 是其普通热概率的 Shannon 熵，\(H_\downarrow(\eta)\) 按 THN3。沿 \(x\) 的普通迹记为 \(\mathcal Z(s)\)。它们各用自己的首根归一。由 [SEC3–4](math_tools/handoffs/2026-12-15/physical-sectors238/README.md)，充分大 \(L\) 时
\[
 \gamma L\le\log K\le H_\downarrow(\eta)\le H\le C L,\qquad
 1\le\mathcal Z(s)\le C\quad(s\ge1),\qquad
 1-p(L)\le C e^{-c_0L}.
 \tag{STR3}
\]
\(p(T)=\lim_{\rm v}P_T\{J\ne0\}\ge r/\mathcal Z(T)>0\)，\(r\) 为 \(x\) 首簇重数。这里 \(T\) 不必趋大。

沿 \(x\) 交替放 \(q\ge2\) 个宽 \(d\) 的柱和 \(q\) 个空隙，柱、空隙均含整个时间圈。第 \(e\) 柱的资料
\(D_e=(f_e,l_e,r_e)\) 按 STR1，左、右私墙指向保持一致，镜像柱按镜像读。端面交线上的 \(y,z\) 键归底，私墙包括该处时间键和在各时间段严格内部的 \(y,z\) 键。幕间余量固定正，允许各柱宽不同。\(F=(f_e)_e\)，第 \(j\) 空隙在 \(n\) 张片上的所有未给键为 \(C_j\)，含所有进出该隙的 \(x\) 键与严格内部的 \(y,z\) 键。按横向循环顺序，给第 \(j\) 空隙配两堵邻墙 \(W_j=(r_{j-1},l_j)\)，\(W=(W_j)_j\)。这是同一批墙的两种分组，
\[
   (l_1,r_1),\ldots,(l_q,r_q)
        \qquad\text{与}\qquad
   (r_q,l_1),(r_1,l_2),\ldots,(r_{q-1},l_q).
 \tag{STR4}
\]
各空隙同样绕满 \(y,z\)。删去任一 \(C_j\)，每片仍有完整正宽缺口；过宽时取其内一正宽子口即可。

由真实面分隔与 [EC4](math_tools/handoffs/2026-12-15/physical-gap208/README.md)，在有限格分别有
\[
 \begin{split}
 P(dC\mid F,W)&=\bigotimes_j p_j(dC_j\mid F,W_j),\\
 P_D&\le J_x\bigotimes_e Q_e,\qquad
 J_x=\prod_j\mathcal Z(g_j)/\mathcal Z(L),\quad g_j=\text{第 }j\text{ 隙长}.
 \end{split}\tag{STR5}
\]
第一行因为每堵墙已给齐全部切向键。把柱内未给键积掉，剩余原场在各隙按独立真桥积分。第二行在**未给空隙中的底**时成立，\(Q_e\) 是分开归一的概率。实际证明把空隙核以其两端对角平方根之积上控，实段积分用收缩。若 \(g_j\ge1\)，有 \(\log J_x=O(q)\)，不随时间分段数增长。两行的条件并不矛盾，第二行没有保留 \(C\)。

### 1.2　每列同时允许改分母

给概率律 \(\sigma\ll P\) 及 \(a=D_{\rm KL}(\sigma\|P)<\infty\)，以下以 \(D\) 表 KL 时有双竖线。置
\[
 \mathfrak d_\sigma(U\mid F)=
    \mathsf h_\sigma(U\mid F)
     -\sum_j\mathsf h_\sigma(U_j\mid U_{-j},F),
 \qquad
 \mathcal D_C=\log\frac{\prod_j p(C_j\mid F,C_{-j})}{p(C\mid F)}.
 \tag{STR6}
\]
前者为给 \(F\) 的双总相关，等于按任一顺序的
\(\sum_{j<q} I_\sigma(U_j:U_{>j}\mid F,U_{<j})\)。\(\mathsf h\) 表相对于乘积底的熵。有限格原密度有正上下界，有限 KL 时所有这里的熵差均可按链式作。取 \(U_j=(C_j,W_j)\)。有
\[
 \begin{split}
 E_\sigma\mathcal D_C
 &\le\mathfrak d_\sigma(C\mid F)+a\le\mathfrak d_\sigma(U\mid F)+a,\\
 \mathfrak d_\sigma(U\mid F)&\le\mathfrak d_\sigma(W\mid F)+q a .
 \end{split}\tag{STR7}
\]
第一行先把真分母换成 \(\sigma\)，分子换律的 KL 都带负号。对某一列扩充时，将它排最后，用数据处理；逐列即可。第二行用 STR5 第一式。令 \(b\) 为给 \(F,W\) 时 \(\sigma_C\) 对乘积真桥的平均 KL，\(0\le b\le a\)。对给 \(F,U_{-j}\) 的第 \(j\) 项用条件底
\(\sigma_{W_j\mid F,W_{-j}}p_j(C_j\mid F,W_j)\)，该条件 KL 由链式至多 \(b\)。确实先将 \(\sigma_{W\mid F}\prod_j p_j\) 作为整个比较底，给其他所有列时它在本列的条件正是上式。故
\[
 \mathsf h_\sigma(U_j\mid F,U_{-j})
 \ge \mathsf h_\sigma(W_j\mid F,W_{-j})-E_\sigma\log p_j-b.
\]
而总熵差等于 \(-\sum_j E_\sigma\log p_j-b\)。故 STR7 的 \(q a\) 甚至可换成 \((q-1)b\)。

对每一柱另取 \(i_e=i_{P}(l_e:r_e\mid f_e)\) 的真信息密度，按 STR1。记
\[
 v=D(\sigma_D\|\otimes_e\sigma_{D_e})\le a+\log J_x,\quad
 s(W\mid F)=\prod_e\sigma_{l_e,r_e\mid f_e},\quad
 b'=E_\sigma D(\sigma_{W\mid F}\|s)\le v.
 \tag{STR8}
\]
这里 \(v\) 的估计用 STR5 第二式及积律 KL 的边缘分解。按 \(W_j\) 逐项使用 \(s\) 的条件密度，令 \(b'_j\) 为相应条件 KL，均有 \(0\le b'_j\le b'\)。因为每个柱的两端落在不同 \(W_j\)，逐点
\[
 \log\frac{\prod_j s(W_j\mid F,W_{-j})}{s(W\mid F)}
   =\sum_e\log
    \frac{\sigma(l_e,r_e\mid f_e)}{\sigma(l_e\mid f_e)\sigma(r_e\mid f_e)} .
 \tag{STR9}
\]
所以
\[
 \mathfrak d_\sigma(W\mid F)
  =\sum_e I_\sigma(l_e:r_e\mid f_e)+\sum_j b'_j-b'
  \le\sum_e E_\sigma i_e+qa+(q-1)(a+\log J_x).
 \tag{STR10}
\]
最后一次换律的修正逐柱为
\(D_{D_e}+D_{f_e}-D_{f_e l_e}-D_{f_e r_e}\le a\)，其中 \(D_U=D(\sigma_U\|P_U)\)。于是
\[
 \boxed{\displaystyle
 E_\sigma\mathcal D_C\le\sum_e E_\sigma i_e+(3q-1)a+(q-1)\log J_x .}
 \tag{STR11}
\]
同一证明可将 \(3q-1\) 改小，以下只用它是 \(O(q)\)。取归一的指数倾斜，得
\[
 E_P\exp\left[\frac{\mathcal D_C-\sum_e i_e-(q-1)\log J_x}{3q-1}\right]\le1 .
 \tag{STR12}
\]
该式保留各带间所有交叉项，未从逐时密度乘出联合密度。有限格上可直接复算。

## 2　从横向双总相关得到一柱内的真分母

取 \(n\ge L\) 张等距片，\(h=4/n\)。先在长圆上作两个检验。第一项是各柱的平均。给 \(d,g\) 相同、\(L=q(d+g),g\ge1\)，由 STR11 和 [THN25](math_tools/handoffs/2026-12-15/physical-thinning240/README.md)，
\[
 \frac{E_P i_e}{n-1}
 \ \ge\ (1-1/q)
   \{H+(1-Ce^{-c_0L})\log(n/L)-C_r(1+L^2/n)\}
       -\frac{q-1}{q(n-1)}\log J_x .                              \tag{STR13}
\]
物理下端均指相应下极限。固定 \(d\) 可令 \(q\asymp L\)，余量均摊。若 \(n\ge L^2,\ \log n=O(L)\)，普通整柱平均每带至少 \(H+\log(n/L)-O(1)\)。关键是 STR10 的 \(\log J_x\) 没有再乘 \(n\)。

第二项用两个镜像柱，空隙 \(g_0,g_1\ge1\) 各以普通 \(x\) 对径墙为中心。令 \(0<\eta<1,\ \zeta=\eta^2/2\)。给定中心墙的**完整**切向键，两个半圆的其余坐标条件独立同律（将负侧反射）。所以对任一正侧的事件 \(E\) 及其镜像 \(\check E\)，
\[
                      P(E\cap\check E)\ge P(E)^2.                  \tag{STR14}
\]
可直接用关于本柱 \(i_e\) 的事件，因其分母也按反射成对。对 \(L\) 足够大，取 [THN21](math_tools/handoffs/2026-12-15/physical-thinning240/README.md) 的共同次律 \(P^\flat\)，质量至少 \(1-\eta^2/4-o_*(1)\)。用其在片表上的密度在全场削量，其他条件核仍按原场计算。若低分事件的上极限质量大于 \(\eta\)，在相应子列上取双低事件与上述次律的交，归一得 \(\sigma\)，满足 \(a\le\log(1/\zeta)\)。于是 THN24 和 STR11 给
\[
 2\cdot{\rm 低分门槛}
 \ \ge\ (n-1)\{H_\downarrow(\zeta)+\log(n/L)-C_{\eta,r}(1+L^2/n)\}
       -5\log(1/\zeta)-\log J_x .                               \tag{STR15}
\]
这里仅用两向平移，THN24 中的维数参数取二。若门槛严格低于右端一半，低分质量上极限至多 \(\eta\)。这一步可取各 \(L,n\) 预定的阈值，不必在单点观测上估计每个谱权。

## 3　部分时间窗与断开的多段也能联合读取

壁 \(l,r'\) 可以只保留非空预定集合 \(A\subseteq\mathbb Z/n\) 所指的基本时间段。每段给出其两横底，若有共底只计一次。也允许在这些底以外再给其他预定时刻的横底。令 \(p=|A|\)，给底片数 \(v\)，\(p\le v\le n\)。以下 \(i_e^A\) 用**所有给底及所有选中墙的真联合边缘**算 STR1，省略对给底名单的依赖。若要直接用全圈的 STR5，至少一个空隙的端墙还缺键。为此改用 [GRP5–10](math_tools/handoffs/2026-12-15/physical-grip242/README.md) 的重配方法，给每个被截断的时间端单独计费。

### 3.1　按实际保留的时间图作熵差

仍取两镜像柱。沿用 GRP3–5 的方向，行 \(U_i=(F_i,G_i,H'_i)\) 是完整时间片，\(F_i\) 包括两柱本行的横底，\(G_i,H'_i\) 是两缺口。\(X=(l_+,l_-),Y=(r'_+,r'_-)\) 仅含选中的私墙，以同一缺口为左侧。记整列为 \(F,G,H'\)，以下 \(\mathcal J_D=\sum_i \mathsf h_\sigma(D_i)-\mathsf h_\sigma(D)\) 用给底的 \(v\) 行。记
\[
 T_i(\tau)=I_\tau(G_i:H'_i\mid F_i),\quad
 R=\sigma_{FXY}\sigma_{G\mid FX}\sigma_{H'\mid FY},\qquad
 R'=\sigma_{FGH'}\sigma_{X\mid FG}\sigma_{Y\mid FH'} .             \tag{STR16}
\]
两列内的相关完全保留。每条选中边 \((i,j)\) 建 GRP4 的开带 \(W_{ij}\)，记
\[
 W=\prod_{(i,j)\in A}W_{ij},\quad
 W_{ij}=A_{ij}(F,G,X)B_{ij}(F,H',Y)C_{ij}(F,X,Y),\qquad
 \int W\,dX\,dY=\prod_{(i,j)\in A}S_h(U_i,U_j).
 \tag{STR17}
\]
实际格高不同时在每一项用自己的 \(h_{ij}\)。给全体 \(U_i\) 后真桥密度为 \(W/\prod S_h\)。这只在选中带上用真 DLR，未选中弧仍在原行联合律中。不能给未选中弧另配独立端。

置 \(a_i=\deg_A(i)/2\)，\(c_A=1\) 若 \(p=n\)，否则为零。对于有密度的律 \(\tau\) 设
\[
 \mathcal A(\tau)=
 E_\tau\log\frac{\tau K^{c_A}}{W\prod_i \tau_i(U_i)^{1-a_i}}\ \ge0 .
 \tag{STR18}
\]
其中 \(\tau_i\) 是整行边缘，零次幂取一。确实除整圈外，时间图分成若干开路径与孤点。每一条路径按端边缘平方根积分用真空归一收缩，孤点积分恰为一。唯一的整圈分量用原全迹 \(K\) 归一。这是所有几何共用的一个入口。

对 \(a=D(\sigma\|P)\) 有限的律，设 \(b\) 是在给所有整行后选中墙对真桥的平均 KL，\(d_i=D(\sigma_{U_i}\|\pi)\)。有
\[
 \begin{split}
 \mathcal A(\sigma)-\mathcal A(R)
 &=D(\sigma\|R)-\sum_i(1-a_i)\big[T_i(\sigma)-T_i(R)\big],\\
 \mathcal J_U-\mathcal A(\sigma)
 &= E_\sigma\sum_{(i,j)\in A}\log F_h(U_i,U_j)
      -c_A\log K-b-\sum_i a_i d_i,\qquad
 F_h(u,v)=\frac{S_h(u,v)}{\sqrt{\pi(u)\pi(v)}} .
 \end{split}                                                       \tag{STR19}
\]
第一式中 \(R\) 保留 STR17 三类因子和 \(\log R\) 所读的三个边缘，端熵差只来自两缺口的相关。第二式取出真桥密度，用每行被读的次数。若筛选时使用了更多资料，\(b+d_i\le a\) 仍由链式得到。因此 \(b+\sum_i a_i d_i\le p a\)。

与 GRP7–8 相同，\(D(\sigma\|R)-D(\sigma\|R')=I_\sigma(G:H'\mid F)-I_\sigma(X:Y\mid F)\)，且
\(I_\sigma(G:H'\mid F)=\sum_i T_i(\sigma)+\mathcal J_U-\mathcal J_{FG}-\mathcal J_{FH'}+\mathcal J_F\)。代入 STR19，
\[
 \begin{split}
 I_\sigma(X:Y\mid F)={}&
 E_\sigma\sum_{(i,j)\in A}\log F_h(U_i,U_j)-c_A\log K-b-\sum_i a_i d_i\\
 &-\mathcal J_{FG}-\mathcal J_{FH'}+\mathcal J_F\\
 &+\sum_i\{a_i T_i(\sigma)+(1-a_i)T_i(R)\}+D(\sigma\|R')+\mathcal A(R).
 \end{split}                                                       \tag{STR20}
\]
一条开段的两个端各有一半系数，整圈的每个点都保留 \(T_i(\sigma)\)，孤点也有非负项 \(T_i(R)\)。完全没有舍去符号未定的边缘熵。各式在有限格上作，正真密度上下有界，混合律的对数可积性按 GRP5 对应边缘得出。

### 3.2　同一个分数适用于任意预定子图

从 \(X,Y,F\) 到两柱真信息密度，用 GRP14–15。即先按 STR5 控制 \(I_\sigma(D_+:D_-)\le a+\log J_x\)，再拆成其余三种边缘；每柱的分母各付至多 \(a\)。于是
\[
 E_\sigma(i_+^A+i_-^A)
 \ge E_\sigma\sum_{(i,j)\in A}\log F_h(U_i,U_j)
      -c_A\log K-\mathcal J_{FG}-\mathcal J_{FH'}
      -(p+3)a-\log J_x .                                         \tag{STR21}
\]
这是有限格上可以先行检查的估计。若 \(j_D=\log(P_D/\otimes_i\pi_{D_i})\) 为真密度对单片独立底之比的对数，\(\mathcal J_D\le E_\sigma j_D+a\)。指数倾斜给
\[
 E_P\exp\!\left(\frac{\sum_A\log F_h-c_A\log K-j_{FG}-j_{FH'}
                  -i_+^A-i_-^A-\log J_x}{p+5}\right)\le1 .
 \tag{STR22}
\]
这里 \(P_D\) 表对应行列的联合边缘，\(\pi_{D_i}\) 为原单片律的相应投影。\(p=1,v=2\) 即 GRP16 的版本。

沿 STR14 再取质量 \(\xi\ge\zeta\) 的双低部分，始终保留 THN21 的整圆好集与两种删口的共同支配。由 [DEN8](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md) 和 THN35，
\[
 \begin{split}
 \mathcal J_{FG},\mathcal J_{FH'}&\le (v-1)\log(2r)+\log(1/\zeta),\\
 E_\sigma\log F_h(U_i,U_j)&\ge
 H_\downarrow(\zeta)+\log(n/L)-C_\eta(1+L^2/n).
 \end{split}                                                       \tag{STR23}
\]
用 THN35 时取 \(b=\sqrt{n/L}\)，只需该边实际时距趋于 \(4/n\)。同一整圆好集不依边，任意选择的次律经投影均受真边缘支配。这里直接对 \(v\) 行构造 DEN8。若先在全部 \(n\) 行上作 DEN8，投影前已经丢弃标记且只保留粗上端，则只用 \(n-1\) 的系数。故没有 \(p\) 倍失败概率。用 STR3，低于下列数值的 \(i_e^A\) 的质量上极限至多 \(\eta\)，常数已含固定严格余量，
\[
 \boxed{\displaystyle
 \frac p2\left[H_\downarrow(\zeta)+\log(n/L)
                  -C_{\eta,r}(1+L^2/n)\right]
       -\frac{c_A}2\log K-(v-1)\log(2r).}                         \tag{STR24}
\]
空隙取 \(g_0,g_1\ge1\)。不在 \(p<n\) 时按分量数重付归一，亦未在 \(p=n\) 时忘掉整圈的 \(\log K\)。若 \(A\) 为全圈还可直接取 STR15。

## 4　回到固定 \(T\)，保留真正的联合分母

固定 \(T\ge4,\ 0<d<T\)。除整圈外，允许任意逐 \(n\) 预定的 \(A\ne\varnothing\)。当只给选中段触及的底时有 \(v\le2p\)。更一般地只须 \(v/(np)\to0\)，例如 \(p\to\infty\) 时可给全圈底。则
\[
 \boxed{\displaystyle
 \lim_{c\downarrow0}\limsup_{n\to\infty}\limsup_{\rm v}
 P_T\{J\ne0,\ i_T^A<c np\}=0 .}                                   \tag{STR25}
\]
允许在共同的固定正宽余量内随 \(n\) 预选柱及位置。每个 \(n\) 要先作物理限。对不同几何给出一致上界与先看场再挑最差几何是两件事，后者下文另作证明。

**证明。** 先给任意 \(\epsilon>0\)，用 [LCT2](math_tools/handoffs/2026-12-15/physical-contiguity242/README.md) 在 \(T\) 圆上得到同一份 \(\Lambda\le1_{\{J\ne0\}}P_T\)，下极限质量至少 \(p(T)-\epsilon\)，使对每个柱所需的完整段 \(I\)，有 \(\Lambda^I\le C P_L^I\)。\(C,L_0\) 只依短圆、余量和 \(\epsilon\)。\(L\ge L_0\) 在每次取极限前固定。现在取 \(\eta>0\) 使 \(C\eta<\epsilon\)，再取 \(\alpha\in(0,1)\) 足够小使
\[
 C_{\eta,r}\alpha\le\gamma/4,\qquad
 L=\lfloor\alpha n\rfloor
 \tag{STR26}
\]
（可就近取相容偶长）。当 \(n\) 充分大时，STR24 至少为 \(c_\epsilon np\)，其中 \(c_\epsilon>0\)。确实 \(H_\downarrow\ge\gamma L\)，\(\log K=O(L)\) 只在 \(p=n\) 出现，额外的 \(v\) 项是 \(o(np)\)。因此在 \(\Lambda\) 下，用**长圆分母**低于此线的质量上极限至多 \(\epsilon\)。

接着在同一段上对 \(D=(f,l,r')\)、\(f\)、\((f,l)\)、\((f,r')\) 分别比较长短两圆的边缘。写 \(L_Z=\log(p_T^Z/p_L^Z)\)。任意 \(s>0\) 均有
\[
 \begin{split}
  \Lambda\{L_Z<-s\}&\le e^{-s},\qquad
  \Lambda\{L_Z>s\}\le C e^{-s},\\
  i_T^A-i_L^A&=L_D+L_f-L_{fl}-L_{fr'},\\
  \Lambda\{i_T^A<i_L^A-4s\}&\le 2(1+C)e^{-s}.
 \end{split}                                                       \tag{STR27}
\]
首行依次用短律及 \(C\) 倍长律支配。不能在 LCT2 内把某一圆的边缘直接换成另一圆的边缘。取 \(s=c_\epsilon np/8\)，再舍去未入 \(\Lambda\) 的标记质量，得 STR25，从而得到 STR2。各投影均在同一柱内，即使采用全时间段也不越过 \(x\) 余量。

真分母有 \(E_{P_T}\exp(-i_T^A)=1\)。由负尾积分不超过一，得到
\[
   \liminf_{n\to\infty}\liminf_{\rm v}
       \frac{I_{P_T}(l:r'\mid f)}{np}>0.                          \tag{STR28}
\]
这里只用 \(p(T)>0\)，未把 \(J\) 加进条件，也未声称首分量外的概率趋零。每个正质量的非零标记给定后，STR25 的低事件仍趋小，使用的统计量仍是**未给标记**的真分数。

## 5　看场后挑最差的一批时间段

选择数为指数级时，STR22 的指数分母 \(p+5\) 会损失主项。可以先把 STR20 的同片正项用于抵消。固定两柱的宽度与位置，在**同一张** \(n\) 片表上，允许看完全场再选 \(A\) 和额外给底的名单 \(B\)（下式暂恢复这个下标）。每一项用该固定名单的普通真密度计算，不按选中它的事件重算。对任意 \(0<\theta\le1\)，有
\[
 \boxed{\displaystyle
 \lim_{c\downarrow0}\limsup_{n\to\infty}\limsup_{\rm v}
 P_T\{J\ne0,\ 
     \min_{\substack{|A|\ge\theta n\\B\supseteq\partial A}}
          i_T^{A,B}/(n|A|)<c\}=0 .}                               \tag{STR29}
\]
\(\partial A\) 在此表全部触及的顶点，含度二点。两底跨过选中段外的全部其它时刻也可以一起给。这里的同时性只对这两类名单提出。不能把墙上其它场的选择依据也免费塞进底。

### 5.1　逐片扣掉大筛选费

固定名单和横向布局时，设
\[
 \begin{split}
 \iota_i&=\log\frac{\pi(U_i)\pi_{F_i}}{\pi_{F_iG_i}\pi_{F_iH'_i}},\quad
 d_{i,D}=D(\sigma_{D_i}\|\pi_{D_i}),\\
 L_D&=D(\sigma_D\|\otimes_{i\in B}\pi_{D_i})
      =\mathcal J_D+\sum_{i\in B}d_{i,D}
    \quad (D=F,FG,FH').
 \end{split}                                                      \tag{STR30}
\]
这里的 \(L_D\) 是 KL，与 STR27 的逐点换律对数分开。原片边缘 \(\pi\) 给 \(E_P e^{-\iota_i}=1\)。把 \(T_i(\sigma)\) 的四个熵逐项换底，
\[
 \begin{split}
 T_i(\sigma)-d_i
 &=E_\sigma\iota_i+d_{i,F}-d_{i,FG}-d_{i,FH'},\\
 \sum_i a_i(T_i(\sigma)-d_i)-\mathcal J_{FG}-\mathcal J_{FH'}+\mathcal J_F
 &\ge E_\sigma\sum_i a_i\iota_i-L_{FG}-L_{FH'}.
 \end{split}                                                      \tag{STR31}
\]
关键是 \(a_i\le1\)。整片的 \(d_i\) 允许很大。同一行缺口之间的 \(T_i\) 吸收这个代价后，只剩两份各自缺一口的**整批** KL。以 \(\sigma\) 为质量 \(\xi\) 的任意次律归一，次律受 DEN8 的共同次律支配。则 \(a\le\log(1/\xi)\) 且 \(L_{FG},L_{FH'}\le(v-1)\log(2r)+\log(1/\xi)\)。给任意 \(B\) 都可用 \(n\) 代 \(v\)，只需对全部 \(n\) 行共同作两处删口。由 STR20，使用 \(b\le a\) 与 STR21 前的两柱比较，
\[
 E_\sigma(i_+^{A,B}+i_-^{A,B})
 \ge E_\sigma\Big[\sum_A\log F_h+\sum_{i\in B}a_i\iota_i\Big]
 -c_A\log K-2(n-1)\log(2r)-\log J_x-6\log(1/\xi).                 \tag{STR32}
\]
六份费用分别来自真桥、柱间相对独立、两柱各自的真分母、两份整批开口表。特别是以 \(P^\circ\) 表整圆上的 DEN8 次律，
\[
 \begin{split}
 B_{A,B}={}&\sum_A\log F_h+\sum_{i\in B}a_i\iota_i-c_A\log K
      -2(n-1)\log(2r)-\log J_x-i_+^{A,B}-i_-^{A,B},\\
 &P^\circ\{B_{A,B}>s\}\le e^{-s/6}\qquad(s>0).
 \end{split}                                                      \tag{STR33}
\]
取该事件在次律上的限制即可。这是概率尾界，无需将 \(P^\circ\) 归一。

### 5.2　两边各自挑选时的同名反射

小心 STR14 只给出两侧均存在一张低分名单。如果左侧、右侧各挑了不同的名单，便不能对它们直接用 STR33。为保留同一张名单，有以下解法。先令
\(E_{\rm bad}\) 为存在至少一份低分名单的正侧事件。按固定顺序选第一份，记互斥事件为 \(E_a\)，名单总数 \(M\le4^n\)。直接反射只得到
\(\sum P(E_a\cap\check E_a)\ge P(E_{\rm bad})^2/M\)，不能再无条件扣掉 \(Ce^{-c_0L}\) 的失率。以下改用**两批墙的交集**，两侧保留各自的给底名单。

给两堵中心墙后，正负两侧各自按同一规则从事件 \(E_{\rm bad}\) 中挑选一张低分名单，无低分就取空。记墙的时间子集为 \(A_+,A_-\)。两侧的规则互为镜像，所得名单可以完全不同，但对每个 \(i\) 由 STR14，
\[
 E|A_+\cap A_-|\ge\sum_i P(i\in A_+)^2
           \ge n\theta^2 P(E_{\rm bad})^2 .
 \tag{STR34}
\]
若 \(P(E_{\rm bad})>\eta\)，置 \(\delta=\theta^2\eta^2/2\)。交集大小至少 \(\delta n\) 的概率至少 \(\delta\)。这一步仍按未筛的真律。只对交集 \(A=A_+\cap A_-\) 留墙，两个底集合 \(B_+,B_-\) 各自照旧。补齐 \(n\) 张片，在不触及 \(A\) 的孤点上，允许只保留其一根柱的底或两柱都不保留。把这些未给底的原键全归到同一缺口 \(G_i\)，令 \(F_i\) 仅含给定部分，\(H'_i\) 不变。因该点不出现在 \(W\) 中，STR17–20 照用，分母 STR18 在该点仍按孤点归一。两种删口仍各缺一处完整正宽内口。对不同孤点分配，删口后的全部资料均是同一张完整删口表的投影。STR30–33 照用，左、右柱各自的 \(i_e^{A,B_e}\) 仍使用各自所给的底。STR30 的 \(\iota_i\) 只在度数非零时使用，在这些行两底均给，故这些量也与名单无关。

其次，对同一个 \(B\) 和 \(A\subset A'\)，有
\[
             P\{i_e^{A,B}>i_e^{A',B}+s\}\le e^{-s}.              \tag{STR35}
\]
在给定底及较少两墙资料后，差 \(i_e^{A',B}-i_e^{A,B}\) 是余下墙对的真条件律相对两边各自条件律乘积的对数比。此处**不能同时丢底**。在 \(s=60n\) 处用 STR33、35，所有名单对至多 \(16^n\) 个，因此在同一 \(P^\circ\) 下，失败质量不超过 \(16^n(e^{-10n}+2e^{-60n})\)。一旦两侧选定、交集非空且这些比较成立，
\[
 \begin{split}
 i_+^{A_+,B_+}+i_-^{A_-,B_-}
 \ \ge\ 
 \sum_{(i,j)\in A}\log F_h(U_i,U_j)
 +\sum_{i} a_i\iota_i-c_A\log K -O_r(n).
 \end{split}                                                       \tag{STR36}
\]

### 5.3　全部时间边的共同余量

这里用 [THN16–20](math_tools/handoffs/2026-12-15/physical-thinning240/README.md) 单边试量，取 \(b=1\)，热对数截断 \(L_{\rm cap}=O(L)\) 且不小于 \(\log K\)。则 \(m(x)\ge\log K\)，该试量不需分辨额外的平移增益。对每一条基本边
\[
 \begin{split}
 E_P\big(\log K-\log F_h(U_i,U_j)\big)_+
      &\le C(1+L^2/n),\\
 E_P(-\iota_i)_+&\le1 .
 \end{split}                                                       \tag{STR37}
\]
具体地，片对相对独立的真信息密度为 \(I_{ij}\)，则
\(E_P \exp(\log(W_1/C_2)-I_{ij})\le1\)。
THN16 中的距离损失至多 \((1+8L_{\rm cap})d(U_i,U_j)^2\)，期望由 THN20 给 \(O(L^2/n)\)。长回程 \(\log(F_{4-h}/K)\) 的正部期望由 THN36 至多 \(1+\log(Z_{4-h}/K)=O(1+L/n)\)。确实非负量 \(R\) 若 \(E R\le A,\ A\ge1\)，则 \(E(\log R)_+\le\log A+1\)。两项相减即首行，所有实际时距代入相同。

于是全部边和点的上述正损失和，除去 \(\delta/4\) 的原质量，至多 \(C_\delta(n+L^2)\)。取 \(L\sim\alpha n\) 且 \(\alpha\) 充分小，先使 \(C_\delta\alpha\le\delta\gamma/4\)。在交集大小至少 \(\delta n\) 时 STR36 右侧至少
\[
                   (\delta n-1)\log K-C_\delta(n+L^2)-O_r(n)
                         \ \ge\ (\delta\gamma/2)nL .             \tag{STR38}
\]
\(P^\circ\) 的余量仅 \(Ce^{-c_0L}+o_*(1)\)，故上述事件仍有正质量。若每侧按门槛 \(\delta\gamma nL/5\) 选低分，则矛盾。因此对每个固定 \(\eta\) 可选此 \(\alpha\) 使长圆单侧存在低分的概率上极限至多 \(\eta\)。

最后先选 STR26 之前的 \(C,\eta\)，再按本节选 \(\delta,\alpha\)。短长换律 STR27 可对至多 \(4^n\) 个分母取并集，取 \(s=4n\) 即够，损失的 \(16n\) 仍为 \(o(nL)\)。单柱所有读数都在 LCT2 的**同一个**段内。故得 STR29。

以上同时下端没有为未选带预留一份关于独立样本的假设。若仅留一个时间段，STR34 的保证会变弱，STR25 则仍适用于事前选定的单段及其两底。

## 6　生成代价、开口与固定单带

先固定每个 \(n\) 的名单。设 \(\widetilde P\) 为给底后重生两墙的任意候选概率，底律也可改变。令 \(D_f\) 为在候选条件边缘上从一侧到另一侧的条件期望算子之迹范数。不要求保正的分解，若非迹类置无穷。由 [TSL30](math_tools/handoffs/2026-12-15/physical-slit240/README.md) 对三组 \(f,l,r'\) 原样应用，
\[
 \int\min(dP_T,d\widetilde P)
 \le P_T\{i_T^A\le B_0\}
          +\sqrt{e^{-B_0}E_{\widetilde P}D_f}.                    \tag{STR39}
\]
左边和两边的 \(P_T\) 只读这三组。奇异值至多一。以整圈或 STR25 的预定名单为例，若候选在真底或其自身的底后由至多 \(R\) 项带符号乘积表给出概率，\(D_f\le R\)。只要 \(\log E_{\widetilde P}D_f=o(np)\)，TV 重叠的上极限就至多 \(1-p(T)\)。特别对全圈，任何固定超过此值的重叠都要
\[
               \log E_{\widetilde P}D_f\ \ge\ c n^2 .             \tag{STR40}
\]
同样的必要性在每一非零标记的条件律上可表述为重叠趋零。确实该律在三组上的密度受 \(P_T\) 的固定倍支配（按其正质量除一次），高分处的重叠上界同乘这个固定倍，低分处按 STR25 处理。这里**仍用未加标记的 \(i_T^A\)** 选高低。不从一般的秩障碍推出每个方向的物理转移谱隙。

若在同一 \(T\) 上从 \(f\) 中拿掉任一整段正宽横口，记余下为 \(f_-,f_+\)，二者分居缺口两边。则
\[
 I_{P_T}(l:r'\mid f_-,f_+)
   \le I_{P_T}(l,f_-:r',f_+)
   \le \log\{\mathcal Z(g)\mathcal Z(T-d)/\mathcal Z(T)\}.         \tag{STR41}
\]
缺口宽 \(g>0\) 按 STR5 保留所有进出口键，必要时内缩。第一步用互信息链式，第二步在**未给底**时用普通横传递。取 \(g,T-d\) 固定正长，右边在原限后为 \(O_{T,g,d}(1)\)，对 \(n,p\) 一致。故遗漏部分 \(b_f=f\setminus(f_-,f_+)\) 的必要作用满足
\[
 I(l:b_f\mid f_-,f_+,r')-I(l:b_f\mid f_-,f_+)
       \ge I(l:r'\mid f)-O_{T,g,d}(1).                           \tag{STR42}
\]
对调左右同样成立。式中两项是同一次重新补底的差，不能分开删去其中的正费用后再相加。

**一个有限检验。** 给每个基本时间段 \(j\) 各取独立的 \(n\) 位公平向量 \(L_j,R_j\)，令 \(d_j=L_j+R_j\)（二元加法）。在底上将 \(d_j\) 分成若干份均匀的异或份额。给全底后任意 \(p\) 个段的真两墙信息恰为 \(np\log2\)，漏去每行任一份额则归零。若所有段改成复制同一对向量，单段的读数不变，联合只剩 \(n\log2\)。因此 STR41 本身不反驳 STR2，单段也没有蕴含联合。还需使用同一 Wilson 圆上不同分割的相容性。

### 6.1　更直接的固定单带定理

进一步有一项精确回程估计。这里退回任意有限时间菜单，\(v\ge2\) 个互异时刻相继间隔 \(h_i>0,\sum_i h_i=4\)。不需等距，不要求 \(v\ge L\)。对任一相邻时候的整片 \(U,V\)，真边缘的长回程并未被切掉。其给出
\[
 \boxed{\displaystyle
 E_{P_L}\frac{K}{F_h(U,V)}
 =\int\sqrt{\pi(u)}S_{4-h}(v,u)\sqrt{\pi(v)}\,du\,dv
 \le1,\qquad 0<h<4 .}                                           \tag{STR43}
\]
这里首先消去 \(S_h\)，随后才用真空归一的另一臂收缩。没有在核内取倒数算子。有限格上正密度保证逐点相除。尤其没有 \(hL\) 的损失。故在任一筛选律 \(\sigma\) 下，
\(E_\sigma\log F_h\ge\log K-D(\sigma\|P_L)\)。这是从能量分辨随时距下降的加密收益，换回只保留 \(\log K\) 的全时距收益。

对单个 \(0<h<4\)，按 GRP3 在长圆取两镜像柱，**只读这一个时间段的两底与左右端墙**。用 GRP16 或 STR21，假如单侧有质量 \(>\eta\) 低于门槛 \(B\)，则按 STR14、DEN8 在双低事件上取质量 \(\xi\ge\eta^2/2\)，给出
\[
 2B\ \ge\ \log K-2\log(2r)-7\log(2/\eta^2)-\log J_x .              \tag{STR44}
\]
这里七份对数损失由 STR43 一份、两个开口比较各一份、GRP16 四份给出。GRP3 若 \(h\ge1\)，只用 GRP4–17 的有限格恒等式，在任意真正长度的开带上均成立。特别 \(h=2\) 时保留两张不同的底，绝不把两条臂的私有时间键认同。

又可避免逐段筛选。任意非空 \(A\)，两边给底均用完整 \(v\) 片，\(p=|A|\)。按 STR43 与 STR30 的真负尾，对每边和点同时取裕量 \(s>0\)，失败质量至多 \(2v e^{-s}\)。用 STR33 的裕量 \(6s\)，得到
\[
 \begin{split}
 P_L\big\{\,i_+^A+i_-^A < &(p-c_A)\log K-(2p+6)s\\
                         &-2(v-1)\log(2r)-\log J_x\,\big\}
          \le 1-\|P^\circ\|+(2v+1)e^{-s}.
 \end{split}                                                      \tag{STR45}
\]
\(p-c_A\ge1\)。若仅需固定低分位，单带 STR44 即可。若需同时定量，STR45 可在 \(p\ge1\) 的任意选择下给出随盒长 \(L\) 增大的下端，即使高度固定不变。该式只在长圆上用其自身的真分母。

固定短圆几何、给定任意 \(B<\infty\)。在 STR27 先按短圆余量取 \(C\)，再固定 \(s\) 使 \(2(1+C)e^{-s}\) 任意小。用 STR44 或 STR45 和 STR14，将长圆同一柱低于 \(B+4s\) 的概率压到任意小。最后用 LCT2 及 STR27。短圆事件中已经没有 \(L\)，故
\[
 \boxed{\displaystyle
  \limsup_{\rm v}P_T\{J\ne0,\ i_T^{A}\le B\}=0
       \qquad(B<\infty).}                                      \tag{STR46}
\]
此处 \(p\) 甚至只要一。先固定 \(L\) 再传共同物理极限，最后才放大 \(L\)。无须 \(L=L(k)\)。任意固定有限张名单都可取交；故单就短盒的极限而言，STR29 的名单可包括一切非空 \(A\)，门槛可取任意预定有限 \(B_n\)。STR13、24、33、38 的额外内容是**长盒本身**的显式控制。

### 6.2　一张真正的四边框

取一只高 \(0<h<4\) 的矩形。为检查角的归属，\(f\) 读两底的 \(x\) 键及含端线的 \(y,z\) 键，\(l,r'\) 只读两端墙的时间键和不含端线的 \(y,z\) 键。STR46 没有给两头以外的任何 \(x\) 键或回程时间键。于是对每个非零标记 \(\nu\)
\[
 \limsup_{\rm v}P_T\!\left\{
    \left.\frac{p_T(l,r'\mid f)}{p_T(l\mid f)p_T(r'\mid f)}
                   \le B\,\right|\,J=\nu\right\}=0
                  \quad(0<B<\infty).                             \tag{STR47}
\]
**给定以后另算标记分母**也可。对三组的任一投影 \(D\)，令 \(R_D=p_{T\mid\nu}^D/p_T^D\)，则在该条件律下
\(R_D\le1/P_T(J=\nu)\)，
\(P_{T\mid\nu}\{R_D<e^{-s}\}\le e^{-s}\)。使用 STR27 的四个符号，信息密度改量在条件律下双侧紧。

将两底的任意正宽内口 \(b_f\) 同时拿掉，置 \(f_0=f\setminus b_f\)。由 STR41 与真负尾，\(i(l:r'\mid f_0)\) 在真律以及各非零标记条件律下均双侧紧。用逐点恒等式
\[
 i(b_f:r'\mid f_0,l)=i(l:r'\mid f)-i(l:r'\mid f_0)+i(b_f:r'\mid f_0),
 \tag{STR48}
\]
其最后一项真负尾至多 \(e^{-s}\)，得到第一项和对调左右后的版本在同一非零标记上都越过任意有限门槛。各正宽口可取有限交。与 EC31 相比，连 \(x\) 墙的观测也可只留一段。

因此以下任一项对**一只**固定框与一个正质量非零标记成立，都足以排除本合取，
\[
 \begin{array}{ll}
 {\rm (i)} &\limsup_{\rm v}P_T\{J=\nu,\ i_T\le B\}>0
                         \text{ 对某个固定有限 }B,\\
 {\rm (ii)} &\liminf_{\rm v} I_{P_T}(l:r'\mid f)<\infty,\\
 {\rm (iii)} &\text{一列给底后重生两端的概率，平均迹范数有界，}\\
              &\text{且与给定 }\nu\text{ 的真三组分布有固定正重叠。}
 \end{array}                                                      \tag{STR49}
\]
(ii) 用 \(E_{P_T}(i_T)_-\le1\)，(iii) 用 STR39 的给标记版本。可以用同样的 (i) 检验 STR48 的左侧。发生低事件的概率必须与非零标记有交，不能以 \(J=0\) 上的好拟合代付。

## 7　物理边界

* 这一轮剩下的最小门槛是同一短横周的固定单带 STR49。联合反向也仍足够。只要对某个固定 \(d<T\) 在同一历史有一列 \(n\to\infty\) 满足 \(I(l:r'\mid f)=o(n^2)\)，或能以 STR40 以下的秩保留足够质量，即可排除本轮的合取。也可用 STR29 排除在固定正质量的标记事件上总能挑出正比例廉价段的情形。仍需另行排其它历史。
* 紧致 \(U(1)\) 与三色 Maxwell 的排查保留 [BFR](math_tools/handoffs/2026-12-15/physical-stack237/README.md) 所述自由横模的固定开窗信号。自由纵模在 \(x=Y\) 使 \(YE=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 则趋零。后者不能替换本轮物理几何。STR6–22 本身不利用色结构，亦没有证明紧致 \(U(1)\) 的动力学结论。
* 伴随 Banks–Zaks 候选和热边界 \(\mathcal N=4\) 仍需单独比较。有限表熵差和正传递不区分共形窗口，不能充当纯 Wilson 低温上界。本轮未引入物质场转移或改变 Gauss 分母。
* 先固定所有正比例的几何和余量传限，\(u_j\) 增长后才令 \(n,L\) 增长。没有在固定临界物理长度 \(Z_c=1/T_c\) 上假定混合，三维 Ising 解禁闭点不在此顺序的固定形状中。若下一步的估计要求跨越该点，须再独核。

整轮仅得条件下端及有限表识别。没有给出原四维反向上界，也没有证明正隙。
