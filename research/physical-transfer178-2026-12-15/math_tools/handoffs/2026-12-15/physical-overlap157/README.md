# 第 157 轮　保留整道墙，把预排局部更新的检验延长到扩散时长

2026-12-16。式号 OV。对照 [RT](../physical-return156/README.md) 和 [DF](../physical-diffusion157/README.md)。有限格算子引理有单独证明。物理结论以两文同一普通 S1 无界子列、基本表示 \(SU(2)\)、原历史和相关上游估计为条件。先固定有限组物理几何、层号与每个试验的参数，再取充分晚外盒、充分细裸格，作共同提取，最后送物理层。本文没有检验真实作用给出的回程上界。

## 1　结论和使用方式

沿 RT1 记 \(X\to\infty,\ \epsilon=b^{\rm cub}_{n+3}+1/X=O(1)\)，四边均为 \(16u\)。沿 RT24 用 \(n+2\) 作本页层号时仍用实际边长 \(64u_n\)。固定底网 \(D=4/d_{v'}\)，取 IN2 或更深的层 \(m>2v'\)，保持 IN11。\(p\) 为第 \(m\) 层**全部**正边在目标圆的真密度，\(q=Q_t^{\rm loc}\) 为 RT16–19 的同一个试验密度。两者用积概率 Haar。令
\[
 B=u d_m,\quad \Lambda=(\mathbb Z/(16B)\mathbb Z)^4,\quad
 R_0=\lceil C_0(b_m+\log(2+u))^{70}\rceil ,
 \qquad r=l+R_0,\quad \omega_l=(r/B)^6 .
\]
\(C_0\) 固定足够大以盖住局部势的格径。\(l\ge1\) 是任意整数，\(r=o(B)\)。\(C_l(z)\) 收起点在 \(z+[0,l)^4\) 的所有正边。\(P_A\) 是 [QO17](../physical-quotient155/README.md) 的 \(q\) 条件振幅正交投影，\(Q_A=1-P_A\)。在 \(\mathcal H=L^2({\rm Haar})\) 上记
\[
 T_l=|\Lambda|^{-1}\sum_{z\in\Lambda}Q_{C_l(z)},\qquad
 \Pi_*=\text{点规变及全部第 }m\text{ 层整格平移的平均},\qquad
 \mathcal H_*=\operatorname{ran}\Pi_* .
\]
\(T_l\) 与 \(\Pi_*\) 对易。用到全部这些平移只因给出了整张粗场。

**立方压强只需有界。** 对每个 \(K\ge1\)，令 \(\delta=e^{-K}/(64K)\)。若
\(r\le c\delta B,\ Dd_m\le c\delta B\)，则
\[
 \boxed{\quad
 {\rm rank}\,{\bf1}_{[0,C K^2 e^{3K}\omega_l]}(T_l|_{\mathcal H_*})
 \ \ge\ X-C X\epsilon/K-C K^3 e^{4K}.
 \quad}                                                        \tag{OV1}
\]
\(c,C\) 是固定常数，允许很差。特别是对任意 \(L_n\to\infty\)，宽度 \(L_n\omega_l\) 内有至少 \((1-o(1))X\) 个方向。先固定 \(K\)，送 \(n\) 后再取 \(K\to\infty\) 即可。这里没有要求 \(\epsilon\to0\)。

**任意预置位置与顺序。** 取 \(N_*\) 次更新，逐次只要求更新集合含于某个 \(C_l(z)\)，可重复或跨周期，未要求均匀覆盖。按给定顺序作 \(q\) 条件投影的乘积 \(U\)，可在任意位置插入取商平均。设 \(\Pi\) 为 \(\Pi_*\)、DF 的底网取商或任一像含 \(\mathcal H_*\) 的正交投影。则
\[
 \boxed{\quad
 {\rm rank}\,{\bf1}_{[1-\eta,1]}((\Pi U\Pi)^*(\Pi U\Pi))
 \ge X-C X\epsilon/K-C K^3 e^{4K},\qquad
 \eta=C K^2e^{3K}N_*\omega_l<1 .
 \quad}                                                        \tag{OV2}
\]
若 \(N_*\omega_l=o(1)\)，可令 \(\eta=o(1)\)，保留 \((1-o(1))X\) 个方向。每向完整覆盖、取商仍有有界核时，RT21 给 \(\mathcal R\ge(1-o(1))X\)。设 \(l=Dd_m\)，每室 \(k\) 次，则 \(N_*\omega_l=O(k(D/u)^2)\)。因此即使 \(\epsilon\) 不趋零，也能做 \(k=o((u/D)^2)\) 次整扫。在充分小的固定倍扩散时长仍有 \(cX\) 下端。对全部正边每边 \(k\) 次，量级换成 \(k R_0^6/B^2\)。

**低压子列可更长。** 若 \(\epsilon\to0\)，相同的近一结论只需
\[
                        \epsilon N_*\omega_l=o(1).             \tag{OV3}
\]
例如 \(k=o((u/D)^2/\epsilon)\)。宽度可以逐步变化。另用 MS14，§7 给出 \(\epsilon\to0\) 时按 \(\epsilon\sum_j\omega_{l_j}\) 收费的版本，§8 证明在 \(\epsilon=O(1)\) 时只需 \(\sum_j\omega_{l_j}=o(1)\) 也保留近一结论。以上均是辅助条件更新在固定真实几何上的必要性质。取商后的谱也不能认成原 Gauss 热谱。

## 2　RT 与 DF 的核对

### 2.1　熵、反射与限序

固定裸格。用 RT4 的记号 \(t=4w,\ h=t/2\)，\(S_l=\log\operatorname{Tr}K_l\)。真半弧的密度含另一臂的核 \(K_h\)。首向量的对数差因两端同律消去，故
\[
 C_h-D(\sigma_h\Vert(P_t)_h)
 =E_\mu\log K_h-E_\xi\log\xi-S_t
 =(I_h-D_e-S_t)/2 .
\]
\(K_h(x,y)^2\le K_h(x,x)K_h(y,y)\)，令 \(a=e^{-S_h}K_h(x,x)\)，则
\[
 C_h+D(\xi\Vert a)\le D(\sigma_h\Vert(P_t)_h)+S_h-S_t .          \tag{OV4}
\]
这里 \(E_\xi\log\xi\) 用相对片 Haar 的密度。不能去掉 \(D_e\) 再要求 \(I_h\) 一致有界。初段边缘化给 RT5。两段重叠构造给每次整追加的费用 \(C_h-C_w\)，因为参考是从当前末片起步的 Doob 核，末段只截短。两份给共同端点的独立臂相乘，联合端点密度只留一份，故费用确为 \(2C_D+S_R-I_\eta\)。\(2\lceil 2R/t\rceil/R\le6/t\)。跨转头的短窗没有边缘保证。顺次伸长时只用未动轴的对称及整张横截面，每轴的两个转头可以固定。

**RT12 的替代证明。** 对分离胞仅需 \(\ell=2a_0/d_m\) 整平移和胞边界反射。原顶层沿这两类变换平均倾斜，保留胞对数总和。\(h/\ell\)、\(R/(2\ell)\) 都是整数，来自 \(a_0\mid d_m/d_v,\ t=16u,\ R\in4\mathbb N\)。沿对齐边界读片。每次按 \(\sigma_\ell\) 给定左端的条件律续接一整胞，始端律 \(\xi\)。所有分点仍同律，臂上每个对齐胞边缘正确。对原半弧先保留全部前史，再缩到本次起片，由链式和凸性，
\[
 C_h\ge (h/\ell) C_\ell,\quad
 C_D={R\over2\ell} C_\ell,\qquad
 {D(\sigma'\Vert P_R)\over RV}
 \le {2\over tV}\{D(\sigma\Vert P_t)+S_h-S_t\}+{S_R\over RV}.    \tag{OV5}
\]
仍用 RT7 反读第二臂，对齐胞有反射对称。单步平移无须成立。重复四次并用 [Q1](../../2026-12-12/physical-axis84/RECTANGLE.md)，给出 \(16D_\sigma/t^4+C/t\)。RT11 用的 [P14](../../2026-12-12/physical-rg83/CELLS.md) 逐面上控、逐边小球下控，两者均按站点体积计，不限 \(R\) 的增长。每个对齐胞均值正确，胞数比为 \((R/t)^4\)。故将 RT11 用在延拓律的熵变分中，再乘 \((t/R)^4\)，得 \(E_\sigma\sum_{\cal D}\log\bar F_z\le 16D_\sigma+C(td_m)^4\log b_m\)。在短圆再作熵变分得 RT12 的 \(1/16\)。只有顶层 Wilson 律作棋盘反射。分离读锥在给定顶层后用独立种子，凹性给 \(E(F_z^{1/16}\mid X_N)\le\bar F_z^{1/16}\)。故 [P15–16](../../2026-12-12/physical-rg83/CELLS.md) 的占用论证给 RT13–14。OV5 不替代任意起点的 RT6。

第一轴的 \(S_{t/2}-S_t\) 按 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 是 \(8a_n(16,16,16)+O(1/X)\)。两次对数中的 \(h_n\asymp X\) 先抵消。其余轴已有一根横边为 \(R\)，压强单调和 Q1 给 \(P_N(\infty,8u,8u,8u)+C/R\) 的上端。每一处允许同史有限前缀误差 \(O(1/(Xu^4))\) 按体积计。RT17 的转头带则只可用 \(Z_z\le1\)。须在固定 \(u,m\) 后取
\[
       x^a d_m^4\,u/R\ll 1/(Xu^4),\qquad x=b_m+\log(2+u) .       \tag{OV6}
\]
再取充分细原格。离带后用 RT6 连同锥径读出 RT15，树数只付 \(O(Q_1\log x)\)。RT16 上侧用稀疏误差，下侧只为上控归一常数，方向均正确。这里依赖 [IN11–15](../physical-interface151/README.md)、[SPARSE](../../2026-12-12/physical-axis84/SPARSE.md) 及 [AREA §1](../../2026-12-12/physical-axis84/AREA.md) 的单连通修补和带符号和的对数比较。单支下端只给短和，应用长支的体积一致对数界后才可放大 \(R\)。不能代入要求 \(\log R\le b_m^A\) 的整盒绝对误差。

### 2.2　全余场、尺度记号与所有平移

RT19 中先给所有选中室以外的资料，参考 \(Q_R\) 才条件成积。舍弃外部散度和给外部后的全相关，缩条件至各自外领。RT20 必须另付。具体取一室及外领，距内外各至少四分之一领宽的分隔面。其连续底墙在外领 \(W\) 中。加完 [LU4](../physical-local152/README.md) 的整胞带以后，两侧条件独立，外领余下逐边坐标各只钉一侧。按 LU6 逐层揭示，先保留已揭同层完整胞及可还原的 \(V'\)，再放大到全 \(X_{j-1}\)，此时才去掉更粗历史。\(X_{j-1}\setminus V'\) 的锥都在 [Q6](../../2026-12-12/physical-axis84/RECTANGLE.md) 远区。每层按面积计组即可。这只涉及真实平均的信息，不能换成给稀有边界后的一致界。

**一处记号需分开。** IN3、IN17 以及 QO 用 \(\lambda_m^{\rm wall}=1/d_{\lfloor m/2\rfloor}\)，DF1 取 \(\lambda_m^{\rm edge}=1/d_m\)。DF8 前的 \(\mathfrak e_0\) 只能从 IN17 直接读为
\[
       u^4\mathfrak e_0\le(\lambda_m^{\rm wall})^{1-o(1)} .
\]
若那里的 \(\lambda_m\) 仍取 DF1 的格距，较强指数未由 IN17 证明。墙尺度已足够，DF8 及后文的结论保留。DF1、DF9–10 的格步换算仍用 \(\lambda_m^{\rm edge}\)。

记 \(D_A=E_pD(p_{A|A^c}\Vert q_{A|A^c})\)。\(J=C_{a_*}(z)\) 是任意起点、边长 \(a_*\) 个第 \(m\) 层格步的盒，\(Dd_m\le a_*\le 3L,\ L=2^{-24}B\)。扩为 \(D\) 对齐的边长至多 \(a_*+2Dd_m\) 的盒。RT19 的分离拷贝数按该长度重算，RT20 在同宽外领应用。给扩大盒的外部先揭其与 \(J\) 的差集，链式得
\[
     D_J\le C(a_*/B)^4\epsilon+C(a_*/d_m)^3\mathfrak e_0 .       \tag{OV7}
\]
子集同样上控。扩大盒无须整除周期。SF16 用最后一档覆盖 \(8U\) 时可用 [SF §1](../physical-surface154/README.md) 的向下分档选项。DF4 展开中交换正项的交叉非负，非交换项以带权平方和计，DF6 的正弦权给平方距离。DF10 所有平移版每个锚点权 \(l^{-4}\)，冲突距离 \(O(l+R_0)\)，邻居权和 \(O((1+R_0/l)^4)\)，尺度正确。只压缩有理函数一般不等于压缩后再算有理函数。下面直接用全部平移的 \(T_l\) 避免这个问题。

RT21 的反向等式需要同一个 \(q\)，两端各自取商。RT22 的低 Gram 列截断只付一次，RT23 用可小而仍大于 \(\epsilon\) 的窗。RT24 用 \((32u)^4\) 与 \(4\cdot8\cdot32\) 之比及固定层移，未见另一个时长因子。

## 3　从两道墙读出原号

这里可直接用 [KY4–5](../physical-key153/README.md) 和 [B11](../physical-bands140/README.md)。\(a=e_A\) 为时间 \(-2u,2u\) 两片上的硬号，\(a'\) 为移 \(8u\) 的副本。共有 \(M=X+O(1)\) 个号，记 \(p_i=\Pr(A=i)\)。有 \(3/(4M)\le p_i\le5/(4M)\) 且 \(E|a-a'|^2\le C/X\)。

给时间 \(\pm4u\) 两墙各距 \(\rho_m\) 内的全部第 \(m\) 层边 \(Y_0\)。按 KY4 的连续版
\(I(a:a'\mid Y_0)\le Cu^3\mathfrak e_0\)。这里 \(a\) 读顶层，须按 KY5 把它与 \(V'\) 外的原边一同放到 Q6 的远侧。分隔面上未分箱，首步费用为零。给 \(Y_0,a'\) 后对 \(a\) 的条件均值与给 \(Y_0\) 后均值之差，其均方由条件概率向量的一范及 Pinsker 上控。以 \(a'\) 作另一预测，得
\[
 E\|a-E[a\mid Y_0]\|^2\le C/X+2I(a:a'\mid Y_0)\le C/X .          \tag{OV8}
\]

在**全表**上看 \(f_0=E[a\mid Y_0]\)。原场可同步实现每个第 \(m\) 层格点平移，点规变也可逐根延拓。时间平移按 B11，切向平移按 [CY23 后](../physical-cylinder148/README.md) 及 [CP2–3](../physical-compression129/README.md)，依次相对参考片 \(6u,10u\) 移动 \(-2u,2u\) 两片，每一步都有固定比例空隙。故任意这样的平移后与原号错配 \(O(1/X)\)。规变用 [QO2](../physical-quotient155/README.md)，两处硬号的顶点不交，给原场后两处独立平均。\(f=\Pi_* f_0\) 仍为概率向量，且
\[
 E\|f-a\|^2\le C/X,\qquad \Psi=\sqrt p\, f:\mathbb R^M\longrightarrow
 \mathcal H_*,\qquad
 \|\Psi\|_{\rm op}^2\le C/M,\quad \|\Psi\|_{\rm HS}^2\le1 .        \tag{OV9}
\]
函数值写成行，列指标为号。算子范数用任意单位列 \(w\) 上的
\(E|a w|^2\le5/(4M)\) 和均方误差。平移时不在固定的一张墙表上挪动分数室。

给 OV7 的任一 \(J\)，至少有一份只沿时间平移的两墙离开 \(J\)。用该份移位的 \(f_0\) 从 \(J^c\) 作预测，费用 \(O(1/X)\)。取 \(h=E[f\mid T_{J^c}]\)，则 \(\sqrt{p_{J^c} q_{J|J^c}}\,h\in\operatorname{ran}P_J\)。由 \(\|h\|\le1\) 和平方根密度的平方距离至多 KL，
\[
       \|Q_J\Psi\|_{\rm HS}^2
       \le C[X^{-1}+(a_*/B)^4\epsilon] .                         \tag{OV10}
\]
面积余项 \(O(u^3\mathfrak e_0)=O(1/u)\) 已吸收。若 \(Y\) 包含 \(Y_0\)，还同时有 \(E\|f-E[f\mid Y]\|^2+E\|a-E[f\mid Y]\|^2\le C/X\)，由 OV8–9 和最佳预测性即得。

## 4　大盒只作一次联合投影

每轴按长 \(L\) 的格段分割，\(L\) 最终为 \(Dd_m\) 的整倍数，时间分点含 \(\pm4B\)。记 \(s=\lfloor\delta L\rfloor\)。OV1 的绝对常数 \(c\) 取得足够小，使 \(s\) 大于 \(r,Dd_m\) 的充分大固定倍数。从每个四维格室的各面往内退 \(s\) 步，得到互相分离的内盒 \(A_i\)。记 \(\mathcal B=\bigcup_i A_i,\ Y=T_{\mathcal B^c}\)，则 \(Y\) 含两道完整墙。局部势不能同时触及两个内盒，故
\[
 \Gamma=P_{\mathcal B}=\prod_i P_{A_i},\qquad
 d(Y)=D(p_{\mathcal B|Y}\Vert q_{\mathcal B|Y}),\qquad
 E d(Y)\le\sum_i D_{A_i}\le C\epsilon .                          \tag{OV11}
\]
第一不等式因 \(q_{\mathcal B|Y}\) 条件成积，把链式中已揭坐标扩成该盒的全余场，凸性给上端。最后一式由 OV7 计固定数目的格室。不能把 \(\mathcal B\) 的 KL 等同于各 \(D_{A_i}\) 的和。

对每号令 \(\kappa_j=E[d(Y)\mid A=j]\)。则有一正半定矩阵 \(E_0\)，
\[
 \boxed{\quad
 \Psi^*\Gamma\Psi\succeq \tfrac12{\rm diag}(p_j e^{-\kappa_j})-E_0,
 \qquad {\rm Tr} E_0\le C/X,\qquad \sum_j p_j \kappa_j\le C\epsilon .
 \quad}                                                        \tag{OV12}
\]
证明令 \(g=E[f\mid Y]\)。在 \(\sqrt p g\) 上作 \(\Gamma\)，所得列范数平方恰为 \(E[\alpha(Y)^2 |g w|^2]\)，其中
\(\alpha(Y)=\int\sqrt{p_{\mathcal B|Y}q_{\mathcal B|Y}}\)。给 \(Y\) 后在 \(p\) 下用 Jensen，得 \(\alpha^2\ge e^{-d(Y)}\)。在列向量 \(w\) 上有
\[
 \|\Gamma\Psi w\|\ge
 \|e^{-d(Y)/2} a w\|_{L^2}
 -\|(g-a)w\|_{L^2}-\|(f-g)w\|_{L^2}.
\]
右侧均按真联合律。首项平方按 \(A=j\) 再用 Jensen，余两项的 Gram 之和迹为 \(O(1/X)\)。由 \((x+y)^2\le2x^2+2y^2\) 得 OV12。这里保留每个号的费用，故固定大 \(K\) 时只损失 \(O(M\epsilon/K)\) 个号。仅保留迹下端一般只能传出常数比例的秩。

## 5　有限层数的投影乘积及其多项式

### 5.1　按颜色施加小盒投影

每轴另分成长度在 \([r,2r]\) 的整数段，给每个直积胞以左端点 \(\xi_i\) 及小盒 \(J_i=C_{3r}(\xi_i)\)。这只盒覆盖所有锚点属于该胞的 \(C_l(z)\)。写 \(P_i=P_{J_i},\,Q_i=1-P_i,\,H=\sum_i Q_i\)，于是
\[
                     T_l\preceq C(r/B)^4 H .                     \tag{OV13}
\]
这里用包含关系 \(Q_A\preceq Q_J\ (A\subset J)\)。以最大圆距至多 \(8r\) 连边，度上界 \(d_*\) 为常数。不相邻的盒在给外部后独立，投影交换。取 \(g_*\le d_*+1\) 色，每色为一层，层内全部投影依次相乘，各色依次相乘得 \(W\)。每只小盒恰一次。记 \(M_0=W^*W\)。有
\[
   0\preceq 1-M_0\preceq4H,\qquad
   W^*H W\preceq d_*^2(1-M_0),\qquad
   W H W^*\preceq d_*^2(1-WW^*) .                                \tag{OV14}
\]
第一式可用 QO19。直接证明时，若沿乘积的中途向量为 \(y_j=P_j y_{j-1}\)，有
\(\sum_j\|Q_j y_{j-1}\|^2=\|y_0\|^2-\|Wy_0\|^2\)。用 \(y_0\) 测首末差，Cauchy 后取两倍即给第一式。第二式从 \(Q_i y_i=0\) 起，后续一步若交换，\(\|Q_i y_j\|\) 不增，否则至多增加 \(\|Q_j y_{j-1}\|\)。对每个 \(i\) 先平方再求和，同一缺量被数至多 \(d_*\) 次，得 \(d_*^2\)。反序即第三式。删去任意一批小盒仍成立，对应的 \(H\) 同步删项。

### 5.2　只保留接缝附近的项

令 \(\mathcal S\) 为长 \(L\) 分割的全部分界面。只保留 \(\operatorname{dist}(\xi_i,\mathcal S)\le3s\) 的小盒，原色序不动，记 \(W_b,M_b=W_b^*W_b,H_b\)。本节 \(M_b\) 只是接缝上的算子。取
\[
 h=\lfloor s/(128g_*r)\rfloor,\qquad
 \boxed{\quad\Gamma M_0^j=\Gamma M_b^j,\qquad 0\le j\le h+1.\quad} \tag{OV15}
\]
\(s/r\) 取足够大保证 \(h\ge1\) 且 \(h\asymp s/r\)。从 \(\Gamma\) 起按书写顺序向右逐色处理。在第 \(a\) 色层后，只需保留距离至多 \(s+4r+8ar\) 的锚点。确实，超过该阈值的盒整个落在 \(\mathcal B\)，又与此前仍保留的各投影交换，亦与本层投影交换。移到左端便由 \(\Gamma P_i=\Gamma\) 消去。至多 \(2g_*(h+1)\) 层时上述阈值不超过 \(3s\)。两边按同一逐层阈值删去后完全相同。没有令 \(\Gamma\) 与接缝上的更新交换。

对 \(0\le z\le1,\ 2z-1=\cos\theta\)，用非负多项式
\[
 C_h(z)=\left|h^{-1}\sum_{a=0}^{h-1}e^{ia\theta}\right|^2,
 \qquad F_h(z)=z^2 C_h(z).
\]
\(C_h\) 的次数至多 \(h-1\)，取值在 \([0,1]\)。几何级数给
\((1-z) C_h(z)\le h^{-2}\)。将 \(1-C_h\) 写成两相位差平方的平均之半，得 \(1-C_h(z)\le h^2(1-z)\)。从而
\[
 \begin{split}
 &0\le F_h\le1,\quad (1-F_h(z))^2\le C\min(1,h^2(1-z)),\\
 &\Gamma F_h(M_0)=\Gamma F_h(M_b),\\
 &F_h(M_0) H F_h(M_0)\preceq d_*^2 h^{-2} F_h(M_0).
 \end{split}                                                     \tag{OV16}
\]
最后一式由 OV14 第三式先给
\(M_0 H M_0\preceq d_*^2 M_0(1-M_0)\)，两边同夹 \(M_0 C_h(M_0)\)，再用 \(z(1-z)C_h(z)\le h^{-2}\)。这一步把可消去的 \(h\) 层换成 \(h^{-2}\) 能量。

### 5.3　接缝上的代价可随厚度趋零

由 OV14 和 \(A/(A+a)=1-a(A+a)^{-1}\) 的序单调，
\[
  (1-F_h(M_b))^2\preceq C {H_b\over H_b+A h^{-2}}               \tag{OV17}
\]
对任意固定 \(A\ge1\) 成立，常数可依赖 \(A\)。先按 OV16 将左侧上控为 \(C(1-M_b)/(1-M_b+h^{-2})\)，再用 \(1-M_b\preceq4H_b\)。这里只对有理函数用算子单调性。

用 [DF4–6](../physical-diffusion157/README.md) 在 \(\Lambda\) 上取宽 \(s\) 的正弦权，项为 \(H_b\) 中的小盒亏投影。若 \(C_s(z)\) 的锚点区域含保留的 \(\xi_i\)，大盒取 \(C_{2s}(z)\)，否则大盒投影直接取恒等。\(s\gg r\)，故所有需要的 \(P_{\rm 大}Q_i=0\)。非交换邻居数至多 \(d_*\)，距离至多 \(8r\)，DF4 的 \(\sigma\le C r^2/s^2\le A h^{-2}\)。有贡献的 \(z\) 离 \(\mathcal S\) 至多 \(4s\)，共至多 \(C(s/L)|\Lambda|\) 个。DF4 的总权平方至少 \(c s^4\)。由 OV10，
\[
 \boxed{\quad
 \|(1-F_h(M_b))\Psi\|_{\rm HS}^2
 \le C\frac{s}{L}\frac{|\Lambda|}{s^4}
          [X^{-1}+(s/B)^4\epsilon]
 \le C\{\delta^{-3}/X+\delta\epsilon\}.
 \quad}                                                        \tag{OV18}
\]
关键是只在接缝要小误差。若直接在所有内盒用 DF4 估计误差，保留下来的 \(C\epsilon\) 可能超过一。

## 6　将原号的列送进同一个不变空间

置 \(F=F_h(M_0)\)。由 OV12、OV15–18，存在正矩阵 \(E_1\) 使
\[
 \begin{split}
 \Psi^* F\Psi &\succeq\Psi^*F\Gamma F\Psi
    \succeq \tfrac14{\rm diag}(p_j e^{-\kappa_j})-E_1,\\
 {\rm Tr}\,E_1&\le C(\delta\epsilon+\delta^{-3}/X).
 \end{split}                                                     \tag{OV19}
\]
前一步用 \(F\Gamma F\preceq F^2\preceq F\)，后一步先减去接缝上的平方误差。去掉 \(\kappa_j>K\) 的坐标，再与 \(E_1\le c_1 e^{-K}/M\) 的谱空间相交，\(c_1>0\) 足够小。在余下的列空间 \(\mathcal V\)，
\[
 \begin{split}
 \dim\mathcal V &\ge M-CM\{\epsilon/K+e^K(\delta\epsilon+\delta^{-3}/X)\},\\
 \langle\Psi w,F\Psi w\rangle &\ge c e^{-K}\|w\|^2/M .
 \end{split}                                                     \tag{OV20}
\]
不要求大费用号和误差矩阵的特征方向相同。

令 \(y=\Pi_*F\Psi w\)。\(F\) 不必平移不变，但
\(\langle\Psi w,y\rangle=\langle\Psi w,F\Psi w\rangle=:a_w\)。所以映射在 \(\mathcal V\) 上单射。由 OV9、13、16，利用 \(T_l\) 与 \(\Pi_*\) 对易，得
\[
 \|y\|^2\ge {a_w^2\over\|\Psi w\|^2}\ge c e^{-K} a_w,\qquad
 \langle y,T_l y\rangle\le C(r/B)^4 h^{-2} a_w
                      \le C\delta^{-2}\omega_l\, a_w .           \tag{OV21}
\]
代入 \(\delta=e^{-K}/(64K)\)，谱定理的维数比较给 OV1。整个论证只在最后投回全部平移，未将逐个小盒投影限制成零动量内的投影。

对 \(v\in\mathcal H_*\)，若 \(A\subset C_l(z)\)，则
\(\|Q_A v\|^2\le\langle v,T_l v\rangle\)，因为平移后的整盒亏损在 \(v\) 上相等。故 OV21 的像上任一预排乘积满足
\[
 \|v\|^2-\|\Pi U\Pi v\|^2
 \le 2\Re\langle v,(1-\Pi U\Pi)v\rangle
 \le4\sum_j\|Q_{A_j}v\|^2 .                                     \tag{OV22}
\]
这是 OV14 第一步的望远镜。任何插入的正交投影若固定 \(\mathcal H_*\)，在右边为零。甚至允许用收缩 \(J_j\) 代替 \(P_{A_j}\)，只须
\(P_{A_j}(1-J_j)=0\) 且 \(\|(1-J_j)y\|^2\le\|y\|^2-\|J_jy\|^2\)，如把保 \(q\) 且只改 \(A_j\) 的 Markov 更新与恒等各半混合后作同一酉换。这里仍以原 \(Q_{A_j}\) 计费。只有正反互为伴随且覆盖核存在时才用回程积分解释。OV22 即给 OV2。

取 \(l=Dd_m\) 或 \(1\)，还可直接在 OV21 的像上对 DF 的 \(H_D\) 或 \(H_e\) 逐项求和。得到与 OV1 同一维数下端，窗口分别为
\[
         C K^2 e^{3K}(D/u)^2,\qquad C K^2 e^{3K}R_0^6/B^2.        \tag{OV23}
\]
这里两窗的试空间可以不同。\(H_D\) 按 DF 的 \(\mathcal H_0\) 约化，\(H_e\) 还可按 \(\mathcal H_*\) 约化。若所用室网不整除周期，仍可直接用 \(T_l\)。

## 7　小误差时允许更长的混合更新

只用 OV9–10。先固定单一 \(l\)。DF4 用宽 \(L\) 的正弦权和大盒 \(C_{2L}(z)\)，小项为 \(Q_{C_l(z)}/|\Lambda|\)。邻居至多 \(C r^4\)，距离 \(O(r)\)，所以 \(\sigma\le C\omega_l\)。得到
\[
 \operatorname{Tr}\Psi^*{T_l\over T_l+\omega_l}\Psi\le C\epsilon .
                                                                    \tag{OV24}
\]
常数换窗只用标量谱比较。将 \(\Psi w=\sqrt p f w\) 等距识别为真联合空间的 \(f w\)。后者与 \(a w\) 的差所成矩阵的 Hilbert–Schmidt 范数平方 \(\le C/X\)，而 \(a\) 的最小奇异值至少 \(\sqrt{3/(4M)}\)。因此去掉至多 \(O(1)\) 个方向，余下 \(\Psi\) 的平方奇异值至少 \(c/M\)。这一点也把 DF3 的 \(O(\sqrt X)\) 个 Gram 损失改为 \(O(1)\)。OV24 给
\[
 {\rm rank}\,{\bf1}_{[0,\theta\omega_l]}(T_l|_{\mathcal H_*})
      \ge X-O(1)-CM\epsilon(1+1/\theta),\qquad \theta>0 .           \tag{OV25}
\]
配 OV22，在 \(\epsilon\to0,\ \epsilon N_*\omega_l\to0\) 时，取
\(\epsilon\ll\theta\ll1/(1+N_*\omega_l)\) 得 OV3。

**不同宽度。** 若允许用 [MS13–19](../physical-multiscale149/README.md) 的有界块引理，还可直接合并所有宽度。取任意有限组 \(l+R_0\le L/8\)，非负 \(\mu_l\) 之和一，令
\[
 H_\mu=\sum_l {\mu_l\over\omega_l}T_l .
\]
位置仍为 \(z\in\Lambda\)，小盒亏投影的速率为 \(\mu_l/(\omega_l|\Lambda|)\)。按 \(l+R_0\) 向上归入二幂 \(a\)，则 MS13 里半径 \(a\) 范围的同档速率和及其二次矩满足
\[
 D_a\le C B^2 a^{-2}\!\!\sum_{a/2<l+R_0\le a}\mu_l,\qquad
                   \sum_a a^2D_a\le C B^2 .
\]
距离超过较大半径固定倍的两个投影交换，MS14 的远距非负条件成立。取宽 \(L\) 的归一正弦权 \(\psi\)，在小项中心 \(x\) 放单位向量
\(\Phi(x)=(\psi(x-z))_{z\in\Lambda}\)，Lipschitz 常数 \(\le C/L\)。令 \(G_z\) 为 \(H_\mu\) 的各项乘 \(\Phi(x)_z\) 后的和。MS14 无扩散项版给
\[
       \sum_z\|G_z v\|^2\le 2\|H_\mu v\|^2+C\langle v,H_\mu v\rangle .
\]
大盒 \(C_{2L}(z)\) 的投影消去 \(G_z\)。以此代 DF5 重作 DF4 的 Cauchy，取 \(v=(1+H_\mu)^{-1}w\)，代 OV10 得
\[
      \operatorname{Tr}\Psi^*{H_\mu\over 1+H_\mu}\Psi\le C\epsilon .
                                                                    \tag{OV26}
\]
此处不能直接把 OV24 在各宽度的有理函数相加后换成和的有理函数。

对实际预排的宽度 \(l_j\)，设 \(S=\sum_j\omega_{l_j}>0\)，取 \(\mu_l=S^{-1}\omega_l\#\{j:l_j=l\}\)。则 \(H_\mu\) 与 \(\Pi_*\) 对易，OV25 仍成立，左侧改为 \(H_\mu\) 的 \([0,\theta]\) 窗。OV22 右侧在该窗中至多 \(4\theta S\|v\|^2\)。只需 \(\epsilon(1+S)=o(1)\) 即可使近一奇异值数为 \((1-o(1))X\)。这条混合结论另用 MS14。OV1–3 的单一上限版本独立于它。

## 8　压强仅有界时也能按各次宽度相加

这一节仍用 MS14。取 §7 的 \(H=H_\mu\)，宽度满足 \(l+R_0\le s/8\)，沿用 §4 的 \(s,\Gamma\) 和 §5 的 \(\mathcal S\)。以下 \(R\) 专指归一预解算子。给中心 \(x_i\)、速率 \(c_i\) 和亏投影 \(Q_i\) 的项记 \(H_\varphi=\sum_i \varphi(x_i)c_i Q_i\)。取
\[
 \varphi(x)=\min(1,(\operatorname{dist}(x,\mathcal S)/s-2)_+),
 \quad H_{\partial}=H-H_\varphi,\quad A_0=\delta^{-4},\quad
 R=A_0(H+A_0)^{-1}.
\]
\(\Gamma H_{\varphi^2}=0\)，因为 \(\varphi>0\) 的每只更新盒都在 \(\mathcal B\) 内。下面把 OV18 的有限传播换成对预解的估计。

### 8.1　实权的平方差

对任意 \(v\) 令 \(E=\langle v,Hv\rangle,\ S_0=\|Hv\|\)。有
\[
 \boxed{\quad
 \|H_\varphi v\|^2-\Re\langle H_{\varphi^2}v,Hv\rangle
 \le C(B/s)\sqrt E\,(S_0+(B/s)\sqrt E) .
 \quad}                                                         \tag{OV27}
\]
给出标量权的推导，以免把单位球面权的 MS14 左侧直接相减。记 \(f_i=c_iQ_i v\)，按 §7 的二幂 \(a\) 分档，\(E_a=\sum_{i\in a}\|f_i\|^2/c_i\)，零速率项跳过。左侧恰等于
\(-\tfrac12\sum_{i,j}|\varphi(x_i)-\varphi(x_j)|^2\Re\langle f_i,f_j\rangle\)。
同档只需留距 \(O(a)\) 的项，其余贡献非正。由带速率 Cauchy，上端 \(C(a/s)^2D_a E_a\)。

不同档取较粗者 \(i\in a\)。把其中心按边长 \([a,2a]\) 的周期胞 \(k\) 分组。对每胞取 \([0,1]\) 值截断 \(\chi_k\)，在胞的 \(8a\) 邻域为一，\(9a\) 外为零，线性过渡。交叉和的 \(j\) 项先乘 \(\chi_k(x_j)\) 得上端，因为缩小的都是非正贡献。取胞内一点 \(z_k\)，写 \(b_k(x)=(\varphi(x)-\varphi(z_k))s/a\)。平方差除以 \((a/s)^2\) 后展开为 \(b_k(x_i)^2-2b_k(x_i)b_k(x_j)+b_k(x_j)^2\)。对 \(m=0,1,2\)，
\[
 \left(\sum_k\left\|\sum_{j\text{ 细于 }a}
       \chi_k(x_j)b_k(x_j)^m f_j\right\|^2\right)^{1/2}
 \le C(S_0+(B/a)\sqrt E).
\]
确实，向量权 \((\chi_k b_k^m)_k\) 范数有界，Lipschitz 常数 \(O(1/a)\)，因截断重数有界。对全和用 MS14，把权缩进半径 \(1/2\) 的球再补一坐标成单位向量。减去不细于 \(a\) 的项时，每个截断支持内这部分速率和至多 \(C\sum_{b\ge a}D_b\le CB^2/a^2\)，故允许用带速率 Cauchy。粗端的 \(\sum_{i\in a,x_i\in k}\|f_i\|\) 对 \(k\) 的二范至多 \(C\sqrt{D_a E_a}\)。于是异档贡献上端为
\[
 C\sum_a(a/s)^2\sqrt{D_a E_a}\,(S_0+(B/a)\sqrt E).
\]
用 \(a\le s,\ \sum_a a\sqrt{D_aE_a}\le CB\sqrt E\) 即证 OV27。只有按档保留细端整和，才不必数一只大盒内部的所有小项。

### 8.2　预解在内盒投影后的误差

给任意 \(w\)，取 \(v=R\Gamma w\)。有 \(S_0\le A_0\|w\|,\ E\le A_0\|w\|^2\)，并且
\(\Re\langle H_{\varphi^2}v,Hv\rangle=-A_0\langle v,H_{\varphi^2}v\rangle\le0\)。
由 \(B/(s\sqrt{A_0})\le C\delta\)，OV27 给
\[
 \|H_\varphi v\|\le C\sqrt\delta A_0\|w\|,\qquad
 \|H_\partial v\|\le C A_0\|w\| .                               \tag{OV28}
\]
另一方面，\(Z=A_0(H_\partial+A_0)^{-1}\Psi\) 满足
\[
 \begin{split}
 &\|\Psi-Z\|_{\rm HS}^2+A_0^{-1}\operatorname{Tr}(Z^*H_\partial Z)\\
 &\qquad=\operatorname{Tr}\Psi^*{H_\partial\over H_\partial+A_0}\Psi
 \le C(\delta\epsilon+\delta^{-3}/X).
 \end{split}                                                    \tag{OV29}
\]
证明重复 OV26，正弦权宽改为 \(s\)，大盒边长 \(2s\)，MS14 的二次矩不增，代价 \(C(B/s)^2\le C' A_0\)。有贡献的锚点仍只占 \(O(s/L)\)，按 OV18 计数。

取任一列 \(b\)。由预解恒等式，
\[
 A_0\langle w,\Gamma(1-R)\Psi b\rangle
 =\langle H_\varphi v,\Psi b\rangle
  +\langle H_\partial v,(\Psi-Z)b\rangle
  +\langle H_\partial^{1/2}v,H_\partial^{1/2}Zb\rangle .
\]
用 OV28 及 \(\langle v,H_\partial v\rangle\le E\)，先取单位 \(w\) 上确界，再按标准基列平方求和，用 OV29 得
\[
 \boxed{\quad
       \|\Gamma(1-R)\Psi\|_{\rm HS}^2
       \le C(\delta(1+\epsilon)+\delta^{-3}/X).
 \quad}                                                         \tag{OV30}
\]
以 \(R\) 代 OV19 的 \(F\)，用 \(R H R\preceq A_0 R\)，得
\[
 \operatorname{rank}{\bf1}_{[0,C K^4 e^{5K}]}(H_\mu|_{\mathcal H_*})
 \ge X-C X(1+\epsilon)/K-C K^3e^{4K}.                            \tag{OV31}
\]
与 OV21 一样用 \(\Psi^*R\Psi\) 的下端保证维数。此时 \(R\) 已保持 \(\mathcal H_*\)。于是按 §7 的实际次数取 \(\mu_l\)，OV2 中的 \(\eta\) 可换成 \(C K^4 e^{5K}\sum_j\omega_{l_j}\)，秩下端用 OV31。若 \(\sum_j\omega_{l_j}=o(1)\)，最大 \(r/B\) 也趋零，每个固定 \(K\) 最终都满足几何余量。

### 8.3　先定同一子空间再给更新表

另有同时控制所有宽度的迹版本。令 \(\gamma=\delta(1+\epsilon)+\delta^{-3}/X\)。在值域为 \(\mathcal H_*\)、Hilbert–Schmidt 范数至多一的列矩阵中，可取**同一个** \(Y_*\) 满足
\[
 \|\Gamma(Y_*-\Psi)\|_{\rm HS}^2+
 {\gamma\over A_0}\max_l \omega_l^{-1}\operatorname{Tr}(Y_*^*T_lY_*)
 \le C\gamma .                                                 \tag{OV32}
\]
每个固定 \(\mu\) 下将最大值换成加权和，取 \(Y_*=R\Psi\) 即由 OV30 成立。各宽度的左侧都是弱下半连续凸函数，单位球弱紧。把各费用组成的向量集向上闭包，得到有限维闭凸上集。若不含常数向量 \(C\gamma\mathbf1\)，分离超平面的法向可取非负并归一为某个 \(\mu\)，矛盾。

重复 OV19–20 后，\(Y_*\) 至少有 OV31 右端个平方奇异值 \(\ge c e^{-K}/M\)。这些左奇异向量张成的 \(V_*\) 对所有宽度、所有位置都有
\[
 \frac1M\operatorname{Tr}(\Pi_{V_*}Q_{C_l(z)})
 \le C K^4e^{5K}\omega_l .                                     \tag{OV33}
\]
若 \(\epsilon\to0\)，用 OV26 的预解变分，把 OV32 的 \(\Gamma\) 换成恒等、\(\gamma\) 换成 \(\epsilon\)、\(A_0\) 换成一。同样可取一份维数 \(\ge X-C X\epsilon-O(1)\) 的 \(V_*\)，所有 OV33 右端换为 \(C\epsilon\omega_l\)。这是同一空间上的平均能量控制，不保证每个单位方向对所有宽度都达到这个上端。

## 9　复算与反向对照

从项目根运行
~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-overlap157/check.py
~~~
只用 Python 3 与 NumPy，不写文件，无随机种子、无外部数据。脚本为有限矩阵浮点核对，等式容差 \(2\cdot10^{-10}\)，半正定容差 \(2\cdot10^{-9}\)。

* 非均匀稳态的二态可逆核取三份只保双步平移的倾斜。逐项枚举 \(8\) 到 \(12\) 步延拓，OV5 的 \(18\) 个对齐胞全对，三份跨接缝的错位胞都不对。这否证将 OV5 单独用给 RT17 的任意起点读数。
* 八位环上真律含全局项，试验律只含最近邻与单点项。求两个分离内盒的联合条件 KL、逐号加权 Gram 和三个有重复或不规则顺序的取商乘积。OV11 的 KL 式严格不等，且单盒投影不与全平移平均交换。
* \(128\) 点环上的相邻坐标平均是非交换投影的有限模型。核对 OV14–17、DF4 和 \(0\) 至 \(5\) 次幂的删项等式。若只留最窄接缝，或固定接缝而把幂次增至 \(18\)，等式均失败。此例检验算子代数，未充作真实 \(SU(2)\) 律。
* 同一环上再混合间距一与三的坐标对。三组权独立展开 OV27 的平方差矩阵，九组权与预解参数组合核对 OV28–30 所用的内积、变分和分解恒等式。数值没有验证 MS14 或任意大小上的一致常数。

这套下端不排除临界慢模、共形长波、紧致 \(U(1)\) 绕圈等对照使回程偏大。单连通修补的群条件仍在 RT16。要排除原无界分支，还需从同史真实作用证明与 OV1、OV2 或 OV23 冲突的上端。本文没有推出 \(XJ=O(1)\)、立方压强趋零或逐相正隙。
