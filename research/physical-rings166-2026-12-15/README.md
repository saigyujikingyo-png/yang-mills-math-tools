# 第 166 轮　用条件可降作用的盒筛选原梯度

2026-12-17，式号 RI。接 [CF1–3](math_tools/handoffs/2026-12-15/physical-clock160/README.md)、[PF3、13、38、47–50](math_tools/handoffs/2026-12-15/physical-force163/README.md)、[SV1–2](math_tools/handoffs/2026-12-15/physical-survival164/README.md) 和 [SU1–48](math_tools/handoffs/2026-12-15/physical-screen165/README.md)。本页在辅助扩散的任一指定时间倍频程上，直接对一批公共标签计费。对格场先找能显著降作用的内盒。用该事件加小正常数抽取盒子，并按**相同权重倾斜的条件律**重生。其平衡算子沿标量热流的亏量控制坏盒中的全部梯度，外壁条件归一求导的费用由降作用带来的指数压制支付。

## 1　主结论和原输入

基本 \(SU(2)\) 原四维各向同性单面 Wilson。正边乘积概率 Haar、单位球度量、速度为 \(v_eU_e\)，反边读逆。面只取一次，\(k_p=1-\operatorname{Re}P_p\)，实部是半迹，\(S=\sum k_p\)，\(\rho(dU)=e^{-\beta S}dU/Z\)。全格四边同长 \(L\)，盒按最大环距取。记
\[
 \mathcal D=\beta^{-1/2}d,\quad H_0=\mathcal D_\rho^*\mathcal D,\quad
 f_t=e^{-tH_0}f,\quad b_t=\mathcal D f_t=e^{-tH_1}b_0,\quad F_e=|d_e S|.
 \tag{RI1}
\]
所有配置积分用真 \(\rho\)，范数同时计全部标号、格位置和实列。用 SV2 的三项条件
\[
 \sup_U |f(U)|^2\le e^{C_*\beta},\qquad
 \|b_0\|^2\le C,\qquad
 \|Q_{D_l(x)}f\|^2\le C l^6/L^4,\quad 1\le l\le L/16 .
 \tag{RI2}
\]
其中 \(D_l(x)\) 包含两端均在闭盒内的全部正边，\(Q_D=1-E_\rho[\,\cdot\,|U_{D^c}]\)。用 \(\log L\asymp\beta\)。应用时 \(f=\sqrt X L(\sqrt{w_j})_{j\ge1}\) 为 CF2，原 S1 的无界支 \(X=X_n=K_n(1)^2/K_n(2)\to\infty\)，原迹的空间为 \(u(4,8,32)\)，\(u=2^n u_0\)，工作圆 \(La=16u\)。保留[同一原提取](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)的指定支撑相、减法、全部标记、重数与真整数步。先固定有限个物理布局、层和精度，取充分晚外盒及各自充分细相容格，最后增长物理层。辅助时间没有改造原物理时间。

取 \(0<\nu<1/4,\ r=\lceil\beta^\nu\rceil\)，固定任意 \(a_0>0\) 足够小。若距边 \(e\) 在 \(R\) 内有格点 \(z\) 满足
\(\sum_{p:\,d(p,z)\le 4r} k_p\ge a_0\)，称 \(e\in\mathcal B_R\)。允许把 \(4r\) 改成任一固定倍数。以下 \(r=o(R),\ R,T\) 为 \(\beta\) 的至多固定幂，且
\[
 (\log\beta)^2\le T,\qquad
 T\bigl(\beta^{-1}r^{-2}\log^2\beta+\beta^{-2}r^4\log^4\beta\bigr)
                 \le C .
 \tag{RI3}
\]
则有
\[
 \boxed{\quad\frac1T\int_T^{2T}E_\rho
              \sum_{e\in\mathcal B_R}|b_{t,e}|^2\,dt
                         \le C\,\frac{R^2}T .\quad}                \tag{RI4}
\]
常数允许依赖 \(\nu,a_0,C_*\)、RI2–3 的常数和预定的各幂上端。特别取 \(\nu=1/6,\ T=\beta^{4/3}/\log^4\beta,\ R=\lceil\beta^{9/16}\rceil\)，右侧为 \(O(\beta^{-5/24}\log^4\beta)\)。只需在这一个时间区间选时。全程不对任何给定外壁假设条件谱隙或混合速度。下面给出独立的有限乘积估计和 Wilson 构造。

## 2　同时读很多个小概率事件

### 2.1　保原律的带选择权重抽

写 \(E_D=E_\rho[\cdot\mid U_{D^c}]\)。取确定的一族盒内边 \(D\)，每盒有一光滑函数 \(h_D\in[\delta,1]\) 只读 \(D\)。假定
\[
             Z_D=E_Dh_D\le2\delta,\qquad E_D h_D^2\le C\delta^2,\qquad
             m_D(g)=E_\rho[h_D g\mid U_{D^c}]/Z_D .
 \tag{RI5}
\]
记
\[
 L_Dg=h_D(g-m_D(g)),\qquad
 \mathcal V_D(g)=\langle g,L_Dg\rangle
     =E_\rho h_D|g-m_D(g)|^2\le \|Q_Dg\|^2.
 \tag{RI6}
\]
确实 \(m_D(g)\) 是带权最小二乘解，任取普通条件均值即得上界。\(I-L_D\) 表示用概率 \(h_D\) 激活，按同一权重乘条件密度后归一重抽，否则保持原值。给定外部，交换前后内部的两份因子都是 \(h_D\)，故可逆，且 \(0\le L_D\le Q_D\)。这里考察的是各更新的**和**，不对多个同时激活的盒假定独立。

取内积并记 \(\partial D\) 为有面触到 \(D\) 的外边。每根边作为内部或作为 \(\partial D\) 的成员，均至多出现 \(C_0\) 次；每盒 \(|\partial D|\le C_0R^3\)。假设有
\[
 \frac{|\mathcal D h_D|^2}{h_D}
       \le \kappa h_D+\Lambda\mathbf1_{\mathcal F_D} .
 \tag{RI7}
\]
令
\[
 V(t)=\sum_D\mathcal V_D(f_t),\quad
 Y(t)=\sum_D E_\rho h_D|(b_t)_D|^2,\quad
 Z(t)=\sum_D E_\rho\mathbf1_{\mathcal F_D}|(b_t)_D|^2.
 \tag{RI8}
\]
下标 \(D\) 只保留这些边的分量。一般有
\[
 \boxed{\quad V'(t)+Y(t)\le
       \kappa V(t)+2\sqrt{V(t)}
      \left(\sqrt{\Lambda Z(t)}+C\sqrt{\beta R^3\delta}\,\|b_t\|\right).\quad}
 \tag{RI9}
\]
常数只用局部面数、单面导数界及 \(C_0\)。总维数和盒数都没有单独出现。

证明。用自伴和热方程，
\(-V'/2=\sum_D\langle b_t,\mathcal D L_D f_t\rangle\)。对盒内求导不碰 \(m_D\)，得到 \(Y\) 和一份
\[
 \sum_D E_\rho
 \left\langle(b_t)_D,(\mathcal D h_D)(f_t-m_D(f_t))\right\rangle .
\]
由 RI6、7 其绝对值至多
\(\sqrt V(\sqrt{\kappa Y}+\sqrt{\Lambda Z})\)。外部导数必须对归一化求导。以 \(E_D^h\) 表示 RI5 的带权条件平均，则
\[
 \mathcal D_{\rm out}m_D(f_t)
    =E_D^h(b_t)_{\rm out}
      -\sqrt\beta\,E_D^h[(f_t-m_D(f_t))\,d_{\rm out}S] .          \tag{RI10}
\]
外部只剩带权梯度方差和一份协方差配对。前者非负。后者在 \(\partial D\) 外为零，因这些方向的 \(d_gS\) 不读内盒。由 \(|d_gS|\le6\) 与两次 Cauchy，
\[
 \begin{split}
 &\left|\sqrt\beta E_\rho Z_D
   \left\langle E_D^h(b_t)_{\partial D},
             E_D^h[(f_t-m_D(f_t))d_{\partial D}S]\right\rangle\right|\\
 &\qquad \le C\sqrt{\beta R^3\,\mathcal V_D(f_t)}
                   \left(E_\rho Z_D|E_D^h(b_t)_{\partial D}|^2\right)^{1/2}.
 \end{split}                                                       \tag{RI11}
\]
此式若只用 Jensen 就会丢掉小量。按原条件律先作 Cauchy 得
\[
 Z_D |E_D^h b|^2
   \le \frac{E_D h_D^2}{Z_D}\,E_D|b|^2 .
 \tag{RI12}
\]
这正是 RI5 中二阶矩限制的用途。由 \(Z_D\ge\delta\) 可按 \(\partial D\) 的重叠求和得
\(C\sqrt{\beta R^3\delta V}\,\|b_t\|\)。用 \(2\sqrt{\kappa VY}\le Y+\kappa V\) 即为 RI9。单有很少激活的均值不足以保证这步。

### 2.2　积分

设 \(0\le t\le 2T\)，\(\kappa T\le C\)。记
\(u(t)=\sqrt{\Lambda Z(t)}+C\sqrt{\beta R^3\delta}\,\|b_t\|\)。RI9 对 \(\sqrt{V+\epsilon}\) 乘指数积分再令 \(\epsilon\downarrow0\)，给
\[
 \sup_{0\le t\le2T}\sqrt{V(t)}
       \le C\left(\sqrt{V(0)}+\int_0^{2T}u(t)\,dt\right).
\]
代回 RI9，有
\[
 \int_0^{2T}Y(t)\,dt
       \le C\left[V(0)+\left(\int_0^{2T}u(t)\,dt\right)^2\right].
 \tag{RI13}
\]
仅在 \(t=0\) 花费 RI2 的盒方差。总共 \(O((L/R)^4)\) 只半径 \(O(R)\) 的盒，给
\(V(0)\le C R^2\)。全格沿时间不需要再对每盒求一次方差上端。若 \(f\) 未光滑，可先在 \(\epsilon>0\) 开始并用有限格内强连续性取限。

## 3　同一面集上的条件概率与导数

### 3.1　由小圈边界找昂贵改场

以下 \(B_{\lambda r}(z)\) 收面中心，所有半径取整并允许固定格步裕量。中心以间距 \(r\) 到 \(2r\) 的直积网覆盖。给 \(D\) 中每个将要使用的锚 \(z\) 取两份光滑加权作用
\[
 A_z=\sum_p \gamma_{zp}^2 k_p,\qquad
 B_z=\sum_p \tilde\gamma_{zp}^2 k_p .                            \tag{RI14}
\]
第一份权在半径 \(7r\) 内为一，\(8r\) 之外为零。第二份权在半径 \(Hr\) 内为一，\(2Hr\) 之外为零。权平方根取值在 \([0,1]\)，空间 Lipschitz 常数分别为 \(C/r,C/(Hr)\)。所有这些面及相邻边严格在 \(D\) 内。\(D\) 自身取边长 \(O(R)\) 的立方内边，锚距其外部至少 \(3Hr\)。\(H\) 是下文选定的固定大数，与辅助算子 \(H_0,H_1\) 区别开。

先取充分大的固定 \(K\) 使
\[
 \rho(\exists z:B_z>K)
       \le C L^4\exp[-\beta K/4+C_H r^4\log(2+\beta)]
       \le \exp[-(2C_*+10)\beta].
 \tag{RI15}
\]
用 PF38，将面以所含的一条轴分四组，及 \(r^4\log\beta=o(\beta)\)。即使稍后将 \(H\) 定得非常大也只需继续取充分细的格。由 PF36 的一步上端和 RI2，所有 \(t\ge1\) 有 \(\sup_U|b_t|^2\le C e^{C_*\beta}\)。故可以在通常概率下先去掉这一件全场异常。

**内盒事件。** \(H=H(a_0,K)\) 足够大时，
\[
 A_z>a_0/2,\quad B_z<2K\quad\Longrightarrow\quad
 \Delta_{D_{Hr}(z)}(U)\ge a_0/4,                             \tag{RI16}
\]
其中 \(\Delta\) 是在指定边集内任意改动、保持其余原边后可降低的最大作用量。事实上取同心立方壁 \(S_j\)，令 \(E_j=\sum_{p\subset S_j}2k_p\)。每面只进入一壁，故 \(10r\le j\le Hr-2\) 中有 \(j E_j\le C K/\log(H/12)\)。由 [PF47–50](math_tools/handoffs/2026-12-15/physical-force163/README.md) 的边界延拓，在该壁固定内填时，可使盒内总面价至多 \(C(jE_j+(jE_j)^2)\)，取 \(H\) 后小于 \(a_0/4\)。内壁不动，任何变动的面均在盒内，原价至少 \(A_z\)。此步没有在选择最小壁后再对它微分。

对 \(D'\subset D\)，在给 \(U_{(D')^c}\) 的条件律中，极小点附近半径 \((1+\beta)^{-1}\) 的积球使
\[
 \Pr(\Delta_{D'}\ge h\mid U_{(D')^c})
       \le e^{-\beta h}\,[C(1+\beta)^3]^{|D'|}.                    \tag{RI17}
\]
这只是 PF42，单位三球每边面积元给三次幂。对 \(D'=D_{Hr}(z)\) 再条件到 \(U_{D^c}\) 并对至多多项式个锚取并，RI16 左侧在任一锚发生的条件概率至多
\(e^{-c\beta}\)，**对每个外壁一致**。不能先把 RI15 的全场界当成条件界。也不能直接在半径 \(R\) 的大盒上取整份积球，因其格点数可能大于 \(\beta\)。

### 3.2　平滑的选择权

用光滑截断函数构造 \(0\le a_z\le1\)，只在 RI16 左侧内非零，且 \(A_z\ge a_0,\ B_z\le K\) 时为一。例如把分别在 \([a_0/2,a_0]\)、\([K,2K]\) 过渡的一升一降两截断相乘。取 \(D\) 的锚数 \(N_D\ge1\)，
\[
 \delta=\beta^{-B_*},\quad p=B_*\log\beta,\qquad
 l_D=p^{-2}\log\Big(N_D^{-1}\sum_z e^{p^2 a_z}\Big),\qquad
 h_D=e^{-p(1-l_D)}.                                             \tag{RI18}
\]
\(B_*\) 是充分大的固定数。于是 \(0\le l_D\le1\)，全零时 \(h_D=\delta\)，有一个一时 \(h_D\ge \exp(-\log N_D/p)\ge1/2\)。由 RI17，在每份条件律中 \(E_D h_D^2\le\delta^2+e^{-c\beta}\)，\(E_Dh_D\le \delta+e^{-c\beta}\)，足够给 RI5。\(D\) 内取外壁局部性仍与 RI10 一致。

\(\nabla l_D\) 为 \(\nabla a_z\) 的凸平均。\(\nabla a_z\) 的每个组成项在相应作用有固定上端的过渡区内。以 \(\mathcal F_D\) 表示盒及一格外扩内有某根 \(F_g\ge\log\beta/\sqrt\beta\)。由 SU10，有
\[
 \frac{|\mathcal D h_D|^2}{h_D^2}
 \le C\log^2\beta\left(\frac1{\beta r^2}
             +\frac{r^4\log^2\beta}{\beta^2}
             +\frac{r^4}\beta\mathbf1_{\mathcal F_D}\right).
 \tag{RI19}
\]
最后一项也可对面直接作 Cauchy，用每边六面、权至多一及过渡区相应总加权作用为常数，将 \(r^4\) 改成一。于是 RI7 取头两项之和为 \(\kappa\)，取 \(\Lambda=C\log^2\beta/\beta\)。虽内盒事件很稀有，这里只对选择权付对数导数，未对条件配分求差商。

### 3.3　积分并覆盖

把全格按各轴长 \(R\) 到 \(2R\) 分块，给每块配一个同中心半径 \(5R\) 的大盒 \(D\)，锚取满足上文内部余量的全部网点。每根边在有界多份 \(D\) 中。若 \(e\) 位于此块且 \(e\in\mathcal B_R\)，则距离见证的格点至多 \(r+1\) 有锚，其 \(A_z\ge a_0\)。在 RI15 的补事件上，\(h_D\ge1/2\)。

RI8 有 \(Z(t)\le C\)；当 \(t\ge(\log\beta)^2\) 时，用 [PF13](math_tools/handoffs/2026-12-15/physical-force163/README.md) 在 \([0,1]\) 带及热尾 \(e^{-t}\)，对每个根的 \(O(R^4)\) 个相对偏移求和，得 \(Z(t)\le C e^{-c\log^2\beta}\)。不对全场并力事件。故
\[
 \int_0^{2T}u(t)\,dt
 \le C\left(\beta^{-1/2}\log^3\beta+T e^{-c\log^2\beta}
             +T\sqrt{\beta R^3\delta}\right)=o(1).
 \tag{RI20}
\]
取 \(B_*\) 大于 \(1+3\log_\beta R+2\log_\beta T\) 的固定上端再加二即可，同时使 RI18 的下端成立。RI13、RI15 得 RI4。此时的主项 \(R^2\) 来自原条件方差，未使用有限作用驻点的分类、沿不同半径的梯度最大值或预设的更新混合。

**一个更一般的表述。** RI14–19 可换成任一只读内盒的分数 \(a_z\)，条件支撑概率至多 \(\beta^{-2B_*-2}/N_D\)，且其归一导数有 RI19 中括号内的上端。此时不必有作用降幅。只要被检验的事件强制有一项 \(a_z=1\)，同样得到扣除该事件的梯度质量界。离开内盒时须另算 RI10 的权导数。若不用第一小段时间的粗界，RI13 仍显式保留它的费用。

## 4　预定时刻、预定半径和多项式精度

RI4 中的区间平均可直接改成预定时刻。对 \(T\ge 4\log^2\beta\) 仍用 RI3，记 \(x_+=\max(x,0)\)。有
\[
 \boxed{\quad
 E_\rho\sum_{e\in\mathcal B_R}|b_{T,e}|^2
       \le \frac{C R^2}{T}\left(1+\log_+(T/R^2)\right).
 \quad}                                                          \tag{RI21}
\]
特别可选某个 \(t\in[T,2T]\) 免掉括号中的对数。RI21 是全体实列的平方和，故可以在获得时刻和乘子后任取一个收缩投影。其证明不需要复杂的时间最大值不等式。

在 \(\mathcal H=L^2(\rho;\text{一形式列})\) 上将事件投影记为 \(P\)。令
\(v(x)=P e^{-T(1+x/2)H_1}b_0,\ -1\le x\le1\)。在 \(x=0\) 的 Taylor 多项式 \(p_n\) 逐项误差
\[
 \|v-p_n\|_{\infty,\mathcal H}\le C2^{-n}
\]
由谱定理及 \(e^{-y}y^j/j!\le1\) 得到。RI13–20 在 \([T/2,3T/2]\) 同样适用，故 \(\int_{-1}^1\|v\|^2\le C R^2/T\)。Legendre 的次数 \(j\) 归一基在零点的平方至多一，因奇数阶为零，偶数 \(2j\) 给
\((4j+1)\binom{2j}{j}^2/(2\cdot16^j)\le1\)，由相邻比可证。故
\[
 \|v(0)\|\le C2^{-n}+
              \sqrt{n+1}\left(C R/\sqrt T+C2^{-n}\right).
 \tag{RI22}
\]
取 \(n=\lceil\log_2(2+\sqrt T/R)\rceil\) 得 RI21。对有界倍宽的任意一段可按相同办法同时得到全部内点的逐时结论。这个对数来自实轴上的定点与积分比较。[RD40a–c](math_tools/handoffs/2026-12-15/physical-rings166/DISTANCE.md) 在复时间射线上保留内部梯度耗散，再用圆盘面积平均，能直接去掉它。

### 4.1　可以在 \(\beta\) 倍费用上同时计环

令
\[
 r=\lceil\beta^{1/6}\rceil,\qquad T=\beta^{4/3}/\log^4\beta ,
 \qquad R=\lceil\beta^{\theta}\rceil,\qquad 1/6<\theta<2/3 .
\]
设 \(W\) 为 SU9–13 的坏事件乘子，任意固定小作用阈值，锚半径取 \(r\)，大盒半径取 \(R\)，在每点以起点第一根出边上的 \(W\) 给四分量共用。亦可按 SU13 对布局取平均。由 RI21、PF13，
\[
 \begin{split}
 E_\rho\sum_e W(e)|b_{T,e}|^2
      &\le C R^2 \log\beta/T,\\
 \beta\mathfrak h((1-W)b_T)+\beta\|\delta_U((1-W)b_T)\|^2
      &\le C\beta\log\beta/T .
 \end{split}                                                       \tag{RI23}
\]
这里 \(\delta_U=\sum_iD_i^*\) 是格点散度，第二式要求 \(f\) 点规不变。第一式把每个 \(A_z\ge a\) 包在 \(\mathcal B_{10R}\) 内。力例外在每个根作相对偏移求和。用 [SV7](math_tools/handoffs/2026-12-15/physical-survival164/README.md) 的乘积式。配置导数项在乘 \(\beta\) 后至多 \(C\beta^{-1/3}\log^2\beta\) 加力例外，足以使用所列右端。异边项至多
\(C\beta R^{-2}\) 乘第一式右端，因乘子在两邻边上不相等就有同类事件。格点散度先提出同一顶点的乘子，再用此界，原梯度的格点散度为零。最后 \(\|H_1b_T\|\le C/T\)。若另加固定多种 SU9 的锚，这个论证按各自的 RI3 取共同 \(T\)，而无需按单独的 \(T\) 选不同表。这里和下文 \(\log\) 均为自然对数。

给 \(R=\lceil\beta^\theta\rceil\) 的盒内任意固定小作用阈值，RI21 可将其中心数随格精度增长的并集按 \(R^2\) 计。这一区别允许在 \(\theta<1/2\) 时仍对 \(\beta\mathfrak h\) 作估计。例如在 \(\theta=1/4\) 上，第一项至多 \(C\beta^{-5/6}\log^5\beta\)，第二项至多 \(C\beta^{-1/3}\log^5\beta\)。若只依赖空间 Lipschitz 上端，第二式会多出 \(\beta^{1/2}\)。

## 5　未截梯度的空间估计

### 5.1　可直接接别的盒筛选法

若 \(f\) 点规不变，记 \(D_i b_j(x)=\operatorname{Ad}_{U_{x,i}}b_j(x+\hat i)-b_j(x)\)，\(A_U=\sum D_i^*D_i\) 逐方向作用。用 \(\nabla\) 表示配置空间联络导数，\(D\) 表示格上全部 \(D_i\)。在下面的式子中 \(b=b_T\) **不乘任何截断**。记
\[
 I_R(T)=E_\rho\sum_{e\in\mathcal B_R}|b_e|^2,\qquad
 J(b)=E_\rho\sum_p\sum_{e\in p}|1-P_p|\,|b_e|^2.
\]
对 \(R\ge r\gg1\)，固定充分小的 \(a_0\)，
\[
 \boxed{\quad
 \beta^{-1}\|\nabla b\|^2+\|Db\|^2+J(b)
 \le C\left(T^{-1}+r^{-2}+I_R(T)\right).\quad}                 \tag{RI24}
\]
同式允许在 \(J\) 中以距 \(e\) 至多十步的最大弦长替换邻面之和。右端 \(T^{-1}\) 可换成 \(\mathfrak h(b)\)，此时只用水平性及有界总范数。

证明。先用 [SV16–17](math_tools/handoffs/2026-12-15/physical-survival164/README.md) 的逐面差分及交换子证明，把前两项上控为
\(C/T+C J_{\rm loc}(b)\)，其中 \(J_{\rm loc}\) 用上面所说的最大弦长。把全格按各轴在 \([r/4,r/2]\) 的长度不交分盒，按出边基点计。给定场，盒及十格外扩的总面价超过 \(a_0\) 时，本盒**全部出边**均属 \(\mathcal B_R\)，故这批盒合付 \(2 I_R(T)\)。其它盒内按 \(2,4,4\) 作 Hölder，第一因子至多 \(C\sqrt{a_0}\)，因 \(|1-P_p|^2=2k_p\) 且相对偏移有限。在后两因子中用 \(|b(x)|\) 的四维离散 Sobolev 加均值项，即 [BA38、55](math_tools/handoffs/2026-12-15/physical-balance165/README.md) 的立方盒版本，
\[
 \left(\sum_{x\in Q}|b(x)|^4\right)^{1/2}
  \le C\sum_{x,x+\hat i\in Q}|D_i b(x)|^2+
           C r^{-2}\sum_{x\in Q}|b(x)|^2 .                       \tag{RI25}
\]
矩阵和多列取总 Euclidean 范数，逐邻边用等距搬运后反三角不等式。未对好坏盒指示量求导。加总并取 \(a_0\) 足够小吸收即证。这里不需先假定根落在好盒，也没有把坏盒中的配置导数以梯度质量逐点控制。

### 5.2　两档可以复查的代价

第一档只需本页 RI3–21。取 \(r=\lceil\beta^{1/4}/\log\beta\rceil,\ T=\beta,\ R=\lceil r\sqrt{\log\beta}\rceil\)。RI3–21 的证明仅用 \(r^4\log\beta=o(\beta)\)、多项式大小及 RI3 的第二个条件，故也适用。于是
\[
 I_R(T)\le C\beta^{-1/2},\qquad
 \beta^{-1}\|\nabla b_T\|^2+\|Db_T\|^2+J(b_T)
               \le C\beta^{-1/2}\log^2\beta .                   \tag{RI26}
\]
两个半径及时间都预定。选时不依赖列数，也不依赖哪种原场采样更新。

第二档用 [配置距离估计 RD2](math_tools/handoffs/2026-12-15/physical-rings166/DISTANCE.md)。取 \(r=\lfloor c_r\beta^{1/4}\rfloor\)，\(T=c_t\beta^{3/2}/\log\beta\)，常数缩小到适用范围。对任何固定 \(A>0\)，\(R=\lfloor A\sqrt{\beta/\log\beta}\rfloor\)，
\[
 \boxed{\quad
 \begin{aligned}
 I_R(T)&\le C_A\beta^{-1/2},\qquad
 I_r(T)\le C\,\beta^{-1}\log\beta,\\
 \beta^{-1}\|\nabla b_T\|^2+\|Db_T\|^2+J(b_T)&\le C\beta^{-1/2}.
 \end{aligned}\quad}                                             \tag{RI27}
\]
确实沿复时间射线的 RD40a–c 去掉了定点对数，RD2 中 \(D_*^2/T\le C_A(\beta^{-1/2}+\beta^{-1})\)；改取 \(R=r\) 后为 \(O(\log\beta/\beta)\)。后一档的 \(J\) 保留绝对值。这个阶数和单面弦长的裸波动尺度相同，并不意味着配置梯度在该尺度是独立的。用 RI25 给同一 \(T\) 的全部列同时计费，即使有的列很小，也不另付这种列的个数。若改在单列上除以其根质量，右端也须作相同的除法。

### 5.3　多步平行搬运

取任意预定有向单位步字 \(\pi=(a_1,\ldots,a_s)\)，令 \(T_\pi=T_{a_1}\cdots T_{a_s}\)，\(T_{-i}=T_i^*\)。由平移和纤维正交性，逐项展开再用三角不等式，得
\[
 \|(T_\pi-I)b\|^2\le s\sum_{\ell=1}^s\|D_{|a_\ell|}b\|^2
             \le C s^2\beta^{-1/2}.                              \tag{RI28}
\]
因此任意 \(s=o(\beta^{1/4})\) 的这类搬运在总均方下趋于恒等。对刚好同端点的两路，读其中一路后倒行另一路，长度取二者之和。若用随场选路，足够按每条有向边在所有出发点的路径中被使用的次数计费。具体地令 \(\pi_x\) 从 \(x\) 出发，各路长至多 \(s\)，每条无向边的总使用次数逐场至多 \(H\)，逐步作 Cauchy 得
\[
 E_\rho\sum_x
   |\operatorname{Ad}_{U(\pi_x)}b(\operatorname{end}\pi_x)-b(x)|^2
       \le C sH\beta^{-1/2}.                                     \tag{RI29}
\]
这一步可在看见原格后选路。若许多出发点共用同一条边，不能用单条路径的长度代替 \(H\)。后文所用的速度算子可以直接由这种路径差构成。

## 6　回到标量及真实运动

沿用 [SU34–39](math_tools/handoffs/2026-12-15/physical-screen165/README.md) 的整批标量，\(g=(\sqrt{w_j})_{j\ge1}\)，\(Z_*=XL^2\)，在 RI27 的预定时间取
\(\tilde g_j=\phi(e^{-TH_0}g_j)\)。同一 \(\phi\) 在 \([0,3/4]\) 为零，在 \([7/8,1]\) 为一。由 \(T=o(L^2)\)，SU34 仍然成立。设 \(P_s\) 在本节表示一个正的速度协方差附加项，给定场后满足下列任一组条件或其凸组合。

* \(0\preceq P_s\preceq A_U+\mathbf1_{\mathcal B_R}\)，半径及阈值按 RI27。
* \(P_s\) 的型为 RI29 左侧那种逐点搬运差平方和除以 \(s_0 H\)，其中 \(s_0,H\ge1\) 分别是路径长和占用上端。允许同时用四个方向或相邻时刻不同的选择，但一次凸平均的权重若依赖原场，须使用逐场统一的占用界。

格点导数和搬运在同一场下作用，故链式法则中的 \(\phi'\) 对该列所有格点相同。由 RI27、29，
\[
 \frac1\beta E_\rho\sum_j |d\tilde g_j|^2\le C/Z_*,\qquad
 \frac1\beta E_\rho\sum_j (d\tilde g_j,P_s d\tilde g_j)_x
                       \le C/(Z_*\sqrt\beta).                    \tag{RI30}
\]
第二种逐场型实际被 \(A_U\) 支配。对平衡绝对连续运动，若在水平向量上
\[
 \beta E[v_s v_s^\top\mid U_s]\preceq c_s I+d_s P_s,\qquad
 \omega^2=\left(\int_0^{t_{\rm run}}
                  \sqrt{c_s+\beta^{-1/2}d_s}\,ds\right)^2 ,
\]
则单步整表费用至多 \(C\omega^2/Z_*\)。沿时求导后在联合 \(L^2\) 用 Minkowski 即得。对同一可逆整步重复 \(k\) 次，\(P_{\rm same}\) 读首末原片对的相同标签，在 \(\omega^2\le c Z_*\) 且 \(c\) 充分小时，
\[
 P_{\rm same}\le X^{-\tau},\quad \tau>0\text{ 固定}
 \quad\Longrightarrow\quad k\omega^2\ge c_\tau XL^2\log X .     \tag{RI31}
\]
这里直接用 SU37，实际首末读数及其两次错读费用沿用该式，未把热平滑标签作实际读数。取 SU38 的全秩速度，以 \(A_U\) 为协方差乘 \(\beta\) 后的值，新增能量可只放在 RI27 的坏盒中，只要同时满足以上平衡和速度条件。此时
\[
 k\,t_{\rm run}^2\ \ge c_\tau XL^2\sqrt\beta\log X
       \qquad(t_{\rm run}^2\le c XL^2\sqrt\beta).                \tag{RI32}
\]
若只用 RI26，则右侧和小步条件右端同时除以 \(\log^2\beta\)。若运行时间表或核沿步变化，不得照搬重复同一可逆核的对数增益。对无附加速度的原梯度扩散，这里没有声称相同的 \(\sqrt\beta\) 因子。

**可以否定的分支。** 原 S1 的无界支强制 RI31。若在同一提取上确有一族符合前述条件的运动使 \(P_{\rm same}\le X^{-\tau}\)，却有 \(k\omega^2=o(XL^2\log X)\)，就排除了该支。只验证速度、单次接受率或长轨迹中是否至少换号一次，都不能得到所需的首末相合上端。相反，若更新在近守恒量上几乎恒等，RI31 可以完全满足。

## 7　合用时的界线与重算

* [RD](math_tools/handoffs/2026-12-15/physical-rings166/DISTANCE.md) 将任一固定小作用上端内的校正后曲率作测试，得到配置距离下端。条件大偏差中分母按严格内点森林选规，分子按一个方向剥面，留下的是三维壁的 \(\log\beta\) 费用。末档选择权随时间减小。RI26 与 RI27 分列是为保留两套可以分别核查的常数选择。
* [WT](math_tools/handoffs/2026-12-15/physical-weights166/README.md) 改用局部 Hessian 读数，给三色体积及最低格动量的交换子下端。[OD](math_tools/handoffs/2026-12-15/physical-order166/README.md) 用四向交叉及完整扫描比较实际失配，OD3 不需要 S1。WT 和 OD 依各自所列热时间给出结论，不能把各档不同时间的上下端直接相减。
* [ME](math_tools/handoffs/2026-12-15/physical-mesh166/README.md) 针对普通无缝圆，给有上游条件的十六次镜像随机求积，以及可直接验算的四个 Wilson 格。有限格判据有通过和未通过的例子。位运算上端不提供原实表的收敛速度。本轮没有新生产场或原低温实测。

**对照。** RI5–13、21–22 是一般的估计。平坦紧 \(U(1)\) 的伴随搬运无转色，三份独立 Maxwell 的括号亦为零。尤其不能用 RI28 的小量单独推出正隙。对 \(E=2\pi/x\)，比较 \(YE\) 时方盒 \(x=Y\) 恒得 \(2\pi\)，固定 \(Y\) 后仅令 \(x\to\infty\) 得零。加细在每个固定物理盒先做。紧圆模型的原热迹还须另计通量，见 WT §9。四维共形窗口即使有非阿贝尔括号，其有物质或热边界的原测度与这里不同。即使另得相同局部不等式，也还缺真实 \(P_{\rm same}\) 或热迹的严格优势，不能排除共形表。固定 \(Z=1/T_c\) 的解禁闭点容许三维 Ising 长关联，本轮不在它附近假设一致混合。辅助时间、给定热历史的必要条件及指定相的物理谱底三者分开。未证原四维低温上端、单尺度 32 条件或共同正隙。

**复算。** 在本目录执行 `python3 -I -B check.py`。RI 部分核对条件重抽在真实加权表上的平衡与正序、二维光滑环面上归一化导数的符号和方差导数、Legendre 评价和非对易投影、随场选路的逐边占用及各档幂次。保留两个故意去项的失败对照。另调用 RD 脚本。离线只需 Python 与 NumPy。WT、OD、ME 的复算入口各在本轮同名目录。程序给出可重复的有限检查，没有用测试次数代替连续极限或泛函不等式证明。
