# 在任意旧壁下生成加权小图

ND22–36。沿 [LY1–9](../physical-layer172/REFINE.md) 的商格、两开提升和两份直和，\(B=1+\log\beta,\ \varepsilon=B^{-10}\)，全格 \(V=L^4,\ 8\mid L,\ \beta\to\infty,\ \beta=O(\log L)\)。单份的原概率输入仅为 [NV39](../physical-stable172/FOUR.md)
\[
 \Pr_\rho\left\{\min_h H^0(U,h)>B^{C_0}V\right\}
    \le C e^{-cV/\beta^4},\qquad
 H^0(U,h)=\sum_e(1+\beta|(h\cdot U)_e-1|^2)^2 .
 \tag{ND22}
\]
增大 \(C_0\) 吸收固定常数。后文用 \(H_D^0\) 对边集 \(D\) 限制，收两份。试验规只在估计概率时使用，实际第一边缘始终是 \(\mu=\rho^{\otimes2}\)。若只有一般阈值 \(M V,\ 1\le M\le B^{C_0}\) 下的失败率 \(\eta_\beta(M)\)，后文仅把 ND22 的两份例外换为 \(2\eta_\beta(M)\)。

## 1　尺度与加权延拓

取
\[
 J=\lceil\sqrt{B/\log B}\rceil,\quad
 r_i=\left\lceil\beta^{(1-i/J)/2}\right\rceil\quad(0\le i\le J),
 \qquad U_*=\sqrt{B\log B}.
 \tag{ND23}
\]
只考虑充分大的 \(\beta\)。相邻比介于 \(\frac12\beta^{1/(2J)}\) 与 \(2\beta^{1/(2J)}\) 之间，最小比趋于无穷，最大比 \(\le e^{C U_*}\)。每只盒的四边在 \([r_i,2r_i]\)，终级 \(r_J=1\)，终级直接 Gibbs 而不立散度图。对宽度量级 \(r\) 的闭盒 \(C\) 令 \(\rho_e=1+\min_{x\in e}\operatorname{dist}(x,\partial C)\)，取
\[
 H_C(X,g)=\sum_{e\subset C} \frac r{\rho_e}(1+\beta|(X^g)_e-1|^2)^2,
 \qquad T_C=\min_{g_I}H_C(X,g)
 \tag{ND24}
\]
于固定当前壁值下，\(I\) 下标用于点规时表示严格内点。全闭盒，包括切向壁和四个原对象。\(H_C\ge c |C|\) 且 \(\sum_{e\subset C} r/\rho_e\le C B r^4\)，\(|C|\) 按商格盒点数。对任意试验规 \(h\)，有
\[
 T_C\le C H_C(X,h)+ C r B\big(
       H^0_{\partial C}(X,g)+H^0_{\partial C}(X,h)\big).
 \tag{ND25}
\]
两项壁上只取切向壁边。确实对 \(a=g h^{-1}\) 的壁值按 [LY2–3](../physical-layer172/REFINE.md) 最大半径径向最近格点延拓。归一半径乘 \(r\)，在 \(j\le{\rm 半径}<j+1\) 的层，未加权切向差四次和至多 \(C r/(1+j)\sum_{\partial C}|\partial a|^4\)。证明用相邻投影间距 \(s\lesssim r/(1+j)\)，三维面上两点差四次至多 \(C s\) 乘半径 \(C s\) 邻域的差四次和；每根壁边同层只出现固定次，因为该邻域在此层的逆像直径有界。靠中心的固定层直接用整壁振幅。该层权至多 \(C r/(1+r-j)\)，故总前因子至多
\(\sum_{j=0}^r C r^2/[(1+j)(1+r-j)]\le C r B\)。
与试验场相乘，弦距双不变和四次三角即 ND25。允许任意大壁振幅，无须连续填平球面拓扑次数。

## 2　固定壁的真实坐标

沿 [ES6–8](../physical-spin172/FRAME.md)。主对数 \(Z\) 取在固定小角域，\(u=\delta Z_I\)，沿内点左规速度 \(f\) 写
\(B_Z f=-\partial f+E_Z f,\ M_Z=-\delta B_Z,\ \Delta=\delta\partial\)。
这里 \(B_Z\) 是边速度，与 [ND13](NORMAL.md) 的面括号 \(B(Z)\) 不同。逐边 \(|(E_Z f)_e|\le C|Z_e|(|f_x|+|f_y|)\)。ES6 给小四范域内 \(M_Z\) 可逆、正行列式和同壁的 \(g_I\mapsto u\) 单射。该单射也适用于只限制非壁边。因 \(w_e\ge c\)，这里的加权小域包含于上述适用范围。

设同壁有一个小代表 \(Z^0\)，给定内点读数 \(u\)，令 \(Y=\partial\Delta^{-1}u\)。有
\[
 B^2(\|Z^0\|_{4,w}+\|Y\|_{4,w})\le c_1\varepsilon
 \Longrightarrow\
 \exists Z:\ \delta Z_I=u,\quad
 \|Z\|_{4,w}\le C B^2(\|Z^0\|_{4,w}+\|Y\|_{4,w}) .
 \tag{ND26}
\]
沿散度直线延续，取 \(M_Z f=\delta Z_I^0-u,\ \dot Z=B_Z f\)，壁边不动。由 [ND11](NORMAL.md) 和 [NV44](../physical-stable172/FOUR.md) 的零壁临界嵌入 \(\|f\|_\infty\le C B\|\partial f\|_4\)，
\[
 \|\partial f\|_{4,w}
 \le C B^2\|Z^0\|_{4,w}+\|Y\|_{4,w}
             +C B^3\|Z\|_{4,w}\|\partial f\|_{4,w}.
 \tag{ND27}
\]
在 \(\|Z\|_{4,w}\le\varepsilon\) 时吸收末项，\(\|\dot Z\|_{4,w}\) 同阶控制，取 \(c_1\) 足够小使延续全程在 \(\varepsilon/2\) 内。有限格规群紧性和内点导数可逆给延续到底。只在存在性证明用最小点，不对它求导。

四块联合，\(N_I\) 是四块严格内点总数，\(h_0=(2\pi^2)^{-1}\)。取 \(0\le\zeta\le1\) 光滑，在 \([0,1/16]\) 为一，在 \([1,\infty)\) 为零。用相对于归一 Haar 的成功密度和失败质量
\[
 \begin{split}
 q_C^1(X,g)&=\zeta(\|Z_C\|_{4,w}^4/\varepsilon^4)
 h_0^{-N_I}\det M_Z\,(\beta/2\pi)^{3N_I/2}e^{-\beta\|u\|_2^2/2},\\
 q_C^0(X,g_{\partial C})&=1-\int q_C^1(X,g)\,dg_I .
 \end{split}
 \tag{ND28}
\]
图外延零。第一式含全闭盒加权截断，行列式和散度仅读非壁边。雅可比和单射给 \(0\le q_C^0\le1\)。第一式接受后停止，其余质量乘下一节**归一的**细分实验；\(q_C^0=0\) 时无须作除法。固定阶导数至多 \(e^{{\rm poly}_j(\beta)}\)，来自局部光滑对数、有限行列式展开及紧 Haar 积分。反向比较无需新的成功率下界。

生成 ND28 时可先抽独立 \(u_C\sim N(0,\beta^{-1}I)\)，有图内逆时按 \(\zeta\) 接受。只在概率证明中记录
\[
 A_C=\min(\beta^2\|\partial\Delta^{-1}u_C\|_{4,w}^4,\ \beta^2).
\]
由 ND26、弦弧可比和成功支撑，
\[
 \begin{array}{ll}
 \text{未接受}& T_C+A_C\ge c\beta^2 B^{-8}\varepsilon^4,\\
 \text{接受}& H_C(X,g)\le C B^8(T_C+A_C).
 \end{array}
 \tag{ND29}
\]
若严格小于首行阈值，则极小点给全闭盒小代表，\(A_C\) 未截，ND26 进入截断恒一域且给次行。否则成功时用 \(\sum w\le T_C\) 和 \(\beta^2\varepsilon^4\) 即可。给定在访盒清单及此前历史，同层的辅助高斯独立。按 [NV46](../physical-stable172/FOUR.md)，\(\beta\) 倍逐边方差有统一上端，故 \(E A_C\le C B r^4\)。用 \(e^x\le1+(e-1)x\) 于 \([0,1]\) 得
\[
          \Pr\{\sum_{\rm 同层}A_C>C' B V\mid\text{此前历史}\}
                         \le e^{-cV/\beta^2}.
 \tag{ND30}
\]
没有对未截的四次式取正指数矩。

## 3　网移同时控制整只子盒的加权矩

固定一只第 \(i<J\) 层未接受父盒 \(C\) 和旧壁，\(s=r_{i+1}\)。先以 \(e^{-H_C}\) 在严格内点按归一 Gibbs 临时取 \(h\)，\(h=g\) 于旧壁。各轴将父段均分成接近 \(3s/2\) 的整段，全部内分点在本轴共同平移从 \([-\lfloor s/8\rfloor,\lfloor s/8\rfloor]\) 等可能选的整数，四轴独立。相邻比趋无穷，取最接近的段数再将余数均摊，可使各段都在 \([s,2s]\)，\(s=1\) 时直接用一或二。对候选 \(\alpha\)，记 \(D_\alpha\) 为新增切向壁边，去掉所有旧壁边，\(W'_\alpha\) 是新增点，严格位于父盒内部。定义
\[
      G_\alpha(h)=\sum_{C'\ {\rm 子盒}} H_{C'}(X,h),\qquad
      E_\alpha G_\alpha(h)\le C B H_C(X,h),\qquad
      s H_{D_\alpha}^0(X,h)\le G_\alpha(h).
 \tag{ND31}
\]
此处连边界层的试验矩也一起选。每根边只入有界多子盒。距最近旧壁的贡献 \(\le C s/\rho_{e,C}\)，不超过固定倍父权。对任一轴每个给定距离 \(l=0,\ldots,2s\)，边距内分点为 \(l\) 的概率至多 \(C/s\)，因为窗口内只有固定多个可能的分点。按 \(s/(1+l)\) 相加即 \(C B\)。当 \(s\) 有界可直接用固定倍。后式因为所有新增壁边至少在一只子盒的切向壁上。

对 \(G_\alpha/(CB H_C)\) 在二以内为一、四以上为零的光滑函数，用候选均值归一，均值至少 \(1/2\)。再按临时 \(h\) 律积分，得选网密度 \(\pi_{C,\alpha}(X,g_{\partial C})\)，相对均匀候选平均为一且逐点至多二。实际新壁规给网后仅用
\[
    \kappa_D(X,g)=
     \exp[-H^0_D(X,g)]\big/\int\exp[-H^0_D(X,k)]\,dk_{W'},
    \qquad k_{\rm 旧壁}=g_{\rm 旧壁}.
 \tag{ND32}
\]
其读边两端均在新旧壁并。给定实际新壁后各子盒独立。终级 \(i=J\) 不作 ND28，直接在旧壁给定时按 \(e^{-H_C}\) 抽严格内点，称末盒。该级权有绝对上端。全程只有实际网和实际规保留，临时 \(h\) 已在概率定义中积掉。网密度各固定阶原边导数是多项式，因 \(H_C\ge c|C|\)，试验 Gibbs 的导数至多是其原密度乘多项式。各级由叶到根均归一。

初级在商格用段长 \([r_0,2r_0]\) 的整张周期网，均匀平移。上面 \(H_C\) 的位置换成两份全格 \(H^0\)，\(G_\alpha\) 是所有初级闭盒 \(H_C\) 之和，\(D\) 是全部初级壁边。ND31 只有随机分点项，每轴指定距离概率 \(\le C/r_0\)。先按全格 \(e^{-H^0}\) 临时取 \(h\)，用相同归一选网，再只按实际壁 Gibbs 取 \(g\)。仍只有一次相对均匀平移至多二的实际密度。

## 4　只对在访节点收费

写 \(U_i=\sum_{C\ {\rm 在访第}\ i\ {\rm 层}} T_C\)。给定上一层成败和已有壁，设一批继续细分的父盒。用临时 \(h\) 法作正向概率估算。有
\[
 \begin{split}
 \sum_{\rm 父}H_C(X,h)&\le C(U_i+B V),\\
 s\sum_{\rm 父} H_D^0(X,g)&\le C B(U_i+B V)
 \end{split}
 \tag{ND33}
\]
第一行例外至多 \(e^{-cV}\)，第二行再付 \(e^{-cV/s}\)。确实取各父盒最小点的逐点半径 \(c\beta^{-3}\) 帽，每点 \(H_C\) 的对数密度导数至多 \(C\beta^2 r_i\)，故分母至少 \(e^{-U_i-CBV}\)。分子留一半指数可控第一行。按 ND31 和实际选网支撑，\(s\sum H_D^0(X,h)\le C B\sum H_C(X,h)\)。在试验新壁点值附近同取帽，新增点总数至多 \(CV/s\)，分母对数损失至多 \(CBV/s\)。分子留一半指数即次行。这里条件于给定原场和历史，未用任何新的原场条件律。

对子盒用 ND25，试验即同一个 \(h\)。新壁费用已由 ND33 及 ND31 收下，旧壁上 \(h=g\)，其 \(s\) 倍费用不超过父盒试验费用。每个边的子盒重叠有界，因此
\[
      U_{i+1}\le C B^2(U_i+B V),\qquad
      U_0\le C B^{C_0+4} V .
 \tag{ND34}
\]
第二式用初级的同一证明和 ND22。与 ND30 及 ND33 汇总，除 \(C e^{-c V/\beta^4}\) 外，所有 \(U_i+\sum_{\rm 同层} A_C\le V e^{C U_*}\)，因为 \(J\log B\le C U_*\)。给 \(i<J\) 记 \(n_i^0\) 为未接受数，\(N\) 为所有实际在访节点总数，含初级与末盒。由 ND29 及每个未接受父盒至多 \(C(r_i/r_{i+1})^4\) 个儿子，
\[
 \boxed{\quad
 \sum_{i<J}n_i^0\le V\beta^{-2}e^{C U_*},\qquad
 N\le C V/r_0^4+\sum_{i<J}C(r_i/r_{i+1})^4 n_i^0
              \le V\beta^{-2}e^{C' U_*}.
 \quad}
 \tag{ND35}
\]
未在每个潜在节点取并。终级费用无需再有高概率界，因为 \(r_J=1\) 可按整只末盒粗收。每只成功盒的加权小范数已由其联合密度支撑给出。

最后只保留实际离散记录的截断
\[
    \chi_N={\bf1}_{\{N\le N_*\}},\qquad
    N_*=V\beta^{-2}\exp(C_* U_*),\qquad
    E(1-\chi_N)\le C e^{-cV/\beta^4}.
 \tag{ND36}
\]
\(C_*\) 固定足够大。固定树时 \(\chi_N\) 为常数，不读试验点、最小规或辅助高斯，故连续场导数为零。若按一般 \(\eta_\beta(M)\) 输入，右边可换为 \(2\eta_\beta(M)+C e^{-cV/\beta^2}\)。反向估计只在固定树的支撑闭包上使用成功小域及 \(N\le N_*\)。
