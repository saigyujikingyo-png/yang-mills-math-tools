# 第二十二轮　固定块释放占真实时间损失的份额

## 1　结论与适用域

固定有限 \(\beta>0\)，四维各向同性纯 SU(2) Wilson 的无限格平移不变态。采用[原轴时间规和整片 Markov 性](seed19-sources.md)、[空间联合锥](../mirror-state/SPECTRUM.md)。以下为新的解析推导。只用三个单方向锥界，未假定质量隙、谱尾形状或聚类。时间规下中央片记 X，前后相邻整片 Y、Z 给定 X 后独立同律。P 是规范不变中央片上一步正转移，空间平移为 U。

设 F 是任意 k 条中央空间边，位置和相互间距不限制。对中央片规范不变函数 u 记
\[
 \begin{split}
 D_F^0(u)&=E\,\operatorname{Var}(u\mid X_{F^c}),\\
 D_F^-(u)&=E\,\operatorname{Var}(u\mid X_{F^c},X_{j<0}),\\
 D_F^\pm(u)&=E\,\operatorname{Var}(u\mid X_{F^c},X_{j\ne0}).
 \end{split}
\]
在原变量下可固定全部相应时间链接。以中央片为基片，额外的时间键独立。三者依次不增，\(D_F^-\le (u,(1-P^2)u)\)。它们允许块外全部信息，因而控制了任意外场权重乘局部读数、再减相应外部预测后的最佳试词平方。

取同一波的两个时间量
\[
 d=(u,(1-P)u),\qquad \eta=\|(1-P)u\|^2/d\in(0,1]\quad(d>0).
\]
设 \(b=6\beta\)，取
\[
 B_\beta=5\cdot13^{1/4}b,\qquad
 A_\beta=65000\beta>\tfrac{32}{9}27^{7/4}B_\beta .
\]
则有以下同分母估计
\[
 \boxed{\quad
 \sqrt{D_F/d}\ \le\ 4\sqrt\eta+5\sqrt{A_\beta Q_F}\,\eta^{1/8}.
 \quad}                                                        \tag{1}
\]
* 三种 D 都能取 \(Q_F=k e^{12\beta k}/3\)。
* 若 D 为 \(D_F^\pm\)，且 F 中任意两边不共空间面，则能改取 \(Q_F=k\)。特别地，单边完全热浴在 (1) 平方后的系数上界至多线性增长于 \(\beta\)。
* \(d=0\) 时 u 是平移不变部分，全部 D 都为零，由[整片与尾域](../mirror-state/SPECTRUM.md)可知。

这是相对于**真实的全部时间损失**的上界。相对于 \(\|u\|^2\) 还须乘 \(d/\|u\|^2\le\eta\)。在 \(\eta\downarrow0\) 时，即使固定块能读取中央片所有外部信息、逐阶优化响应，所占损失份额仍为 \(O_{\beta,k}(\eta^{1/4})\)。[先前固定盒的读数上界](../spectral-interval/RESIDUAL.md)仅控制只读盒内的试词，不能直接推出本式。本文不处理把整个随格距扩大的物理空间块当作固定 k 的情形。

## 2　用另一臂估计梯度的代价

先不使用空间谱。对任意 M 条不同空间边的集合 S、任意平方可积规范不变片函数 f，有
\[
 \boxed{\quad
 \sum_{e\in S}E|\nabla_e P f|^2
 \le B_\beta M^{3/4}\|f\|\sqrt{\|f\|^2-\|P f\|^2}.
 \quad}                                                        \tag{2}
\]
梯度用单位三球的度规。这一步也适用于空间周期各至少四的时间真空柱。证明的要点是把 f 的平方留在一臂上，用另一臂产生完全相同的条件协方差。

先设 S 中两边不共面，\(x=X_S,\ W=X_{S^c}\)。给定 \(W,Y,Z\)，x 的各分量独立，其密度为
\[
 p_Z(x)=\prod_{e\in S}\frac{e^{H_e\cdot x_e}}{Z_0(|H_e|)},\quad
 H_e=C_e(W)+\beta Y_e+\beta Z_e,\quad |C_e|\le4\beta ,
\]
其中 \(Z_0\) 是单球 Haar 归一量，公式中省略 W,Y。条件只需两邻片，由有限范围 DLR 即得。固定 W,Y，记 \(q(x)=E[p_Z(x)\mid W,Y]\)，积分所用 Z 先验是给定 W,Y 后的真实分布。设
\[
 \ell=\log q,\quad J=\Delta q/q,\qquad
 T(X)=\operatorname{Cov}\big((\beta\Pi_{x_e^\perp} Z_e)_{e\in S}\mid X\big).
\]
\(\Pi_{x_e^\perp}\) 是四维欧氏切平面正交投影。给定 X 后 Z 与 Y 独立，因此在固定 W,Y 后、再给 x 时得到的 Z 后验仍然是定义 T 的原分布。对混合核求导，有
\[
 |\nabla\ell|^2\le M b^2,\qquad
 \operatorname{Hess}\ell
 =T-\bigoplus_e E[H_e\cdot x_e\mid X,Y]I_3 .
\]
这用到球面线性函数的 Hessian 为该函数负值乘度规。特别有
\(\|T\|_{\rm op}\le b+\|\operatorname{Hess}\ell\|_{\rm HS}\)。

在每个混合分量中，
\[
 \Delta p_Z/p_Z=\sum_e\big(-3H_e\cdot x_e+|H_e|^2-(H_e\cdot x_e)^2\big).
\]
给定 W,Y,Z 后每项均值为零且相互独立。为避免常数多付一个 \(\beta\)，对单球置 \(U=H\cdot x,\ Q=|\nabla U|^2\)。在 \(e^U\) 倾斜下，积分两个散度 \(e^U\nabla U,\ e^U Q\nabla U\)，用 \(\Delta U=-3U,\ \nabla Q=-2U\nabla U\)，得
\[
 E Q=3 E U,\qquad E Q^2=5 E[UQ]\le 15b^2,\qquad
 E(Q-3U)^2=9E U^2-E Q^2/5\le9b^2 .
\]
按给定 x 的后验作 Jensen、再对各球相加，得到
\[
 \int J^2 q\le9M b^2,\qquad \int |\nabla\ell|^4 q\le15M^2b^2 .
\]
后一式用 \((\sum_e Q_e)^2\le M\sum_e Q_e^2\)。这里及下文的积分均相对归一乘积 Haar。

在球面乘积上，Bochner 恒等式给
\[
 \begin{split}
 \int q\big(\|\operatorname{Hess}\ell\|_{\rm HS}^2+2|\nabla\ell|^2\big)
 &=\int qJ\big(\Delta\ell+\tfrac12|\nabla\ell|^2\big)\\
 &=\int q\big(J^2-\tfrac12J|\nabla\ell|^2\big)\\
 &\le 9M b^2+\tfrac{3\sqrt{15}}2 M^{3/2} b^2 <16 M^{3/2}b^2 .
 \end{split}                                                     \tag{3}
\]
第一行可在正规正交标架中对 \(\frac12\Delta|\nabla\ell|^2\) 展开。交换一对协变微分给 Ricci 项，单位三球上等于 \(2|\nabla\ell|^2\)。乘 q 积分后，左边的拉普拉斯移给 q，另一项 \(\int q\nabla\ell\cdot\nabla\Delta\ell=-\int\Delta q\,\Delta\ell\)。末行用 Cauchy 和上一对二、四阶矩界。由平方范数的三角不等式，逐 W,Y 有
\[
 E[\|T\|_{\rm op}^2\mid W,Y]^{1/2}
 \le 5b M^{3/4}.                      \tag{4}
\]

另从 Y 臂对条件均值求导得到
\[
 \nabla_S Pf=\operatorname{Cov}\big(f(Y),(\beta\Pi_{x_e^\perp}Y_e)_e\mid X\big).
\]
可先固定 W,Z，以同一乘积密度对 Y 的后验求导。给定 X 后 Y 与 Z 独立，左侧正是 \(Pf(X)\)，Z 不进入结果。固定有限 S 的条件密度处处正且光滑，积分求导对有界 f 直接成立。一般 \(L^2\) 输入可作截断，用下述界闭合梯度，或给定 W,Z 后用 f 的条件可积性。两臂同律给
\[
 |\nabla_S Pf|^2\le V(X)\|T(X)\|_{\rm op},\qquad
 V=\operatorname{Var}(f(Y)\mid X).
\]
复 f 可分实虚部。对上式积分并作带权 Cauchy，
\[
 E[V\|T\|_{\rm op}]\le
 (E V)^{1/2}\big(E[|f(Y)|^2\|T\|_{\rm op}^2]\big)^{1/2}.
\]
第二项可按 W,Y 先用 (4)。这解释了为何无需给归一化晚波加四阶矩假设。最后，一根空间边最多与 12 条其他边共空间面，将任意 S 贪心分成至多 13 色，\(\sum M_c^{3/4}\le13^{1/4}M^{3/4}\)，即得 (2)。

## 3　用空间频率把 (2) 变成单边的相对上界

先取 u 的谱落在 \(t/2<1-P\le t\) 内，\(0<t\le1/4\)。定义 \(f=P^{-1}u\) 仅用于这一段正谱的估计，范数至多 \(4\|u\|/3\)。此处不需要求出 f 或在任一高阶多项式表上反卷积。由
\(\|f\|^2-\|u\|^2\le(32/9)d\)，式 (2) 给
\[
 \sum_{e\in S} E|\nabla_e u|^2
 \le \tfrac{16\sqrt2}{9} B_\beta M^{3/4}\|u\|\sqrt d .              \tag{5}
\]

单方向联合锥给
\(2|\sin(p_i/2)|\le(1-\lambda)/\sqrt\lambda\)，其中 \(\lambda\) 是 P 的谱值。于是 \(|p_i|\le\pi t/\sqrt3<2t\)。在动量圆周取三角函数
\[
 L_a(p)=(1-|p|/a)_+,\qquad K(p)=2L_{2a}(p)-L_a(p),\qquad a=2t .
\]
K 在 \(|p|\le a\) 等于一。\(L_a\) 的 Fourier 系数为
\(a\,\mathrm{sinc}^2(ja/2)/(2\pi)\)，均非负且总和为一。K 本身非负，系数绝对值至多其平均 \(3a/(2\pi)<t\)，绝对和至多 3。令 \(c_x\) 为三个 K 的乘积的 Fourier 系数。则
\[
 u=\sum_{x\in\mathbb Z^3} c_x U_x u,\qquad
 \sum_x|c_x|\le27,\quad \sup_x|c_x|\le t^3.                         \tag{6}
\]
在任何一根固定边处，这个级数也按均方梯度收敛，因 (5) 的单边上端对平移一致。梯度的闭性也可直接对该边及其外部按 Fubini 使用，条件密度与 Haar 有一致上下比较。

记 \(a_e=E|\nabla_e u|^2\)。平移交织及加权 Cauchy 给
\(a_e\le27\sum_x |c_x|a_{e+x}\)，符号方向由 K 的偶性消去。对每个 \(s>0\)，集合 \(\{|c_x|>s\}\) 大小记为 \(N(s)\)，均有限。用 (5) 分层积分，且
\[
 \int_0^{t^3} N(s)^{3/4}\,ds
 \le t^{3/4}\left(\int_0^{t^3}N(s)\,ds\right)^{3/4}
 \le t^{3/4}27^{3/4}.
\]
因 \(\|u\|\le\sqrt{2d/t}\)，得到
\[
 \boxed{\qquad \sup_e E|\nabla_e u|^2\le A_\beta\,t^{1/4}d .\qquad}   \tag{7}
\]
这里同时用了三个空间动量。若只限制两维，按这套证明会损失严格正的 \(t^{1/4}\) 因子。

## 4　条件方差和全部能量

给定中央片其余链接，F 条件密度是有限作用条件律的混合。每条边碰六面，总振幅至多 \(12\beta k\)，因而密度最大最小之比至多 \(e^{12\beta k}\)，混合保留这个比。乘积 Haar 的 Poincaré 常数为 \(1/3\)，由单位三球首个正本征值 3 及张量化可得。以 Haar 均值作试常数，比较最大、最小密度，得
\[
 D_F^0(u)\le \tfrac13 e^{12\beta k}\sum_{e\in F} E|\nabla_e u|^2 .
\]
若给定全部双侧且边互不共面，原条件律是乘积。每个三球上 \(e^{H\cdot x}\) 倾斜的 Poincaré 常数至多 1，一致于 H。确实取纵坐标 z，密度
\(w\propto\sqrt{1-z^2}\exp(|H|z)=\exp(-V)\)，
\(V''=(1+z^2)/(1-z^2)^2\)。对角均值 F 先中心化，令 \(G=w^{-1}\int_{-1}^z Fw\)。展开 \(F=G'-V'G\)，分部积分得
\[
 \int F^2 w=\int (G'^2+V''G^2)w=-\int F'G w
 \quad\Longrightarrow\quad
 \int F^2 w\le\int (1-z^2)F'^2 w .
\]
光滑函数的 G 在端点按距离消失。余下 \(S^2\) 角向 Poincaré 常数为 \(1/2\)，球面梯度角项还有 \(1/(1-z^2)\) 权。两项合并再张量化即可。故在 (7) 的单壳上两种情形统一为
\(D_F(u)\le Q_F A_\beta t^{1/4}d\)。

一般 u 按 \(s=1-P\) 切成 \(s>1/4\)、\(t/2<s\le t,\ t=2^{-j},\ j\ge2\) 和 \(s=0\)。高段的范数至多 \(4\sqrt{\eta d}\)。各壳时间损失为 \(d_t\)，有 \(\sum d_t\le d,\ \sum t d_t\le 2\eta d\)。条件方差开根是半范数，用三角而非假设各壳的条件方差正交。按 t 是否大于 \(\eta\) 分开应用 Cauchy，
\[
 \sum_t t^{1/8}\sqrt{d_t/d}\le
 \left((1-2^{-1/4})^{-1/2}
       +\sqrt{2/(1-2^{-3/4})}\right)\eta^{1/8}<5\eta^{1/8}.
\]
高段与各壳相加即 (1)。

## 5　同源晚阶、必须增长的范围与反查

取 \(v=\operatorname{sgn}(P_{xz}-P_{yz})\)，两面同起点。令 \(C_j=(v,P^jv),\ \rho_n=C_{2n+1}/C_{2n}\)，
\(r_n=(P-\rho_n)P^n v\)。只需五个真实同源矩。取
\[
 R_j=C_{2n+j+2}-2\rho_n C_{2n+j+1}+\rho_n^2 C_{2n+j},
 \quad j=0,1,2 .
\]
则 \(d_n=R_0-R_1,\ \eta_n=(R_0-2R_1+R_2)/d_n\)。若该源的正能谱底为零，\(\eta_n\to0\)。更强地，固定列数 L，所有最早格步至少 n 的任意稀疏表的全部非零线性组合，\(\eta\) 一致趋零。理由是对 \((1-\lambda)d\nu_v\) 而言，\(\eta\) 恰好是一减去 \(\lambda\) 的 Rayleigh 商。用[连续表比较式 (7)](seed20-proof.md)把最小商降到连续 L 列。每个 \((b,1)\) 均有无限支撑，故该段上 \(1,\ldots,\lambda^{L-1}\) 的 Gram 严格正定。最早 n 次幂加权后，任意 \(a<b\) 下的 \([0,a]\) 份额统一为 \(O_{a,b,L}((a/b)^{2n})\)。先 n 趋无穷，再 \(a\uparrow1\)。对仅用 \(r_n\) 的结论，只需连续两列的直接论证。

因此在无隙分支上，任意固定 k、任意移动 F 的 \(D_F^0/d,D_F^-/d,D_F^\pm/d\) 全部趋零。固定有限个此类损失之和也趋零。对任何固定 \(\alpha>0\)，若要求 \(D_F\ge\alpha d\)，在 \(\eta\le\alpha/64\) 时必须有
\[
 Q_F\ge\frac{\alpha}{100 A_\beta}\,\eta^{-1/4}.                     \tag{8}
\]
第一种 Q 给 \(k\ge(1/(48\beta)-o(1))\log(1/\eta)\) 的必要尺度，若装在边长 W 的立方盒中，则 \(W=\Omega_\beta((\log(1/\eta))^{1/3})\)。互不共面的双侧全热浴给 \(k\ge\alpha\eta^{-1/4}/(100A_\beta)\)。任意 k 个单边全热浴的**各自**损失之和也有同阶要求，直接把单边 (1) 的平方相加即可。位置不固定且可由该态和系数选定，但选集不能先观察整份随机样本。保律的局部更新若固定块外并在相应条件律上平稳，则其半差平方至多 \(2D_F\)，由扣除条件均值后用平方三角得到。

**边界。** 已有正格点质量时，一般不能据本文把 \(\eta_n\) 送到零。也未证明整个谱有隙或无隙。固定物理时间步、裸源和指定连续真空的匹配须另证。只要格上五矩给出 \(\eta\)，(1) 就是单行上端，不需要先决定所处分支。

**反向对照。** 两条空间自旋各自作独立平稳二态时间链，转移 \((1+\lambda xy)/2\)，取 \(u=X_1 X_2,\ F=\{1\}\)。只读 F 时投影为零，但 \(D_F^0=1,\ D_F^-=1-\lambda^2=d\)，并且 \(\eta=1-\lambda^2\to0\)。它有正可逆转移及给定中央片后的独立双臂，缺少本证明的 Wilson 乘积球面结构及三维联合锥。它同时排除用盒内投影上端直接代替外部全知的热浴上端。

## 6　复算

从项目根运行，Python 标准库即可，不写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed22-explore.py

程序核对单球指数倾斜积分的 64 阶形式系数、乘积球面 Bochner 的非平凡混合项、两臂后验恒等式、动量窗与分层常数、五矩行和二态反向对照。均为有限算术核验，未作 Wilson 抽样，也未形式化无限格的条件微分及谱论。

