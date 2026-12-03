# 硬修改归一、指定位置的软边指数矩和小幅增强

对照主控 [BUDGET](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/collective-cut/BUDGET.md)、[电表示导数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/scalar/shear_collective_cut.md)及[空切口的时间键积分](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/scalar/shear_cut_stability.md)。下文的两个加强是研究推导。第 1–3 节仅需固定数量硬修改的树比较、联合尾和原光滑词输入。第 4–5 节另用固定数量改面的连续稳定性。压力极限和十月构造没有在本轮重证。

## 1　无源分母必须保留到最后

固定物理周期、普通四维各向同性 SU(2) Wilson、同一空键心反射切口。取 [SOURCE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/star-deletion/SOURCE.md) 中与切口有正物理距离的固定光滑词 F。记原配对 \(C=C_a=O(1)\)，假设 \(\|F\|_\infty^2\le C_F a^{-A}\)，\(A\ge0\)。这里的幂取在平方上。原反射半范数满足 \(\|F-\tau_uF\|_{\rm OS}=O(a|u|)\)。先在固定周期按指定提取细化，\(\beta\to\infty,\ \beta=O(1+|\log a|)\)。下文的选择都先于实际构型。

原电表示律 \(\nu_F\) 取总质量 C，恒等词的 \(\nu_1\) 取总质量 1。令
\[
 r_l(b)=I_{l+1}(b)/I_1(b),\quad U_l=\partial_{\log\beta}\log r_l(\beta),
 \quad R_e(\lambda)=r_{l_e}(\lambda\beta)/r_{l_e}(\beta).
\]
记 \(H=\{e:0\le\lambda_e\le1/2\}\)，\(P=\prod_{e\in H}R_e(\lambda_e)\)，\(b=\nu_1[P]\)。假定 \(\sum(1-\lambda_e)_+\le W\)，故 \(|H|\le2W\)。零耦合取极限。由原时间键积分，硬模式的最大树因子 \(b_*\) 与剩余非负权 \(W_H\) 给出
\[
 b=b_*E W_H,\quad
 \nu_F[P]=b_*E[\theta F F W_H],\quad
 b_*\asymp_W b,\qquad b\ge c_W(1+\beta)^{-3|H|/2}.
\]
最后两条用的是 \(E W_H\) 的双向界，不能把 \(b_*\) 和 b 当成同一数。恒等词已含电卷积的 Haar 归一。原路径乘子是
\[
 \frac{j(\beta)}{j(\lambda\beta)}\exp[(1-\lambda)\beta(1-P_e^{\rm face})],
 \qquad j(t)=2e^{-t}I_1(t)/t .
\]
即便与硬边共端点，增强到 \(2\beta\) 的一个软面也可在路径积分取绝对值后以 \(2^{3/2}\) 为上界去掉。理由是 \(t^{3/2}j(t)\) 单调不减，直接在 Haar 积分令 \(y=t(1-P^{\rm face})\) 即见。取绝对值以前的带源乘积可以变号。

若所有其余面仅减弱，写其标签乘子乘积为 G。路径上每个至少 \(\lambda^{3/2}\)，且 \(-\log\lambda\le 2(1-\lambda)\) 对 \(\lambda\ge1/2\) 成立。标签上每个至多 1。故
\[
 e^{-3W}b\le\nu_1[PG]\le b .
\]
两端用了不同表示。先在标签上平均稀疏化的乘子，再除共同分母。逐个随机作用先归一化通常改变答案。

## 2　多副本权重与 (B) 的复核

将同一硬模式和指定 \(e\notin H\) 同步平移。在边长 \(\lfloor a^{-1/3}\rfloor\) 的小立方内有 \(m\asymp a^{-1}\) 个平移。把积分盒、所用边点及所需缓冲记为集合 D。其点数只依赖 W，即使不同盒相距很大。两个平移若冲突，其差属于 \(D-D\)。故可用只依赖 W 的颜色数使同色模式互不接触。每一颜色内任意非空子集 J 满足
\[
 X_u=P_uR_{e+u}(2),\qquad
 \nu_F\left[\prod_{u\in J}X_u\right]
 \le \|F\|_\infty^2\,(c_W b)^{|J|}.                                  \tag{1}
\]
因为先在原路径上支付增强面，再对分离的内时间键积分，得到
\(\|F\|_\infty^2(2^{3/2} b_*)^{|J|} E\prod W_{H,u}\) 的上界。联合尾式 (4) 给最后一个期望 \(\le C_W^{|J|}\)。对每个模式各保留一次 b。源只付一次上确界。这里没有硬模式独立的假设，单模式内部不需要染色。

若 C 非零，在每色大小 n 的集合中展开 \(\prod(1+sX)\)。常数项为 C，各次项由 (1) 控制。对 \(\nu_F/C\) 用 Jensen，再乘回 C，得该色
\[
 \sum_u\nu_F[\log(1+sX_u)]\le
 C\log(\|F\|_\infty^2/C)+Cn\log(1+s c_W b).
\]
这一步用 \(C\le\|F\|_\infty^2\)。合并全部颜色后
\[
 \overline{\nu_F[\log(1+sX_u)]}\le
 O_{F,W}((1+|\log a|)/m+s b).                                      \tag{2}
\]
\(C|\log C|\) 在这里有界。C 为零时直接得到零，不需要正的统一源范数。

主稿式 (2) 的系数也可逐项核查。相邻比 \(r=I_{n+1}/I_n\)，\(d=\partial_{\log\beta}\log r,\ p=2n+1\)，\(B^2=(p+d)^2+4\beta^2\) 满足 \(0<d<1,\ \dot d=p+d-Bd\)。在 \(B-3-p/d=0\) 必有 \(\dot d=-2d\)，该差的导数严格小于 \(3-p/d<0\)，故不能从负值首次触零。另一方面 \(a_\nu=\beta I_\nu'/I_\nu\) 随 \(\log\beta\) 的导数为正级数幂次的方差。于是 \(\dot U=l(l+2)-(a_{l+1}+a_1)U\) 的平衡值递减，U 不低于该值。合并得 \(-2U\le\dot U\le0\)。这些恒等式使用 [NIST 的递推式](https://dlmf.nist.gov/10.29)和[正级数](https://dlmf.nist.gov/10.25)。特别 \(R_e(2)\ge e^{3U_e/8}\)。负的积分上限要同时反转积分与比较方向。

## 3　更强的指定位置指数矩

令 \(\gamma=3/8,\ s=a^{1/3},\ T=(A+1)|\log a|/\gamma\)，取
\[
 \boxed{\quad\theta_*=\frac1{8(A+1)},\qquad
 \sup_{H,e\notin H} b^{-1}\nu_F[P\exp(\theta_* U_e)]=O_{F,W}(1).\quad} \tag{3}
\]
同式适用于恒等词。证明如下。由 \(0\le P_u\le1\) 和对数凹性，
\[
 \log(1+sX_u)\ge P_u\log(1+s e^{\gamma U_{e+u}})
 \ge (s/2)P_u e^{\theta_*\min(U_{e+u},T)} .
\]
最后一步因为 \(s e^{\theta_*T}=1\)。代入 (2)，除以 s 后误差为 \(O(a^{2/3}(1+|\log a|))=o(b)\)。截断的正插入不超过 \(a^{-1/3}\) 倍原反射型。用平移作用在 F 上，把平均送回指定位置，误差至多
\(2\sqrt C\,a^{-1/3}\sup_u\|F-\tau_uF\|_{\rm OS}=O(a^{1/3})=o(b)\)。
截断以上的尾部用 (1) 单项在指定位置估计，
\[
 \nu_F[P e^{\theta_* U_e}{\bf1}_{U_e>T}]
 \le e^{-(\gamma-\theta_*)T}\|F\|_\infty^2 c_W b=O(a^{2/3} b).
\]
这证明 (3)。由 \(u^q\le q!\,\theta_*^{-q}e^{\theta_*u}\)，每个固定阶的矩都保留 b。取 q=1,2 即得上游 (B)，还去掉了平移平均。

原随机稀疏化的误差因此可以逐位置支付。对 \(0\le d\le\delta\le1/2\) 有
\(dU\le-\log R(1-d)\le (d+6d^2)U\)，故
\[
 -6d^2 U\le R(1-d)-(1-dU)\le d^2U^2/2.
\]
将右侧 d 换成 δ 后乘 \(d/\delta\)，两余项区间相减，得到误差绝对值至多 \(6d\delta(U+U^2)\)。乘积望远镜时 P 原样保留。由 (3) 两种律的误差各为 \(O(\delta b)\)。稀疏化总数大于 K 的贡献至多 \(O(bW/(\delta K))\)，其余对每个固定 K 用空切口稳定性，分母至多 b。先取原细化极限，再令 K 增大，最后令 δ 下降到零。以上复核了上游 (A)，没有使用第 5 节的增强推广。

## 4　从单边矩到任意有限多个软边的混合矩

令 \(\mathcal D(Y)=(\nu_F[PY]-C\nu_1[PY])/b\)。两份正测度除以 b 后总质量一致有界。对任意固定数目的非硬边、每个固定 \(t_i\ge0\)，固定张数稳定性给
\[
 \mathcal D\left(\prod_i R_{e_i}((1+t_i)^{-1})\right)\to0 .           \tag{4}
\]
这里先看不同边，重复边的 Laplace 参数先相加。附加减弱后无源分母至多 b，故无须对稀有事件再除一次。下一步把电卷积换成 \(e^{-t_i U_{e_i}}\)。

为说明一致性，设 \(L=l(l+2),\ S=\sqrt{(l+1)^2+x^2}+\sqrt{1+x^2}\)，\(D=U_l(x)\)。由 [前一轮第 4 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/421317404019c76a8456c02d880d45f31b9d707e/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/DENSE.md) 的标量比较，对 \(S\ge10\) 有
\(L/S\le D\le L/(S-5)\)。简证如下。由 Riccati 方程得 \(\sqrt{\nu^2+x^2}-1\le a_\nu\le\sqrt{\nu^2+x^2}\)。将 \(L/S\) 作下解，将 \(2L/S\) 在 \(S\ge6\) 作上解。在 \(S\le6\) 用 \(D\le l\le 2L/S\)。在 \(S=10\) 接上 \(L/(S-5)\)，因 \(\dot S\le S\le2(S-5)\)，上解的导数不小于其负二倍，而方程右侧至多为其负三倍。若从零起已越过接点，用 \(D(0)=l=L/S(0)\)。l 为零单列。

故在 \(U_l(\beta)\le K\) 上 \(l=O_K(\sqrt\beta)\)。对 λ 落在任意正紧区间，沿 \(\beta\) 至 \(\lambda\beta\) 积分对数导数，有
\[
 \log R(\lambda)=(1-\lambda^{-1})U_l(\beta)
                 +O_K(\beta^{-1}|\log\lambda| U_l(\beta)).           \tag{5}
\]
常数也依赖该紧区间。先截 U 再用 (3) 去尾，(4) 得到所有固定非负参数的 Laplace 比较。只取整数参数，便确定了 \(x_i=\exp(-U_i)\in[0,1]\) 上所有混合多项式。多项式一致逼近给任意固定连续函数的比较，包括 \(V_i=\min(U_i,K)\) 的各个乘积，因为在 \(x_i=0\) 处补 K 后连续。再由 (3) 和 Hölder 放开 K，允许 U 的固定次数乘积。全部结论对边的位置、相邻关系和硬改法一致，不要求这些边相互独立。

## 5　双向改动与导数的条件推论

在同一层允许总减弱量 \(\sum(1-\lambda_e)_+\le W\) 及
\[
 \sum_{\lambda_e>1}\log\lambda_e\le B_+<\theta_* .
\]
保留原硬边 P。其余边乘子乘积为 G。令
\(L_j=\sum_{e\notin H} c_{je}U_e,\ \sum_e|c_{je}|\le1\)，系数事前固定，q 是固定非负整数。则
\[
 \boxed{\qquad \mathcal D(G L_1\cdots L_q)\to0.\qquad}               \tag{6}
\]
q=0 及分母下端给原重新归一的配对差趋零。增强面在标签侧逐项至少 1，所以无源分母仍至少 \(e^{-3W}b\)。q=1、G=1 给指定位置的原电标签对数导数插入与源渐近解耦。若再除以改作用分母，比较的两侧必须使用同一个分母。对增强阈值不主张最优。

证明。写 \(z_e=1-\lambda_e^{-1},\ V_e=\min(U_e,K),\ Z=\sum z_e V_e\)。有
\(\sum|z_e|\le 2W+B_+\)，\(\sum_{e\notin H}|\log\lambda_e|\le2W+B_+\)。在增强侧 \(0\le\log R_e\le(\log\lambda_e)U_e\)，在软减弱侧 \(|\log R_e|\le4|\log\lambda_e|U_e\)。因此对上述两份正测度，选 p>1 使 \(p B_+<\theta_*\)。由凸性，把各 \(\log\lambda_e/B_+\) 的正权补到 1，再用 (3)，得 G 和 \(e^Z\) 的 \(L^p\) 范数一致有界。\(B_+=0\) 直接成立。

由 (5)，\(|\log G-Z|\) 至多为常数乘
\[
 \sum_{e\notin H} |\log\lambda_e|
 \left[ U_e{\bf1}_{U_e>K}+C_K U_e/\beta\right].
\]
对每个有限次幂，由 (3) 得上式的范数先取细化上极限、再放开 K 时趋零。每个 \(L_j\) 及其截断版本也有一致的任意有限阶矩，截断差趋零。以
\(|G-e^Z|\le(G+e^Z)|\log G-Z|\) 及 Hölder 可在 (6) 中将 G 和各 \(L_j\) 同时截断替换。固定 K 后 Z 有界，用多项式一致逼近 \(e^Z\)。展开各固定次单项式时，系数绝对值之和被 \(\ell^1\) 约束控制，不随总面数增长。第 4 节对每个固定次数的统一比较即证 (6)。

**不能推出的结论。** 电标签 U 仍是切口的单步对数导数。以上对固定物理时间成立，不能把它当成对经传播状态的物理能量下界，也不涵盖总增强量任意大的扰动、读到实际场才选的改法或多个相隔切口的乘积。若只知未乘 P 的二矩，取质量 \(b=2^{-n}\) 的事件 P，在该事件取 U=n、其余取零。\(E(3/2)^U\le2\)，但 \(E[PU^2]/b=n^2\)。所以保留 b 的联合控制是实质步骤。

[有限群对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/hard.py)在两顶点四条平行边上保留共同时间符号，直接在路径空间与偶表示空间对算 336 次。逐边先消掉共同时间符号的 768 次比较都改变了乘子。48 次随机改动若先除各自配分再平均均读错。此例只检验逻辑。[Bessel 区间](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/bessel.py)用相邻比连分数，从 \(0<R_{320}<1\) 开始向后做整数外包，核对原 1960 组并加 280 组，点值检查不能代替连续范围的证明。
