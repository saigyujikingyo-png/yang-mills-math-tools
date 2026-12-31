# 局部线性化与两侧求逆

本节在 [Wider](Wider.md) 和 [Combine](Combine.md) 上进一步放宽小胞截断。仍是原场的基本表示，\(h=\lfloor\beta\rfloor\)。这里令
\[
 n=\text{不超过 }(c_0\beta/\log\beta)^{1/5}\text{ 的最大奇数},
 \qquad L=\lfloor n/32\rfloor ,
\]
\(c_0>0\) 为充分小的固定数。则 [Combine B1](Combine.md) 以此 \(n\) 原样成立。于是
\[
 \begin{split}
 1\ll\tau=o((\beta/\log\beta)^{1/5})&\quad\Longrightarrow\quad
          E\Re H_{b,b}=\exp[-(6g+o(1))\tau],\\
 1\ll\tau=o((\beta/\log\beta)^{1/10})&\quad\Longrightarrow\quad
          E\Re H_{b,b}=e^{-6g\tau}(1+O(\tau^2/n)).
 \end{split}                                                       \tag{E1}
\]
第二个范围也适用主稿 [Window W1–4](../physical-tube288/Window.md) 的临界曲线，管外记录换成距离 \(10n\) 以上的例子。另给出完全不作双轴外推的独立剖分范围 \(\tau=o((\beta/\log\beta)^{1/20})\)。

## 1　把条件四阶矩留在盒内

考虑 [Rows R2](../physical-tube288/Rows.md) 的单个截面，半宽在所用的固定倍数 \(n\) 以内，含扩大一层的锚键和两张树规横片。仍用 [D2](Wider.md)，\(G\) 扩张为 \(G\otimes I_3\)，\(X=A-u\)，\(u=E_o A\)。取
\[
             t=K\sqrt{n\log\beta/\beta}.
\]
先取足够大的固定 \(K\)，后选 \(c_0\) 使 \(n^2t\le K\sqrt{c_0}\) 充分小。由单位宽窄条尾界和 \(O(n^3)\) 个候选，原律下任一所用键弦距大于 \(t\) 的概率至多 \(\beta^{-100}\)。因此除概率 \(\beta^{-50}\) 的记录外，在给记录后所有这些键的弦距都 \(\le t\) 的条件概率至少 \(1-\beta^{-50}\)。称这样的记录为可用。已给的键也在检查之内。以下本节与 §2 只对一份可用记录积分。全部截断对数、局部余项及其一阶导数在紧群上有统一上端。

设 \(m=\max_{z,i}\|X_z^i\|_{L^4(o)}\)。由于 \(|u_z|\le Ct\)，将 \(R_x\) 的活动键设成 \(\exp u_z\) 所得的常数记为 \(R_x(u)\)。在弦距好集上，
\[
 |R_x-R_x(u)|\le Ct\sum_{|z-x|_1\le1}|X_z| .
\]
理由为 \(R_x\) 在全一处一阶导数为零，邻域内真对数是光滑坐标。故 \(\|R_x^\circ\|_{4,o}\le Ct m+C\beta^{-12}\)。在 D2 用取得最大值的 \(X_z^i\) 的立方作试验函数，无需再对记录作平均，
\[
 m^4\le (C/\beta)m^2+Cn^2(t m+\beta^{-12})m^3
 \quad\Longrightarrow\quad m\le C/\sqrt\beta .                    \tag{E2}
\]
吸收只用 \(Cn^2t<1/2\)。每个截面都单独判定，未对全部长边要求同一份可用记录。

## 2　协方差方程只把二次余项配对

记 \(B\) 为局部函数 \(a\mapsto R((\exp a_z)_z)\) 在 \(a=u\) 的微分，横键及边界键固定。\(B\) 的每行每列只有有界个非零项，逐项 \(O(t)\)。置
\[
        \eta=R^\circ-BX,\qquad
        C_X=E_o[XX^\top],\qquad H=G E_o[\eta X^\top] .
\]
下文对块矩阵使用逐项上确界 \(|\cdot|_{\max}\) 和绝对行和最大值 \(\|\cdot\|_{\infty\to\infty}\)。由 E2 和局部 Taylor 展开，
\[
 \|\eta_x\|_{2,o}\le C/\beta,\qquad
 |E_o\partial_y\eta_x|\le C\beta^{-1/2}\mathbf1_{|x-y|_1\le1}.      \tag{E3}
\]
第一式先减去 \(R_x(u)\) 再减去线性项，余项由局部 \(|X|^2\) 控制，中心化至多倍增二范。第二式用链式法则，真对数区中导数为 \((dR(A)-dR(u))\partial_y A_y\) 的对应块。截断外的例外概率 \(\le\beta^{-50}\)，其各项均有界。\(E_o\) 中的常数对活动键不求导。

写 \(D_{ij}=E_o\partial_i A_j\)，\(J_{ij}=E_o\partial_j\eta_i\)，索引含颜色。将 D2 用于 \(X\) 后再用于 \(\eta\)，精确得
\[
 \begin{split}
 C_X&=\beta^{-1}G D+G B C_X+H,\\
 H&=\beta^{-1}G J G+G E_o[\eta\eta^\top]G+H B^\top G .
 \end{split}                                                       \tag{E4}
\]
\(D\) 只在同一站点有项，\(|D-I|_{\max}\le Ct\)。右乘 \(B^\top G\) 对逐项范数的系数与左乘 \(GB\) 相同，均至多 \(Cn^2t<1/2\)。格林核行二范平方 \(O(n)\)，行一范 \(O(n^2)\)。故对最近邻稀疏的 \(J,B\) 有 \(|G J G|_{\max}\le Cn|J|_{\max}\)，\(B\) 同理。先解第二式，后从第一式减去 \(G/\beta\)，有
\[
 \begin{split}
 |H|_{\max}&\le C(n\beta^{-3/2}+n^4\beta^{-2}),\\
 |C_X-G/\beta|_{\max}
     &\le C\{(1+n)t/\beta+n\beta^{-3/2}+n^4\beta^{-2}\}
       \le C/(n\beta).
 \end{split}                                                       \tag{E5}
\]
第一式中的 \(G B C_X\) 要先拆成 \(G B G/\beta+G B(C_X-G/\beta)\)。无需把 \(C_X\) 每项只按 \(1/\beta\) 处理。二次余项通过第二行 E4 互配，避免只用 \(E_o[\eta X^\top]\) 的三阶矩。

对固定表示的单点或双点矩阵 \(f(A)\)，在 **\(u\)** 处展至二次。零阶为 \(f(u)\)，一次项平均为零，三次余项 \(O(\beta^{-3/2})\) 由 E2 给出。二阶导数从 \(u\) 换到零只付 \(O(t/\beta)\)。例外概率同样可吸收。代入 E5，即 [R4–5](../physical-tube288/Rows.md) 的二阶生成元。将生成元加法改为左乘其指数另付 \(O(t/\beta+\beta^{-2})\)。故可用记录上逐步误差至多 \(C_j/(n\beta)\)。不可用记录上界二足够，平均后仍有
\[
 \|\text{单步 R4 或 R5 误差}\|_{L^1({\rm op})}\le C_j/(n\beta).     \tag{E6}
\]

## 3　电流路的平均长度是线性的

为使 [D8–9](Wider.md) 在新截断上仍付 \(O(1/n)\)，需将 D7 的 \(E_\gamma\ell\le Cn^{3/2}\) 改为 \(Cn\)。在边长 \(m\asymp n\) 的三维开盒，点源或点到面问题的电流均为 \(\nabla\Lambda^+\nu\)，其中 \(\|\nu\|_1\le2\)。对一维开链热核 \(K_s\) 有
\[
 \sup_y\sum_{x=0}^{m-2}|K_s(x+1,y)-K_s(x,y)|
 \le \begin{cases}C(1+s)^{-1/2},&s\le m^2,\\
          C m^{-1}e^{-cs/m^2},&s\ge m^2 .\end{cases}               \tag{E7}
\]
短时用 [T1](../physical-tube288/Transport.md) 的偶反射像和。两列镜像的差分绝对值之和各至多全直线的总变差。全直线热核 \(p_s\) 在非负半轴单调，因 \(d_k=p_s(k)-p_s(k+1)\) 于 \(k\ge0\) 解半轴热方程，首行为 \(d'_0=-3d_0+d_1\)，其余为普通二阶差分，初值非负。生成元加三倍恒等后逐项非负且有界，故指数保正。于是总变差为 \(2p_s(0)\le C(1+s)^{-1/2}\)。长时用余弦展开，第 \(k\) 项沿 \(x\) 差分总和至多 \(C(k/m)e^{-csk^2/m^2}\)，求和即 E7。

三维热核相乘，沿每轴差分时其余两轴求和为一。对时间积分，常数投影梯度为零，得
\[
             E_\gamma\ell=\sum_e p_e=\|\nabla\Lambda^+\nu\|_1
                            \le C n.                               \tag{E8}
\]
D7 的逐路电势差上端仍成立，故 D8–9 的总费用变为 \(C n^{3/2}/\sqrt\beta\le C/n\)。[Wider §3](Wider.md) 其余各处只用固定热时间下 E6 的累计 \(O(1/n)\)、\(\sqrt{R/\beta}\log^2(2R)=O(1/\sqrt n)\)、\(h/R^2=O(1/n)\) 于 \(R\asymp h^{2/3}\)。都成立。这样得新 \(n\) 的 U5 和 \(F(2h,2h)\ge-C/n\)。

## 4　长边的上端只查下片

这里使用的好步与 §1 的可用记录有别。沿 [Combine §1–2](Combine.md) 查下片树规键对应的单位宽横矩形。把见证阈值改为 \(t\)，则 LQ3 的附加项至多 \(Cnt\le C/n\)。指定不同的 \(k\) 步时，Twist S5 的每只见证费用至少 \(c\beta t^2/n=cK^2\log\beta\)。每步候选数 \(O(n^3)\)。一开始选 \(K\) 充分大，就有
\[
 \Pr(\text{指定 }k\text{ 步全坏})\le\beta^{-50k}.
\]
继续按 Combine 的乘积展开，有 \(E e^{uB/\beta}\le e^{C_u m\beta^{-51}}\) 于固定 \(u\ge0\)，\(m\) 为活动步数。四边 Hölder 和同一有限圆的双轴凸性即给 B1、E1。

对临界窗口，\(\ell_e\asymp\beta\tau\)。若某边坏步多于 \(m/n\)，对指定步计数及并集给
\[
 \Pr(B>m/n)\le \exp[-c(m/n)\log\beta].
\]
好边上所有固定阶及高频只把 W5 的可用步数减去 \(m/n\)。单环相对超额于是 \(O(\tau/n)\)，坏环概率即使乘 \(e^{C\tau}\) 也可吸收。主稿 W6–8 及 W10–12 照旧，\(N=e^{O(\tau)}\) 时好集补的代价仍趋零。在检测下侧 \(I\to\infty\) 不对全表取并集，逐环平均足够。

## 5　不作双轴外推

可独立保留 U1 的 \(O((r+s)/n+(rs)^2/n)\) 界于 \(r+s\le n\)，使用本节的新 \(n\)。对 §4 的好边，只需预先保留中间的细格端点留白，活动步数还原为 \(\ell_e-O((\ell_e/\beta)n)\)。除以每步确定因子 \(z\) 后，好步的表示矩阵范数至多 \(\exp(C_j/(n\beta))\)，坏步至多 \(\exp(C_j/\beta)\)。故整环每个归一前缀算子范在好边上至多 \(e^{C_j(r+s)/n}\)，换序时其余因子取酉中心。用 E6 对望远镜的逐步差取平均，得 U4 的 \(C_j(r+s)/n\)。例外概率按 §4 足以吸收整环的 \(e^{C_j(r+s)}\)。U5 来自 §3，共边消去给 U6–7。方形相对等价因此独立地覆盖 \(\tau=o(n^{1/4})\)。
