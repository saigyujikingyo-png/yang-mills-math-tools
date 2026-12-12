# 从整张伴随角表得到径向势

用 [BALL](BALL.md) 的群和尺度。固定方向 \(i\)，\(m=L_i\)，\(M=V/m\)，\(V=\prod L_i\)。用 [第 76 轮 SHAPE](../small-coulomb76/SHAPE.md) 的原格单标量势 \(\Phi_i\)，角以 \(2\pi\) 为周期。令
\[
 \begin{split}
 \mathcal U_i(g)&=\sum_{a\ne b'}\Phi_i(x_a-x_{b'}),\qquad
       U_i(t)=Q\Phi_i(t),\qquad l_i=\sqrt V b/m,\\
 S_i(q)&=l_i\int_0^{2\pi}\sqrt{2(U_i(t)-q)_+}\,dt,\qquad
 T_i(q)=l_i\int_{U_i>q}\frac{dt}{\sqrt{2(U_i(t)-q)}} .
 \end{split}                                                       \tag{B9}
\]
这里 \(x\) 可取 \(g\) 或其任一中心平移的角。\(l_i\,dt\) 是沿 \(\exp(tJ)\) 的全表弧元。下文 \(P\) 是逐处可变的 \(L=\max_j L_j\) 的固定多项式上界。第一个结论是
\[
           \boxed{\ \mathcal U_i(g)\ge U_i(s(g)).\ }               \tag{B10}
\]
在 \(g=z\exp(tJ),\ 0\le t\le\pi\) 上取等。第二个结论是 (B13)，它在真实场的频率下端中保留 (B10) 的主项。

## 1　单角支撑多项式

定义 \(f(x)=\Phi_i(\sqrt x)/x\)，\(0<x\le4\pi^2\)。对 \(0<t\le\pi\) 有
\[
 \begin{split}
 f'(t^2)&\le0,\\
 \Phi_i(v)&\ge L_t(v):=
           v^2\{ f(t^2)+(v^2-t^2)f'(t^2)\},
                \qquad 0\le v\le2\pi,\\
 L_t(v)&\le P v^2/t .
 \end{split}                                                       \tag{B11}
\]
证明切线下端时，须涵盖跨度超过 \(\pi\) 的真实提升。按 [第 78 轮 CONVEX (C9)](../small-coulomb78/CONVEX.md)，逐通道、逐辅助时间角只需处理
\[
     \frac{\log(1+A\sin^2(\sqrt x/2))}{x}
       =g(x)H_A(y(x)),\qquad y(x)=\sin^2(\sqrt x/2),\quad
      g(x)=y(x)/x,\quad
      H_A(u)=\int_0^A\frac{ds}{1+su}.
\]
此处 \(A=2/(\cosh r-1)>0\)，只在零测参数上发散。\(H_A\) 非负、递减、凸。

先证 \(g\) 在整个 \([0,4\pi^2]\) 上非负、递减、凸，零点取连续值。对奇数 \(k=2n+1\) 有
\[
 \frac{\sin(kv)}{k\sin v}
     =\prod_{j=1}^n\left(1-\frac{\sin^2 v}{\sin^2(j\pi/k)}\right).
\]
左边由二项式展开是 \(\sin^2 v\) 的至多 \(n\) 次多项式，在零点取一，有所列 \(n\) 个相异零点。代入 \(\sin v=\sqrt x/(2k)\)，两端平方除以四。右边在每个 \([0,4\pi^2-\varepsilon]\) 上对足够大的 \(k\) 为若干非负递减仿射因子的乘积乘常数，故递减且凸。左边逐点趋于 \(g\)。取极限并用端点连续性即可。

在 \([0,\pi^2]\) 上，\(y\) 递增且凹，因 \(y'(x)=\sin(\sqrt x)/(4\sqrt x)\) 递减。于是 \(H_A(y(x))\) 非负递减且凸。与 \(g\) 的乘积仍非负递减且凸。若 \(x\ge\pi^2\)，该乘积至少为 \(g(x)H_A(1)\)，所以在 \(\pi^2\) 处的切线依旧是下端，因为 \(y'(\pi^2)=0\)。其余较早的切线在 \([\pi^2,4\pi^2]\) 上均不超过这条切线。对每个固定 \(t>0,\ t\le\pi\)，在 \(x=t^2\) 处导数可积并可交换到积分内，因邻域内 \(y\) 有正下端，对数本身仅有可积的对数奇性。求和积分得前两式。由
\[
 f(t^2)-t^2 f'(t^2)=2\Phi_i(t)/t^2-\Phi_i'(t)/(2t)\le P/t
\]
得末式，这里用了 \(\Phi_i\) 的单调性和 Lipschitz 界。

若 \(0<t=s(g)<\pi\)，取最近中心，用 (B8) 得
\(\sum L_t(v_{ab'})\ge Q\Phi_i(t)\)。若 \(s(g)=\pi\)，可直接用
\[
       L_{\rm ext}(v)=\Phi_i(\pi)\sin^2(v/2)\le\Phi_i(v),\qquad
      \sum_{a\ne b'}\sin^2((x_a-x_{b'})/2)
                   =\frac{N^2-|\operatorname{Tr}g|^2}{2}\ge Q .    \tag{B12}
\]
第一式是 \(\log(1+Au)\) 的弦下端，末式用 (B5)。\(s=0\) 显然，故 (B10) 得证。

## 2　删去小角后的下端

令 \(h=\beta^{-1/2},\ 4\le L_i\le L=h^{-o(1)}\)，取
\[
  \delta=h^{99/100},\qquad \sigma=h^{49/50},\qquad
        v_*=h^{12/25},\qquad r_0=h^{7/15}.
\]
对 [第 79 轮 OUTER (A18)](../small-coulomb79/OUTER.md) 的场 \(X\) 和方向 \(i\)，令 \(g=g_0(X)\) 为一根固定基圈。记 \(D_X=C_X^*C_X\) 为原面弦微分的平方，\(f_\sigma\) 为 [CURVATURE (C3)](../small-coulomb77/CURVATURE.md) 的频率正则化，与本页的 \(f\) 区分。\(F_0=\dim G\sum_p\omega(\ell_p)\) 为无扭转零点能。若 \(t=s(g)\ge r_0/2\)，则
\[
 \boxed{\quad
   \tfrac12\operatorname{Tr}\omega(f_\sigma(D_X))
       \ge F_0+U_i(t)-P\{h^{73/100}+h^{24/25}/t\}.
 \quad}                                                            \tag{B13}
\]

为此对每个有序异指标用 (B11) 或 (B12) 的下端 \(L\)，记 \(d=\operatorname{dist}(v,2\pi\mathbb Z)\)。两种下端均有 \(L\le P d^2/t\)。球内由 (B3) 有 \(v\le\sqrt2\pi\)，所以 \(v\le C d\)，球外直接用正弦平方。对 \(d<v_*\) 的项完全丢弃，亏损至多 \(P v_*^2/t\)。对其余项在 [OUTER (A22)](../small-coulomb79/OUTER.md) 同一轴保留整张子表，正、负根均计重数。每项另有 \(P\sigma/d\) 的费用。若 \(d\ge t/P_1\)，费用至多 \(P P_1\sigma/t\)。选固定充分大的多项式 \(P_1\)，使 \(v_*\le d<t/P_1\) 时 \(L\le\Phi_i(v)/2\)，这由 \(\Phi_i(v)\ge c d/m\) 可行。此段另有 \(P\sigma/d\le\Phi_i(v)/2\)，因为 \(\sigma/v_*^2=h^{1/50}\)。故全部子表计价后仍有 (B13)。该证明只用主轴伴随角，未假设三条绕圈可同时对角化。

## 3　作用的能量依赖

由 [CONVEX (C8)、(C15)–(C16)](../small-coulomb78/CONVEX.md) 换为 \(X=t(2\pi-t),\ A=\pi^2,\ F_i(X)=QG_i(X)\)，得
\[
 \begin{gathered}
  1/P\le F_i'\le P,\qquad 1/P\le F_i''\le P,\\
  S_i(q)=S_i(0)-\int_0^q T_i(y)\,dy\ge S_i(0)-qT_i(0),\\
  S_i(q)=S_i(0)-qT_i(0)+O(P q^2)
                  \qquad(0\le q\le U_i(\pi)/2).
 \end{gathered}                                                     \tag{B14}
\]
补充二阶上端的理由。原格有限和在 \(t\in[0,\pi]\) 处可把全零项写成 \(2\operatorname{arsinh}(\sin(t/(2m)))\)，其余项在该段的 Laplace 本征值均至少 \(c/L^2\)，故角的前四阶导数有 \(P\) 上端。近 \(\pi\) 时整个和关于 \(\pi\) 偶对称。令 \(d=\pi-t\)，则
\(F_i''=(d\,\partial_d^2 U_i-\partial_d U_i)/(4d^3)\)。分子是 \(\int_0^d v\,\partial_v^3 U_i(\pi-v)\,dv\)，按 \(v\mapsto U_i(\pi-v)\) 求导，故为 \(O(Pd^3)\)。远离 \(\pi\) 时直接换元。于是 (C15) 中的割线斜率随 \(a=F_i^{-1}(q)\) 变化至多 \(P\,|\Delta a|\)，倒平方根亦然。故 \(T_i(q)=T_i(0)+O(Pq)\)，积分即得末式。

记 \({\cal I}_\chi=\{i:\chi_i\ne1\}\)，\(\chi\) 是非平凡中心特征。在该集合中取一条最长轴 \(i_*\)，星号下标表示此轴。由 [第 76 轮 ORDER (O5)](../small-coulomb76/ORDER.md)，若 \(L_i\ge L_j\)，则 \(U_i\le(L_j/L_i)U_j\)，故
\[
       S_i(q)\le(L_j/L_i)^{3/2} S_j(q)\quad (q\ge0).
                                                                    \tag{B15}
\]
因此所有能量下都可用相同的 \(i_*\)。特别地 \(1/P\le S_*(0),T_*(0),U_*(\pi)\le P\)，周期若严格不同，零能的作用差至少为 \(1/P\)。
