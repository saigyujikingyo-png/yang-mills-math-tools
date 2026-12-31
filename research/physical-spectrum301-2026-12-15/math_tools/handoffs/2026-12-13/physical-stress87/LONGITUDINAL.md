# 无隙时的质量方差与原张量红外极限

沿用 [LIFT](LIFT.md)、[MASS](MASS.md) 和 [COMPARISON](COMPARISON.md)。下面的结论均对同一十月混合表或任一支撑相逐个成立。

## 1　两种信息均会提高无隙所需方差

置
\[
 \begin{split}
 Q&=\limsup_{t\to\infty}[-tW'(t)/W(t)],\qquad
 V_*=\limsup_{t\to\infty}\mathcal V(t),\qquad
 r_*=\limsup_{t\to\infty} W(t)/C(t),\\
 \eta_*&=\sup\{a\ge0:\int_{(0,1]}s^{-2-a}(d\sigma+d\rho)<\infty\},\\
 R(d)&=\frac{d^2+2d}{d^2+4d+4/3},\qquad d\ge0 .
 \end{split}
\]
\(R\) 严格增加，从 0 到 1，后端用 \(R^{-1}(1)=\infty\)。若无隙，则
\[
 \boxed{\displaystyle
 V_*\ \ge\ V(Q),\qquad
 Q\ \ge\ 6+\max\{2\eta_*,R^{-1}(r_*)\}.}                          \tag{52}
\]
这里 \(V(\infty)=\infty\)。特别，对混合表若所有附加逆矩都有限而 \(\mathcal V\) 在长距有界，则共同正隙成立。若 \(V_*\le V(6)\) 但原应力不满足下文 (54) 的全张量极限，共同正隙也成立。应用这些判据时仍需相应的实际长距输入。

证明如下。对精确幂参数 \(p\ge6\)，写 \(b^0_p=\int_1^\infty B(u)u^{-p}du\)。由 [COMPARISON (47)](COMPARISON.md) 有
\[
 V'(p)=1+2b^0_p+(2p-3-2b^0_p)(b^0_p)'
       \ge 1-\frac{3/4}{p-3/2}\ge5/6 .
\]
若 \(V_*\) 有限，取任意 \(V(p)>V_*\) 的常数 \(p\ge6\)。[COMPARISON (46)](COMPARISON.md) 中 \(m=0,\ e=0\) 在足够远的整段上成立，故 \(q(t)\le p\) 于该段。\(p=6\) 时这会使 \(t^6W\) 不减，违反 (4)。由连续性得到 \(V_*\ge V(Q)\)，其中 \(Q\ge6\) 亦由同一可积性得到。

对 \(a\ge0\)，若原谱的相应逆矩有限，则
\(\int_1^\infty t^{5+2a}W(t)dt<\infty\)。在低质量端先用 (2)，伸缩部分另乘 \((uv)^{-2a}\le1\)，再用
\[
 \int_0^\infty t^{5+2a}\Delta(t;s)dt
  =\frac{\Gamma(6+2a)}{8\pi^2}
          \mathrm B(2+a,3/2)s^{-2-a}.                            \tag{53}
\]
高端由固定正时间阻尼控制。反向也成立，低端的伸缩只要限制到 \(uv\le2\) 即保留固定正比例。对 \(s\le1\)，从 1 起积的核仍至少为全积分的一个正比例。由可积性得 \(Q\ge6+2a\)，进而得 \(\eta_*\) 一项。

最后，若在 \(v\ge t\) 有 \(q(v)\le6+d,\ d>0\)，则 \(G(tu)/G(t)\ge u^{-d}\) 对 \(G=t^6 W\) 和 \(u\ge1\) 成立。代入 [SPECTRUM (30)](SPECTRUM.md) 得
\[
 \frac{C(t)}{W(t)}\ge1+\frac2{3d}+\frac4{3(d+2)}
             =\frac1{R(d)}.
\]
对 \(d\downarrow Q-6\) 取极限，得 (52)。

在只使用正张量二点、逆矩和真紫外首项时，三个量可以同时取边界。取 \(c=0,\ d>0\)，把 [EXPOSED](EXPOSED.md) 的低质量例改为
\(d\nu_2(s)=\mathbf1_{0<s<1}s^{-1+d/2}ds\)，保留两个高质量尾部。伸缩 \(x=t\sqrt{s}\) 后，\(W(t)\sim A t^{-6-d}\)，\(A>0\)，前两阶导数有对应渐近，由壳积分的指数尾部直接得到。于是 \(Q=6+d,\ V_*=V(6+d)\)。由 (30) 积分得 \(r_*=R(d)\)，且 \(\eta_*=d/2\)。\(d=0\) 的边界由 [MASS §5](MASS.md) 的对数例逼近并达到相应上极限。没有给这些模型赋予实际 Wilson 多点结构。

## 2　原曲线的纵向极限有等价的二点判据

记 \(H=t^6 C\)，
\[
 L(S)=c+\tfrac43\int_{(0,S]}s^{-2}\,d\sigma(s)
             +\tfrac19\int_{(0,S]}s^{-2}\,d\rho(s).
\]
以下三条等价，无须事先假设无隙。

1. \(W(t)/C(t)\to0\)。
2. \(H\) 在无穷远慢变，即每个 \(u>0\) 有 \(H(tu)/H(t)\to1\)。
3. 在 \(z\ne0\) 的每个紧集上，原应力的全部分离两点有如下极限，连同对 \(z\) 的任意固定阶导数均一致收敛
\[
 \boxed{\displaystyle
 \frac{\langle J_{ab}(t z) J_{cd}(0)\rangle_{\rm conn}}{C(t)}
       \ \longrightarrow\
 \frac{\pi^2}{8}\,\partial_a\partial_b\partial_c\partial_d
                         \Delta(|z|;0).}                         \tag{54}
\]
混合时 \({\rm conn}\) 指先扣每相的一点乘积，再积分。这里是二点张量极限。没有由此给原理论添加一个局域自由标量场。

三个条件成立时还有
\[
 \boxed{\displaystyle
   H(t)\sim (8/\pi^2)L(t^{-2}),\qquad
   -tC'(t)/C(t)\to6,\qquad t^2(\log C(t))''\to6.}                \tag{55}
\]
原迹、应力的一阶旋度和所有使右侧纵向张量消失的固定齐次微分组合，在 (54) 的相应归一化下均趋零。

**标量比较。** 由 (30) 写
\[
 H(t)=H(\infty)+G(t)+\tfrac23\int_1^\infty G(tu)\frac{du}u
                      +\tfrac43\int_1^\infty G(tu)\frac{du}{u^3}.
\]
若 \(G/H\to0\)，最后一项也是 \(o(H)\)。因在 \(1\le u\le A\) 有 \(G(tu)\le u^6G(t)\)，其余部分至多为 \(2A^{-2}H(t)\)。故
\(H(t)\sim H(\infty)+\frac23\int_t^\infty G(v)dv/v\)。改变固定倍数的下限对该右侧仅造成 \(O_A(G(t))\) 的变化，先取倍数大于 1，反向交换即可。于是 1 推出 2。反之在 (1) 的两个概率平均上用 Fatou 得其总平均除 \(H(t)\) 的下极限至少 1，正性又将上端限制为 1。故 2 推出 1。由 2 得 \(C(tu)/C(t)\to u^{-6}\)，对数导数极限可用正 Laplace 表示和稍短时距的统一指数矩，也可由下段的全导数结论得到。

**张量比较。** 按[静止投影和光锥](../../../../scalar/ward_audit.md)的归一，将正质量壳按 \(s^{-2}d\sigma,s^{-2}d\rho\) 为单位分开。令
\(P_{\mu\nu}=p_\mu p_\nu-s\eta_{\mu\nu}\)。两种壳的 Lorentz 多项式分别为
\[
 P_{\mu\rho}P_{\nu\sigma}+P_{\mu\sigma}P_{\nu\rho}
                    -\tfrac23P_{\mu\nu}P_{\rho\sigma},
 \qquad \tfrac19P_{\mu\nu}P_{\rho\sigma}.
\]
当 \(p\) 缩放为 \(tp\)、\(x=t\sqrt s\) 时，壳测度和多项式一共给 \(t^{-6}\)。因此在 \(t^6\) 倍的应力二点中，单壳贡献为 \(T_i(z,x)\)，\(i=2,0\)，只依赖 \(z,x\)。在 \(x=0\) 处其欧氏值分别为 \(4/3\) 和 \(1/9\) 乘 \(\partial_a\partial_b\partial_c\partial_d\Delta(|z|;0)\)，因为只剩下 \(pppp\)。原光锥同式，系数为 \(c\)。记 \(H_i(x)\) 为单壳在 \(z=e_0\) 的 \(D,D\) 分量，\(G_i(x)\) 为 (2) 对应的单壳 \(G\) 分量。于是
\[
 H_2(0)=\tfrac43\cdot8/\pi^2,\qquad H_0(0)=\tfrac19\cdot8/\pi^2 .
\]
在正时距用壳表示和有界多项式次数可得 \(T_i\) 在 \(x=0\) 的连续性，连同紧集上一切固定阶 \(z\) 导数。任一非零分离点可先旋成严格正时距，紧集用有限覆盖。

说明 \(x\) 远离零的部分确可舍弃。给定 \(\epsilon>0\) 和一个分离紧集，存在固定 \(\alpha>0\)，使所有要用的 \(\partial_z^k T_i(z,x)\) 以及 \(H_i(x)\) 在 \(x\ge\epsilon\) 上的绝对值都受常数乘 \(G_i(\alpha x)\) 控制。事实上左端有多项式乘 \(e^{-\delta x}\) 的上界，\(\delta>0\) 由有限覆盖选定。右边在正半轴严格正且连续。对大 \(x\)，自旋二在 (2) 中直接限制单位长度的阈上能量窗，迹项再限制到 \(1<u,v<2\)，均有正幂或逆幂乘 \(e^{-4\alpha x}\) 的下界。取 \(4\alpha<\delta\) 即可。积分后上界为常数乘 \(G(\alpha t)=o(H(t))\)，最后一步合用 1 和 2。

在 \(x<\epsilon\) 上，把 \(T_i(z,x)\) 换为 \(H_i(x)\) 乘 (54) 的右侧，误差除 \(H_i(x)\) 在 \(\epsilon\downarrow0\) 时一致趋零。按正谱积分得 (54)。同样，对于 \(x\le1\) 把 \(H_i(x)\) 换成 \(H_i(0)\)，在 \(\epsilon\le x\le1\) 用 \(H_i\) 的正下界，再用远段可舍性，得 (55) 第一式。最后在 (54) 取 \(D,D\) 和 \(z=ue_0\)，右侧为 \(u^{-6}\)，故 3 推出 2，导数也给出 (55) 其余两式。

**临界情形。** 若无隙且 \(V_*\le V(6)\)，(52) 强迫 \(Q=6,\ \eta_*=0,\ r_*=0\)。于是上述全部极限成立，且每个 \(\alpha>0\) 都有
\[
              \int_{(0,1]}s^{-2-\alpha}(d\sigma+d\rho)=\infty .
\]
即便 \(c>0\)，这里的发散仍发生在真正的正质量部分，因为 \(W\) 已删除整个光锥。若 \(c=0\)，(55) 又表明组合逆矩的低端累积量慢变且趋零。这些是对实际无隙行为的额外限制。尚无结论迫使实际混合读者落在这条临界线上。

