# 两股原场有向流互相支付总作用

ED55–75。这条路独立于 ED1–54。其分母没有总作用行程、比热或裸区间。实际交换仍按 [RT1–3](../physical-return171/MATCH.md) 执行。估计用 [RT19、24、27–31](../physical-return171/RETURN.md) 的局部比较及 [SH6–13](../physical-shell169/DUAL.md) 的原场力差。不使用 SF4 的换元。本页 \(N=n-1\) 为奇数且 **\(N\ge3\)**。不包括固定两份。

## 1　一个多份的切向估计

写 \(N=r+s\)，\(r=(N-1)/2,\ s=(N+1)/2\)。以 \(U_0\) 为第一份，\(U_1,\ldots,U_r\) 为另 \(r\) 份。余下 \(s\) 份记作 \(Z_1,\ldots,Z_s\)，其中 \(Z_1\) 是实际的第二份。各份都是独立启动的同参真场。以下只在 \(U\) 组放试验速度，\(Z\) 组作局部方向分解，整步仍在 \(n\) 份上均匀重配。记 \(D=\beta^{-1/2}d,\ \delta=D_\rho^*,\ f=DY\)。对一列一形式 \(A\) 置
\[
 \begin{split}
 e(A)&=f^\top A,\qquad a_x(A)=\sum_{i:x(i)=x} f_i A_i,\qquad
 F(A)=K_* a(A),\qquad \mathcal G(A)=E|F(A)|^2,\\
 \mathcal N(A)&=\sum_{j=0}^d E|D^j A|^2,\qquad
 \mathcal T_s(A)=\mathcal N(A)+m\|\delta A\|^2+\mathcal G(A)/s .
 \end{split}                                                     \tag{ED55}
\]
粗胞按正边起点分 \(4^4\) 个单位胞，\(K_*=\nabla(\nabla^*\nabla)^\dagger\) 用未缩放粗格差，杀常数。有序右架的固定阶 \(d\) 按 RT27–30 一次取够大。范数对所有输出列和指标求平方和。\(e(A)\) 未除体积或 \(\sqrt V\)，与硬号 \(e_j\) 的坐标向量区分。

先给 \(A_\alpha\) 任意光滑速度列，可读全部 \(U\) 组。写 \(\delta_\alpha\) 只在本份分部，\(e_\alpha,a_\alpha\) 用本份原力，\(\mathcal N_\alpha\) 的所有导数也只打本份。要求
\[
 \sum_{\alpha=0}^r e_\alpha(A_\alpha)=0\quad\text{逐场},\qquad
 g=\sum_\alpha\delta_\alpha A_\alpha,\quad
 F_\Sigma=K_*\sum_\alpha a_\alpha(A_\alpha).
 \tag{ED56}
\]
对任意同列数读数 \(v\)，有
\[
 \boxed{\quad
 \langle v,(1-T_n^m)v\rangle
 \ge\frac{c\,m|\langle v,g\rangle|^2}
   {m\|g\|^2+\sum_\alpha\mathcal N_\alpha(A_\alpha)
                            +s^{-1} E|F_\Sigma|^2} .
 \quad}                                                        \tag{ED57}
\]
零分母约定为零。这里自由列数可随格而变。

**逐对回收。** 取 \(B_{z,x}\) 为 RT24 的时间边单位作用速度 \(R_{z,x}\)。用格点势 \(w\) 为光滑试量。因 ED56，\(\nabla^*F_\Sigma=\sum_\alpha a_\alpha(A_\alpha)\)，所以有算子恒等式
\[
 \begin{split}
 \sum_{\alpha,i} A_{\alpha i}D_{\alpha i}
 ={}&\frac1s\sum_{\alpha,z,i} A_{\alpha i}
                 (D_{\alpha i}-f_{\alpha i} B_{z,x(i)})\\
 &+\frac1s\sum_{z,x,\nu} (F_\Sigma)_{x,\nu}
                           (B_{z,x}-B_{z,x+\hat\nu}).
 \end{split}                                                     \tag{ED58}
\]
系数在左，格差首减末。两行每项都沿某个实际对的总作用切向。第一行给 \((U_\alpha,Z_z)\)，第二行按每个 \(z\) 均分到 \(s-1\) 名其余 \(Z\) 份。不能用第一行的对价为第二行支付，那会使导数击中 \(F_\Sigma\)。

* 第一行对每个 \((\alpha,z)\) 去掉 \(1/s\) 后，RT27、28 的两费合计至多 \(C\mathcal N_\alpha(A_\alpha)\)。固定其他 \(U\) 作参数，在该对上按 RT29 第一式展开。主动份的局部力由 SH12 消去，\(Z_z\) 上局部逆幂按 SH11，字中和 RT28 中的导数都只读该对。在 RT28 所需全一阶平方和中，\(D_{U_\alpha} A_\alpha\) 已含于 \(\mathcal N_\alpha\)，\(D_{Z_z} A_\alpha=0\)。这一步不需要其他 \(U\) 份的混合导数。
* 第二行每个有序 \((z,z')\) 去掉 \(1/[s(s-1)]\) 后至多付 \(C E|F_\Sigma|^2\)。RT29 第二式中同份的两根时间边重合或互不共面，辅助用 \(Z_{z'}\) 按 SH9。所有局部字及该对一次总散度的导数不击中 \(F_\Sigma\)。每行仅有固定重叠。两种次序先平方只损固定倍。局部倒数的截断和去截断照 RT29。取 \(b\) 使 \(b^4\) 足够大支付固定字长，积分先按两份，再按其余份。

按匹配概率的倒数 \(N\) 合计，两个确定因子为
\[
 \frac{N s}{s^2}\le2,\qquad
 \frac{N s(s-1)}{s^2(s-1)^2}
               =\frac{N}{s(s-1)}\le\frac3s .
 \tag{ED59}
\]
故 \(|\langle w,g\rangle|^2\) 至多为 ED57 分母后两项乘 \(C\langle w,\mathscr H w\rangle\)，其中 \(\mathscr H=N^{-1}\sum_a(I-T_a)\)。由稠密性延至 \(L^2\)。对 \(v-w\) 另用 \(\|g\|^2\)，代 [RT3](../physical-return171/MATCH.md) 得 ED57。每对独立抽中央色时，固定该对任一色的结论可对色平均。辅助 \(Z\) 组在 ED58 左侧完全不动，未对真实过程增加条件重抽。

## 2　把两种速度交叉相乘

取单份光滑速度 \(W\) 可带多列，\(R\) 为单份实速度。令
\[
 b=e(W),\qquad c=e(R),\quad \mu=E c\ne0,\qquad E F(R)=0 .
 \tag{ED60}
\]
可以将 \(R\) 先按全部四格整移同时平移场与速度指标再平均。此举使 \(E a_x(R)\) 恒定，\(\mu\) 不变，各平方费用及 \(\operatorname{Var}c\) 不增。下文用下划横线表示 \(U_1,\ldots,U_r\) 上的样本均值，使用
\[
 A_0=\bar c\,W(U_0),\qquad
 A_i=-b(U_0)\,R(U_i)/r,\quad 1\le i\le r .
 \tag{ED61}
\]
于是
\[
 \sum_\alpha e_\alpha(A_\alpha)=\bar c\, b-b\,\bar c=0,\quad
 g=\bar c\,\delta W-b\,\overline{\delta R},\quad
 F_\Sigma=\bar c\,F(W)-b\,\overline{F(R)}.
 \tag{ED62}
\]
每个速度前的标量或向量都只读另外的份。故即使原力的速度导数很大，分部也不微分 \(b,c\)。令 \(h\) 为单份同列数读数，\(Jh=h(U_0)-h(Z_1)\)。有
\[
 \langle Jh,g\rangle=\mu\langle h,\delta W\rangle,\qquad
 E\bar c^2=\mu^2+\operatorname{Var}(c)/r,\quad
 E|\overline{\delta R}|^2=\|\delta R\|^2/r,\quad
 E|\overline{F(R)}|^2=\mathcal G(R)/r.
 \tag{ED63}
\]
这里 \(E\delta R=0\)，且 \(Z_1\) 真实独立于 \(g\)，并非把 \(h(U_i)\) 当常列。取 \(\mathcal B=\|e(W)\|^2\)，独立性还给
\[
 \sum_{\alpha=0}^r \mathcal N_\alpha(A_\alpha)
    =(\mu^2+\operatorname{Var}(c)/r)\mathcal N(W)
                         +(\mathcal B/r)\mathcal N(R).
 \tag{ED64}
\]
ED62 的两项平方可直接用二倍上端，保留协方差时可更小。因此
\[
 \boxed{\quad
 \langle Jh,(1-T_n^m)Jh\rangle\ge
 \frac{c'\, m|\langle h,\delta W\rangle|^2}
 {(1+\operatorname{Var}(e(R))/(r\mu^2))\mathcal T_s(W)
                     +\mathcal B\mathcal T_s(R)/(r\mu^2)} .
 \quad}                                                         \tag{ED65}
\]
这一式用的是同一 \(m\) 时刻。两组真实流可以取相同的速度，也可以取不同的速度。若 \(\mathcal B=0\)，直接 \(A_0=W,\ A_i=0\) 即可，不需寻找 \(R\)。

## 3　首次换号时的三个单份试验

在普通 S1 无界支取 \(h=e_A,\ m=m_A\)。令 \(H_0=\delta D,\ P_1=e^{-H_0}\)，对任意单份有限列 \(a\) 定义
\[
 W_a=\sqrt m\,D P_1(1+mH_0)^{-1}a,\quad
 Q(a)=\left\langle a,P_1\frac{mH_0}{1+mH_0}a\right\rangle,\quad
 b_a=e(W_a),\qquad \mathcal B=\|b_h\|^2 .
 \tag{ED66}
\]
\(Q\) 不计常列。由 [RT32](../physical-return171/TIME.md)、[TT21](../physical-trace172/PHASE.md) 及 [SF17](../physical-shift174/CROSSING.md)，
\[
 \sqrt m\langle h,\delta W_h\rangle=Q(h)\ge1/8-o(1),\quad
 \mathcal T_s(W_h)\le C(1+L^2d_*/s),\quad
 \mathcal B\le C V d_*,\qquad d_*=\beta^{-3/2}.
 \tag{ED67}
\]
TT21 需要点规不变与其时长档。可沿 [RT95](../physical-return171/SMOOTH.md) 和原真号取用。若只取 RT32 与 RT30 则上述两处 \(d_*\) 换成一，以下结论还有相应版本。对一般 \(a\) 不用 TT21 就有
\[
 \mathcal T_s(W_a)\le C(1+L^2/s)Q(a),\qquad
 E b_a=\langle Y,\delta W_a\rangle
       =\frac1{\sqrt m}\left\langle Y,
                        P_1\frac{mH_0}{1+mH_0}a\right\rangle .
 \tag{ED68}
\]
第一式由 \(\|K_*\|\le CL\)、SH12 及 RT32，第二式在标量与各列分别读。另用 [SH6](../physical-shell169/DUAL.md) 的逐点换号扣除，每个下端都可传给 \(1-\Gamma_m^{(N+1)}\)。

**只看原号。** 当 \(v=E b_h\ne0\)，取 \(R\) 为 \(\langle v/|v|,W_h\rangle\) 再按四格平移平均，得 \(\mu=|v|,\ \operatorname{Var}(e(R))\le\mathcal B,\ \mathcal T_s(R)\le\mathcal T_s(W_h)\)。所以
\[
 \boxed{\qquad
 1-\Gamma_m^{(N+1)}
   \ge \frac{c}{(1+L^2 d_*/N)(1+\mathcal B/(N|E b_h|^2))}.
 \qquad}                                                       \tag{ED69}
\]
若 \(\mathcal B>0\) 而 \(E b_h=0\)，此式不提供正信息。原号与作用不相关时改用下一张表。

**另读总作用。** 直接取 \(R=W_Y\)，则 \(E e(R)=Q(Y)/\sqrt m>0\)，因单场 \(Y\) 非常数，紧连通有限格上的椭圆扩散只有常数固定方向。用 ED65–68，
\[
 \boxed{\qquad
 1-\Gamma_m^{(N+1)}
 \ \ge\ \frac{c}{
  (1+L^2d_*/N)\left(1+\dfrac{m\,\operatorname{Var}(b_Y)}{N Q(Y)^2}\right)
      +(1+L^2/N)\dfrac{m\mathcal B}{N Q(Y)}} .
 \qquad}                                                       \tag{ED70}
\]
单份 \(Q(Y)\) 只算在时长 \(m\) 可响应且未被 \(P_1\) 截去的总作用。不把它换成全部方差。要求的是有向功的相对波动和与号流相比较的量，未要求 \(\mathcal B\) 或 \(m\) 本身有界。

**一张有限 Gram 表。** 选任意预定的真实标量单份列 \(a_1,\ldots,a_d\)，每列按四格整移平均后使用。\(d\) 在此处为列数。定义
\[
 \begin{split}
 q_{ij}&=\left\langle a_i,P_1\frac{mH_0}{1+mH_0}a_j\right\rangle,\qquad
 V_{ij}=\operatorname{Cov}(b_{a_i},b_{a_j}),\quad z_i=E b_{a_i},\\
 G&=V+\mathcal B q,\qquad
 \mathcal I=z^\top G^\dagger z,\qquad \mathcal B>0.
 \end{split}                                                     \tag{ED71}
\]
每个 Gram 矩阵均为正半定。\(G\) 的核在 \(q\) 的核里，对应常列组合，故 \(z\) 杀其核。取 \(R=\sum d_i W_{a_i}\) 时，ED65 的额外二次费用由 \(d^\top Gd\) 控制。由 Cauchy 或完成平方，
\[
 \sup_{d^\top Gd>0}\frac{(d^\top z)^2}{d^\top Gd}
   =\mathcal I,\qquad
 1-\Gamma_m^{(N+1)}
      \ge \frac{c}{(1+L^2/N)(1+1/(N\mathcal I))}.
 \tag{ED72}
\]
空表或 \(\mathcal I=0\) 时下端取零。扩表使 \(\mathcal I\) 不减。若希望保留首项的小因子，可把 \(q\) 换成 \(\mathcal T_s(W_a)\) 对列的极化矩阵，ED72 分母第一因子改为 \(1+L^2 d_*/N\)，其余不变。该表不需要从观测协方差反推没有测过的高谱。

## 4　所删的分支及上限

若 \(N\gtrsim L^2,\ 1-\Gamma_m^{(N+1)}\to0\)，ED69–72 同时要求
\[
 \mathcal B>0\text{ 最终成立},\qquad
 \frac{N|E b_h|^2}{\mathcal B}\to0,\qquad
 \frac mN\left(\frac{\operatorname{Var}(b_Y)}{Q(Y)^2}
                              +\frac{\mathcal B}{Q(Y)}\right)
       \to\infty,\qquad N\mathcal I\to0 .
 \tag{ED73}
\]
最后一式对随格选取的任意单份有限列均成立。特别，若在这个 \(N\) 档上另有
\[
 \operatorname{Var}(b_Y)\le C N (E b_Y)^2,\qquad
                      m\mathcal B\le C N Q(Y),
 \tag{ED74}
\]
就直接排除该支。此处没有出现 \(\log m\)。即使同史总作用的可响应方差很大，只要两项真实速度通过 ED74 即可。取 \(N\asymp L^3/\beta^2\) 时，这给出低于 [NR96](../physical-normal174/RETURN.md) 时长对数上端的独立充分检验。

反面，任何 ED71 的表都满足
\[
                    \mathcal I\le Q(Y)/(m\mathcal B).
 \tag{ED75}
\]
这是 ED68 对 \(Q\) 的 Cauchy，\(d^\top Gd\ge\mathcal B\, Q(\sum d_i a_i)\)。若 \(m\mathcal B/(NQ(Y))\to\infty\)，单靠这类预解式列和 ED72 的平方上端不能关闭缺口。直接把 \(Q(Y)\le\operatorname{Var}(Y)\) 用作下端会反转方向。ED65 的任意光滑流、ED50 的压强检验和 SF21 的穿越判据仍可另用。
