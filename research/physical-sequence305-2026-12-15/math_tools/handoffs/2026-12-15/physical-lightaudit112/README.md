# 第 112 轮独核　长轴单点的零旁观行与全部有理中心

[L1–L5](../physical-light112/LIGHT.md) 和 [L6–L10](../physical-light112/MEASURE.md) 的推导成立。以下给出 [D33](../../2026-12-14/physical-double109/WINDING.md) 在 \(h=0,\ m\ne0\) 的补式，并同时处理 \((m,h)=(0,0)\) 的等面积差。这一步使用 [K49](../physical-cone110/EXACT.md) 和 [N27–N29](../physical-thin111/LONG.md)。全篇在 \(X_nJ_n=O(1),\ b_n\to0\) 的同一张剩余聚点表上，保留共同减法和原提取次序。固定 \(Y,Z>0\)，长轴空间记 \(L\)。无需另假设无严格初值。

记 \(p_m=2\pi m/L\)，\(\widehat G_{m,h}(t;L)\) 为三道时间缝的 Fourier 系数。置
\[
 C(A)=G(\sqrt A;\sqrt A,Y,Z),\qquad
 K^\circ_{m,h}=\widehat G_{m,h}(t;L)-\mathbf1_{(m,h)=0}C(tL).
\]
除全零标记外，这就是热和 \(K_{m,h}\)。记 \(S_d\) 为 \(a\mapsto d^2a\) 的推前，\(c_d(m)\) 为 Ramanujan 和，\(d\mid h\) 表示同时整除两个旁观整数。采用 [D16–D17](../../2026-12-14/physical-double109/THRESHOLD.md) 的 \(\omega_h\)，令
\[
 \begin{split}
 f_\nu(p,t)&=2\int(\sqrt{p^2+a}+1/t)e^{-t\sqrt{p^2+a}}\,d\nu(a),\\
 \Omega_{h,m}&=\sum_{d\mid h}\frac{c_d(m)}{d^4} S_d\omega_{h/d}.
 \end{split}
\]
对任意 \(I\Subset(0,\infty)\) 有
\[
 \boxed{\displaystyle
 \sup_{t\in I,\ m\in\mathbb Z}\sum_{h\in\mathbb Z^2}
 \left|\frac{K^\circ_{m,h}(t;L)}{2\pi L}
          - f_{\Omega_{h,m}}(p_m,t)\right|\longrightarrow0 .}       \tag{LA1}
\]
特别 \(h=0\) 时取 **全部** \(d\ge1\)，包括 \(m\) 固定和 \(m/L\to0\) 的情形。全零位置只断言减掉正方形读数后的极限，未把该差解释成正谱。

## 1　上游核对

* [K52](../physical-cone110/EXCESS.md) 在每个精确联合非零标记内保持次序与重数。对 \(m>0\)，同一序号的 \(v_i=S(E_i(x)-2\pi m/x)/(2x)\) 关于 \(x\) 非增。即使有交叉，三处纵长之间仍可用同一个序号。完整指数除以 \(t\) 是 \(u_i+(1+x^2/S^2)v_i\)，\(u_i=2\pi m/S\)。故当 \(S\ge x\)，L2 误差至多 \(2(x/S)^2F_S(t/2,x)\)，按 [K60](../physical-cone110/SHELL.md) 有界因子只需时间 \(t/4\)。
* 对固定 \(X\ge x,\ 0<z<t\)，L3 的非负积分直接把时间 \(t\) 的差压到时间 \(z\) 的 \(t/z\) 倍。K61 在两处各除以本处纵长平方，给上端 \(tz\,d(x)/(4x^2)\)。先送 \(S\to\infty\) 再送 \(z\downarrow0\)，无需估计 \(d(z)\) 的发散阶。最后令 \(X\to\infty\) 时只用 [第 108 轮 (10)](../../2026-12-14/physical-cusp108/README.md) 的 \(d(X)\) 非负非增。L5 使用同号性，允许同一配对共用任意有界系数。
* D16 已同时给总和及逐 \(h\) 行的普通热极限，且去掉全零标记。D17 的 \(dp\) 无原子，故 L8 保留 \(p>0\) 合法。该式中连续能量段给 \(2/(Bb)\)，曲线项给 \(\varrho\)，归一因子为 \(2X^2/S^2=2/b^2\)。在 L7 的换元中必须保留 \(p<0\) 的一半，\(a=0\) 时两边都是 \(8/t^2\)。在 L9 可从 L7 取 \(|p|\le1\) 得 \(\int(1+\sqrt a)e^{-c\sqrt a}d\omega<\infty\) 对每一 \(c>0\) 成立。
* L10 的项差同号来自 K52，两个参数的热变换唯一性可在 \((e^{-u},e^{-v})\in[0,1]^2\) 上用多项式逼近核对。先取固定 \(b\)，再令 \(b\to\infty\)。这一步本身只约束按 \(S^2\) 归一的总误差，不能按 \(S\) 归一后逐个 \(m\) 取等号。逐行温度权下的紧性也可直接用 [K42](../physical-cone110/EUCLIDEAN.md) 与 \( |2\pi h/(Y,Z)|^2\le 4uv+4x^2v^2/S^2\)。

## 2　所有大分母的统一余项

取 \(A=tL\)，\(\mathcal H=G^{(\alpha,\beta)}(t;L,Y,Z)-C(A)\)。令
\[
 r=\min_{(d,a)\ne(0,0)}
       \big(d^2t^2+L^2(d\alpha-a)^2\big)^{1/2}.
\]
此处 \(t\) 只在正紧段上变化。对充分大 \(L\)，有 \(\min I\le r\le C_I\sqrt A\)，且最短向量可取 \(d>0,\ (a,d)=1\)。按 [N27–N29 的第二段证明](../physical-thin111/LONG.md)，
\[
 |\{\alpha:r\le b\}|\lesssim_I b^2/A,\qquad
 |\mathcal H|\lesssim_I A^2/r^4,\qquad
 \frac1L\int_{r\ge D}|\mathcal H|\,d\alpha\lesssim_I D^{-2}.
                                                                    \tag{LA2}
\]
这里逐个 \(\beta\) 成立。说明如何使用原稿中从小 \(t\) 起步的估计。第一式按 \(d\le b/t\) 对 \(\|d\alpha\|\le b/L\) 求并，第二式只用 N29，取其共同正下端小于 \(\min I\) 及 \(A/r\) 的下端。将最短向量转成空间轴，得时间 \(U=A/r\gtrsim r\)。去掉时间缝，再把斜空间缝重读为时间缝并去掉，总费用 \(O_I(1+(r/U)^2+(U/r)^2)\)。在矩形的短边补入纵移使斜长为 \(\sqrt A\)，旋转后去掉方形时间缝，另付同阶。各次估计先在旁观有理角用 N29，再在原表用连续性。原证明中这一段无需 \(t\to0\)。按 \(2^jD\le r<2^{j+1}D\) 求和给第三式。

用 \(\beta=0\) 且对 \(\alpha\) 积分，得
\[
 C(tL)=\int_{\mathbb T}G^{(\alpha,0)}(t;L)\,d\alpha+O_I(L).
\]
右侧积分除以 \(L^2\) 后，按 D16–D17 去掉的纵非零热权极限为 \(d(t)\)，因 \(p=0\) 的极限权为零。普通读数的极限为 \(A_0(t)\)。故 \(C(A)/A^2\to B_G(Y,Z)\)，这里先取 \(t=1\) 即够，下文简写为 \(B_G\)。

## 3　每个有理中心给一项

写 \(e(z)=\exp(2\pi i z)\)。在 \(\alpha=a/d+y/L,\ (a,d)=1\) 的固定有界 \(y\) 段上转动列 \(d e_0-a e_1\)，其中 \(e_0,e_1\) 是原时间、空间周期列。令 \(R=\sqrt{t^2+y^2},\ v=dR,\ U=tL/v\)。这次无需最短。按 [N8 的实换基](../physical-thin111/ROTATION.md) 及 N29 去掉新时间缝，只付 \(O_{I,d,|y|}(1)\)，剩下 \(G^{(0,d\beta)}(v;U)\)。由 [D1](../../2026-12-14/physical-double109/README.md) 在紧段上一致收敛，
\[
 \begin{split}
 L^{-2}\mathcal H(a/d+y/L,\beta)
 &\longrightarrow (t/v)^2[A_{d\beta}(v)-v^2 B_G]\\
 &= d^{-2}\sum_{g\in\mathbb Z^2} e(dg\cdot\beta)\,H_g(dt,dy),\\
 H_g(z,s)&=\int_{\mathbb R} e^{isp} f_{\omega_g}(p,z)\,dp
 =\frac{z^2}{z^2+s^2}\int e^{-\sqrt{z^2+s^2}E}\,d\mu_g .
 \end{split}                                                       \tag{LA3}
\]
末式为 D19。这里 \(dy\) 出现在 \(H_g(dt,dy)\) 内时表示乘积 \(d\cdot y\)。由 [第 108 轮 (13)](../../2026-12-14/physical-cusp108/README.md) 的 \(v^2d(v)\) 非增，
\[
 d^{-2}\sum_g |H_g(dt,dy)|
          =d^{-2}(t/R)^2 d(v)\lesssim_I d^{-4}(1+y^2)^{-2}.
\]
上式 \(d(v)\) 表示非零标记热权，独立于分母用的字母。即使按每个分母至多 \(d\) 个中心计，右侧也绝对可积可和。

先取固定 \(D\)，保留 \(d\le D/\min I,\ |y|\le D\) 的全部中心盒。大 \(L\) 时这些圆周上的盒互不相交，补集蕴含 \(r\ge D\)，用 LA2。每个盒中用 LA3，误差在乘任何模一相位后仍一致趋零。随后令 \(D\to\infty\)。在 \(\beta\) 上投影得到 \(d\mid h,\ g=h/d\)。在 \(y\) 上 Fourier 反演，保留 \(d\alpha=dy/L\) 和归一 \(2\pi L\)，每盒贡献
\[
 \frac{e(-ma/d)}{2\pi d^2}\int_{\mathbb R} e^{-ip_m y}H_{h/d}(dt,d y)\,dy
  =\frac{e(-ma/d)}{d^3}f_{\omega_{h/d}}(p_m/d,dt)
  =\frac{e(-ma/d)}{d^4}f_{S_d\omega_{h/d}}(p_m,t).
\]
单位分子相加得 \(c_d(m)\)，含 \(d=1,\ a=0\)。至此证明了对 \(m,h\) 取上确界的 LA1。

改为对 \(h\) 求绝对和时，先在半时间用刚证的上确界。各非零标记的 \(K_{m,h}\) 在原时间多出 \(O_I(\exp[-c_I(|p_m|+|h|)])\) 因子，由 K42。右边也有同样的界，因 \(S_d\omega_{h/d}\) 支撑在 \(a\ge|2\pi h/(Y,Z)|^2\)，且 \(|c_d(m)|\le d\)。剩余半时间的绝对级数由 \(\sum d^{-3}<\infty\) 和 §1 的热可积性支付。全零位置只有一项，故得 LA1。

## 4　零旁观行上的 Möbius 反演

令 \(\mu_{\rm M}\) 为 Möbius 函数。对所有 \(h\) 都有
\[
 \boxed{\quad
 \omega_h^{\rm prim}=\sum_{d\mid h}\frac{\mu_{\rm M}(d)}{d^4} S_d\omega_{h/d}
       \ \ge0,\qquad
 \Omega_{h,m}=\sum_{r\mid(h,m)} r^{-3} S_r\omega^{\rm prim}_{h/r}.
 \quad}                                                           \tag{LA4}
\]
非零 \(h\) 已见 D32。对 \(h=0\)，在任意紧质量段或乘 \(e^{-c\sqrt a}\) 后，推前 \(S_d\) 不增加所用绝对质量上端。故 \(\sum d^{-4},\ \sum r^{-3}\) 可支付全部重排。第二式由 \(c_d(m)=\sum_{r\mid(d,m)}r\mu_{\rm M}(d/r)\) 直接展开，连 \(m=0\) 也适用。

任取 \(p>0\)，选 \(m_j=1+j!,\ L_j=2\pi m_j/p\)。对每一固定 \(d\)，\(c_d(m_j)\) 最终等于 \(\mu_{\rm M}(d)\)。由 LA1 和绝对尾，正热谱除以 \(2\pi L_j\) 后在各正时间收敛到 \(f_{\omega_0^{\rm prim}}(p,t)\)。半时间上端给热加权紧性，Laplace 唯一性使
\[
 \eta_p=2\int [\mathbf1_{E\ge r_a(p)}\,dE+
             r_a(p)\delta_{r_a(p)}(dE)]\,d\omega_0^{\rm prim}(a)
           \ \ge0,\qquad r_a(p)=\sqrt{p^2+a}.
\]
如 [D28 的证明](../../2026-12-14/physical-double109/POINT.md)，用非负紧连续测试 \(\phi\)，有
\[
 \frac1{2p}\int \phi(E^2-p^2)d\eta_p
 =\int\left[\frac{r_a(p)}p\phi(a)
    +\frac1{2p}\int_a^\infty\frac{\phi(z)}{\sqrt{p^2+z}}dz\right]
     d\omega_0^{\rm prim}(a)\longrightarrow\int\phi\,d\omega_0^{\rm prim}.
\]
故第一式成立。这里没有用全零标记的正性。任取 \(m\ne0\) 的变化列，只要 \(p_m\to p\) 有限且每个固定正整数整除 \(m\) 的事件稳定，便有 D33 的热加权弱极限，代入 LA4 中最终整除的各项即可。若 \(\omega_0\{0\}=w\)，则 \(\Omega_{0,m}\{0\}=w\sum_{r\mid m}r^{-3}/\zeta(4)\)，不能预先在此行丢掉所有 \(d>1\)。

## 5　纵长可按每个序号独立选取

固定 \(x_0>0\)，取任意 \(R_S\ge x_0,\ R_S/S\to0\)。仍固定 \(G,Y,Z\)。对每个 \(m>0,h\) 的每个序号 \(i\)，独立选 \(x_i\in[x_0,R_S]\)，令 \(u=2\pi m/S,\ v_i(x)=S(E_i(x)-2\pi m/x)/(2x)\)。记
\[
 \nu_{S;m,h}=\frac1S\sum_{i:(m,h)}\delta_{v_i(x_i)},\qquad
 \nu^*_{S;m,h}=4\pi u\int\delta_{a/(4u)}\,d\Omega_{h,m}(a).
\]
对任意固定 \(t>0\)，有
\[
 \boxed{\displaystyle
 \frac1S\sum_{m>0,h}
  \sup_{\substack{(x_i),\ |g|\le1\\ {\rm Lip}(g)\le1}}
 \left|\int e^{-t(u+v)}g(v)\,d(\nu_{S;m,h}-\nu^*_{S;m,h})(v)\right|
                 \longrightarrow0 .}                             \tag{LA5}
\]
这也覆盖固定原空间、同一坐标方向上同时取多个纵长。乘权测试可随 \(S,m,h\) 变化。LA5 是绝对误差的平均，未把上确界移到纵整数 \(m\) 上。

先证把测试换成 \(e^{-Au-Bv}\) 的版本，\(A,B>0\)。对固定 \(b\ge2\)，最终 \(R_S\le X=S/b\)。在每个编号上 \(v_i(X)\le v_i(x_i)\le v_i(x_0)\)。因此把 \(x_i\) 全换到 \(X\) 的总绝对费用，按 L10 和其后两参数比较，在先送 \(S\to\infty\) 后送 \(b\to\infty\) 时为零。

对 \(X\) 的每行，先只取 \(0<u\le U_0\)，有
\[
 \frac1S\sum_{i:(m,h)} e^{-Bv_i(X)}
   =\frac{2\pi}{b}\,e^{Bb^2u/2} f_{\Omega_{h,m}}(bu,Bb/2)
        +o_{b,U_0}(1).
\]
按 LA1，误差在 \(h\) 上绝对可和且求和后仍一致趋零。注意这里的 \(B\) 是热参数。写 \(w=\sqrt{u^2+a/b^2}\)，右边主项为
\[
 4\pi\int (w+2/(Bb^2))\exp[-Ba/(2(w+u))]\,d\Omega_{h,m}(a).
\]
在 \(0<\epsilon\le u\le U_0\) 上令 \(b\to\infty\)，它一致趋于 \(\int e^{-Bv}d\nu^*_{S;m,h}\)，这里指对任意所取 \(m,S\) 的误差一致消失。理由是质量紧段上被积函数一致收敛，且乘 \(e^{-Au}\) 后两核都受
\(C_{A,B}(1+u+\sqrt a)e^{-c_{A,B}(u+\sqrt a)}\) 支配。对所有 \(m\) 一致有
\[
 \sum_h\Omega_{h,m}
       \ \le\ \sum_{d\ge1} d^{-3} S_d\omega
\]
作为测度不等式。右边带任意正热因子 \(e^{-c\sqrt a}\) 可积，从而控制质量尾，也使 \(0<u<\epsilon\) 的总费用为 \(O(\epsilon)\)，预测式在 \(u>U_0\) 的尾指数小。真实和在 \(X\) 的同一远尾由多留 \(e^{-Au/2}\) 并用 L8–L9 在 \(A/2,B\) 的总和支付。这证明两参数版本。

最后令 \(z=e^{-v}\)。函数 \(z^{t/2}g(-\log z)\) 在 \(z=0\) 处取零，对全部允许的 \(g\) 一致有界等度连续。由紧性和多项式逼近，任意给定精度只需有限多个多项式即可一致逼近这族函数。余误差由两边在 \(A=t,B=t/2\) 的总热和支付，有限多项式用 \(A=t,B=t/2+j\) 的两参数结论。于是得 LA5。

**与 [L12–L13](../physical-light112/ARITHMETIC.md) 衔接。** 两式可取 \(h=0\)，且仍允许逐序号选择上述纵长。L12 的单侧上端在 \(\epsilon\le u\le U_0\) 直接用 \(X\) 逐项上界和前述一致收敛，绝对平均式用 LA5。热参数在正紧段上的一致性取较小 \(t\)，把剩余的指数放进一致有界的 Lipschitz 测试即可。L13 对固定质量窗的端点要求照旧。事实上
\[
 \omega_0=\sum_{r\ge1}r^{-4}S_r\omega_0^{\rm prim},\qquad
 \Omega_{0,m}\le\sum_{r\ge1}r^{-3}S_r\omega_0^{\rm prim}\ll\omega_0 .
\]
末记号表示绝对连续。第一式由 Möbius 反演，两个和在紧段上有限。对端点取连续上下夹逼，右侧共同上界在其缩小邻域中趋零。实际质量和 \(4uv\) 的差在所用紧段上为 \(o(1)\)，故可在夹逼时一并吸收。下端取零的 \([0,b]\) 只需 \(b\) 无原子，因为所有质量均非负。

零行还可直接获得
\[
 \Omega_{0,m}([0,b])\ge\omega_0^{\rm prim}([0,b])
                   \ge \omega_0([0,b])/\zeta(4).
\]
这是因为第一式右边每个推前在该窗上的质量都不超过原始测度在该窗上的质量。若再加无严格初值，[第 110 轮 B1](../physical-coneaudit110/JOINT.md) 及 [第 111 轮 N33](../physical-thin111/LONG.md) 给 \(\omega_0([0,b])\asymp b\) 对充分大的 \(b\) 成立。具体在固定 \(x\) 上取 \(T=S/x\)，\(1\le u\le2\)。对固定大 \(M\) 先送 \(S\to\infty\)，B1 的闭窗下端给 \(\omega_0([0,M^2])\gtrsim M^2\)，N33 先累加 \(O(S)\) 个标记，再对稍大开窗用 L6 给反向上端。因此任取充分大的固定 \(b\)，可选同一个小 \(\delta>0\)，使 \(\Omega_{0,m}([\delta b,b])\gtrsim b\) 对每个 \(m\) 成立。用内窗 \([2\delta b,b/2]\) 并略调端点避开原子，可在每个固定正比例段内，对除 \(o(S)\) 个以外的纵整数给出 \([\delta b,b]\) 中至少 \(c S b\) 个根的下端。这里 \(b\) 先固定，未给出随 \(b\) 一致的例外比例。

## 6　有限角格与变化的实角

在 LA5 的取法下，令 \(a_i=E_i(x_i)^2-(2\pi m_i/x_i)^2\)。对 \(u>0\) 离零的紧支撑连续测试、固定 \(q\ge1\) 和任意余类 \(j\)，
\[
 \begin{split}
 \frac1{S^2}\sum_{\substack{m_i>0,\ h_i=h\\m_i\equiv j\ (q)}}
                \delta_{(u_i,a_i)}
 &\ \rightharpoonup\ 2u\,du\,d\sigma_{h;q,j}(a),\\
 \sigma_{h;q,j}
 &=\frac1q\sum_{d\mid(q,h)}\frac{c_d(j)}{d^4} S_d\omega_{h/d}\\
 &=\sum_{\substack{r\mid h\\ \gcd(r,q)\mid j}}
             \frac{(r,q)}{q r^4}S_r\omega_{h/r}^{\rm prim}.
 \end{split}                                                       \tag{LA6}
\]
这里 \((r,q)=\gcd(r,q)\)。在所需紧段，\(a_i=4u_i v_i+4x_i^2v_i^2/S^2\)，故可将 \(a_i\) 换成 \(4u_i v_i\)，再以一致 Lipschitz 逼近用 LA5。网格步长 \(2\pi/S\) 把 \(4\pi u\) 变为 \(2u\)。按每个固定 \(d\) 先取有限周期的 Riemann 和，\(\mathbf1_{m\equiv j\ (q)}c_d(m)\) 周期平均为 \(\mathbf1_{d\mid q}c_d(j)/q\)，因为每个单位频率在公差 \(q\) 上平均。用 LA4 改按 \(r\) 取平均时，\(r\mid m,\ m\equiv j\bmod q\) 的密度是 \(\mathbf1_{(r,q)\mid j}(r,q)/(qr)\)。两次尾项都由 \(\sum d^{-3}\) 控制。特别地，虽在 LA1 的 \(h=0\) 行有无穷多个分母，在任一固定有限角格上只留下 \(q\) 的约数。取 \(q=1\) 恢复 L6 的质量窗。

还可以将余类指示改为 \(e(m_i\alpha_S)\)。若 \(\alpha_S=k/d+\xi/S+o(1/S)\bmod 1\)，最简分母为 \(d\)，则 LA6 的右边改为
\[
      2u\,e^{i\xi u}du\ \mathbf1_{d\mid h}\,d^{-4}
                          d(S_d\omega_{h/d})(a),                   \tag{LA7}
\]
其中 \(d\nmid h\) 时整式取零。若对每个有理数 \(r\) 都有 \(S\|\alpha_S-r\|_{\mathbb T}\to\infty\)，则极限为零。确实先截掉统一绝对尾，每个剩余的 \(c_b(m)\) 展成单位频率和。除至多一个相消频率外，任意长度 \(O(S)\) 的连续整数段中指数和除以 \(S\) 都是 \(o(1)\)，用有限几何级数及连续测试的分段常数逼近即可。此法允许有理分母随 \(S\) 增大，但只给绝对误差，不能除以趋零的余类密度。

## 7　反查与复算

一个反向检验是取 \(\omega_0=\delta_0\)，其余行取零。此例只测试 D17 之后的积分与算术，未构造 Wilson 表。此时 \(f_{\omega_0}(p,t)=2(|p|+1/t)e^{-t|p|}\)，\(H_0(t,y)=8t^2/(t^2+y^2)^2\)。LA6 在 \(q=2\) 的偶、奇行系数分别为 \(17/32,15/32\)。若给零旁观行只留下分母一，两行都成 \(1/2\)。若 Fourier 反演漏掉频率缩放，二者会变成 \(9/16,7/16\)。反查保留 D17 的连续段和曲线项。

在项目根执行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-lightaudit112/check.py
~~~

只读，使用 Python 标准库。程序核验有限几何、核的变量代换、整数余类和零质量例。它不负责验证物理层输入、真实谱或无限极限。此处没有给原始有限格上的移动窗口结论，也没有证明无条件质量隙。
