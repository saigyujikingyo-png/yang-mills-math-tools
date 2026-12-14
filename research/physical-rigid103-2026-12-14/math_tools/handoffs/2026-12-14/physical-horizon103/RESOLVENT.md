# 一维预解算子平方函数的支撑集估计

圆的 Haar 测度归一为一，空间导数记作撇，所有平方函数均在整条正时间轴积分。设实函数 \(g\in L^2\)，记 \(V(g)=\|g-\bar g\|_2^2\) 和
\[
 Q_s=(1-s^2\partial_x^2)^{-1},\quad
 u_s=Q_s g,\quad v_s=Q_s|g|,\quad
 d_s=s u_s',\quad w_s=s v_s',\quad
 B g=\left(\int |d_s|^2\,\frac{ds}{s}\right)^{1/2},
 \qquad Dg=\sqrt2\,Bg.
\]
用 \(S\) 表示 [原稿 (T4)](../physical-flataudit103/TRIANGLE.md) 的 Poisson 水平平方函数。本文要证
\[
\begin{array}{lll}
 \operatorname{supp} g\subset G,\quad g\ge0
 &\Longrightarrow& V(g)\le7\,300\,000\int_G(Bg)^2,\\
 \operatorname{supp} g\subset G,\quad g\ \text{实}
 &\Longrightarrow& V(g)\le 2\cdot10^{14}\int_G(Bg)^2,\\
 && (Bg)^2\le\tfrac52(Sg)^2\quad\text{几乎处处}.
\end{array}                                                     \tag{H1}
\]
此处支撑在 \(G\) 上只要求在 \(G^c\) 几乎处处为零。特别地，(T5) 对有符号实函数可取 \(5\cdot10^{14}\)。对非负 \(f\in L^2\)，还有
\[
 \boxed{\quad
 V(f)\le 7\,304\,000\int\min(f^2,(Df)^2),\qquad
 V(f)\le21\,904\,000\int\min(f^2,(Sf)^2).
 \quad}                                                         \tag{H2}
\]
第一式用于有限群插值，第二式直接给原 (T4)。数值只是便于逐步复算的上界。

## 1　用输入本身作权

排除 \(g=0\)。实线卷积核 \(e^{-|x|/s}/(2s)\) 作用在周期提升上，给 \(v>0\) 和
\(|d|,|w|,|u|\le v\)。用 \(d\mu=dx\,ds/s\)，Parseval 给
\[
 \int d^2\,d\mu=V(g)/2,\qquad
 \int |Q_s d_s|^2\,d\mu=V(g)/6.                                 \tag{H3}
\]
把 \(d\) 换成 \(w\) 时相应方差为 \(V(|g|)\le V(g)\)。令
\(M_j=\int (|g|/v)^j d^2\,d\mu\)。

若 \(g\ge0\)，则 \(v=u,w=d\)。利用 \(g=u-sd'\)，在每个固定 \(s\) 上分部积分，
\[
 \int(g/v)d^2\,dx=\int(d^2-d^4/(3v^2))\,dx
 \ \ge\ \tfrac23\int d^2\,dx.
\]
故 \(M_1\ge V(g)/3\)。下面两段只供有符号版本使用。

对一般实 \(g\) 置 \(a=u/v\)。同一分部积分给
\[
 \int (|g|/v)d^2\,dx\ \ge\ \int (gu/v^2)d^2\,dx
 = \int d^2\left(a^2+\frac{d^2}{3v^2}-\frac{2awd}{3v^2}\right)\,dx
 \ \ge\ \tfrac23\int a^2d^2\,dx .
\]
第一步用了 \(|u|\le v\)，末步对 \(d/v-aw/v\) 配方。为防正负抵消，取
\(\varepsilon=1/8,\ E_s=\{|u_s|>\varepsilon v_s\}\)，并令
\(F(s)=\int (|u_s|-\varepsilon v_s)_+^2\,dx\)。
由 \(s\partial_s Q_s=2s^2\partial_x^2 Q_s^2\)，以 \(\sigma=\operatorname{sgn}u_s\) 记
\[
  -sF'(s)=4\int_{E_s}(d-\varepsilon\sigma w)
                  (Q_sd-\varepsilon\sigma Q_sw)\,dx.
\]
可把被积函数原型写成 \((u-\varepsilon v)_+^2+(-u-\varepsilon v)_+^2\) 后使用一阶链式法则。固定正 \(s\) 时预解算子把 \(L^2\) 送入 \(H^2\)，上述分部积分均有效。

两端之差 \(F(0+)-F(\infty)\ge(1-\varepsilon)^2 V(g)\)，因为
\((|\bar g|-\varepsilon\overline{|g|})_+\le(1-\varepsilon)|\bar g|\)。
积分后用 (H3) 及 Cauchy 不等式，得
\[
 \|1_{E_s}d_s\|_{L^2(d\mu)}
 \ge \left(\frac{(1-\varepsilon)^2\sqrt6}{4(1+\varepsilon)}
                    -\frac{\varepsilon}{\sqrt2}\right)\sqrt{V(g)}
 \ge \frac8{25}\sqrt{V(g)}.
\]
所以有符号情形 \(M_1\ge \tfrac23\varepsilon^2(8/25)^2 V(g)\ge V(g)/1000\)。

## 2　热方程的带权能量

固定 \(p=7/4,\ r=2-p=1/4,\ q=2/p=8/7\)。本节 \(H_t=e^{t\partial_x^2}\) 是热半群，写
\[
 U=H_tg,\quad W=H_t|g|,\quad h=H_t|g|^p,\quad
 L=\iint h W^{-p}(W')^2\,dx\,dt,\quad
 J=\iint h^{q-2}(h')^2\,dx\,dt.
\]
要求的是
\[
 \iint h W^{-p}(U')^2\,dx\,dt
 \le
 \begin{cases}32V(g),&g\ge0,\\400V(g),&g\ \text{实}.\end{cases}  \tag{H4}
\]

令 \(A=\|g\|_2^2-(\overline{|g|^p})^q\in[0,V(g)]\)。对 \(\int h^q\) 求导可得
\(J=A/[q(q-1)]=49A/8\)。另一方面
\[
 \frac d{dt}\int h W^r\,dx
   = r(1-r)\int h W^{-p}(W')^2\,dx
       -2r\int h' W^{r-1}W'\,dx .
\]
其初值为 \(\|g\|_2^2\)，末值至多为 \((\overline{|g|^p})^q\)。
因 \(W^p\le h\)，有 \(W^r/h\le h^{q-2}\)。由 Cauchy 不等式得到
\[
   (3/16)L+A\le \tfrac12\sqrt{JL},\qquad L\le32A.
\]
这已给非负版本。求导和积分可先在 \([\eta,T]\) 上进行。各边界项由 Hölder 和半群收缩有界，因而上述二次不等式先使截断的 \(L\) 一致有界，再送 \(\eta\downarrow0,\ T\uparrow\infty\)。初端收敛用 \(h\to |g|^p\) 于 \(L^q\) 和 \(W\to |g|\) 于 \(L^2\)。

有符号时令 \(b=U/W,\ Z=U'-bW',\ X=\iint h W^{-p}Z^2\,dx\,dt\)。
对 \(\int hU^2 W^{-p}\) 求导得到
\[
 -\int h W^{-p}
   \left[2Z^2-4(p-1)bZW'-r(p-1)b^2(W')^2\right]dx
 -2\int h'W^{r-1}\left[2bZ+r b^2 W'\right]dx.
\]
初值减末值至多为 \(V(g)\)，因为末值至少是 \(\bar g^2\)。
初端收敛可用 \(0\le hU^2W^{-p}\le h W^r\) 及上段的 \(L^1\) 收敛。
由 \(|b|\le1\) 及相同的截断法，
\[
 2X\le V(g)+3\sqrt{XL}+\tfrac3{16}L+4\sqrt{XJ}
                  +\tfrac12\sqrt{LJ}
 \le14V(g)+19\sqrt{2X V(g)} .
\]
所以 \(X\le196V(g)\)。由 \(\sqrt X+\sqrt L\le20\sqrt{V(g)}\) 得 (H4)。

## 3　去掉热平滑并回到预解算子

先把 (H4) 的 \(h\) 换成 \(|g|^p\)。令 \(a=1/10<r\)，在实线上记
\(k_t(z)=e^{-z^2/(4t)}/\sqrt{4\pi t}\)。两个时间的核逐点比较给
\[
 W_t(x-z)\le\sqrt{1+a}\,e^{z^2/(4at)}W_{(1+a)t}(x).
\]
这是对周期提升的 \(|g|\) 用同一积分变量配方得到的。对
\(U'_{(1+a)t}=k_{at}*U'_t\) 用 Cauchy 不等式，一因子吸收
\(k_t W_t^{-p}(U'_t)^2\)，另一因子用上式，得到
\[
 W_{(1+a)t}^{-p}|U'_{(1+a)t}|^2
 \le\frac{(1+a)^{p/2}}{\sqrt{a(r-a)}}\,
                 H_t(W_t^{-p}|U'_t|^2).
\]
这里用到
\(\int_{\mathbb R} k_{at}^2 k_t^{-1} e^{p z^2/(4at)}\,dz=1/\sqrt{a(r-a)}\)。
乘 \(|g(x)|^p\) 积分，右边把 \(H_t\) 移给该权。改换时间变量后
\[
   \iint |g|^p W^{-p}|U'|^2\,dx\,dt
       \le10\iint h W^{-p}|U'|^2\,dx\,dt ,                       \tag{H5}
\]
因为 \((1+a)^{1+p/2}/\sqrt{a(r-a)}<10\)。

再用 \(Q_s=\int_0^\infty e^{-y}H_{ys^2}\,dy\)。指数核与高斯核的比在
\(|x|=2ys\) 取最小值，故
\[
  v_s\ge\sqrt{\pi y}\,e^{-y}W_{ys^2}.
\]
对 \(s u_s'\) 用上述积分表示，对非负函数使用这个下界，并在 \(L^2(d\mu)\) 用 Minkowski 不等式。令 \(t=ys^2\) 后有
\[
 M_p^{1/2}\le
 \frac{\pi^{-p/4}}{\sqrt2}
 \left(\int_0^\infty e^{-ry/2}y^{-1/2-p/4}\,dy\right)
 \left(\iint |g|^p W^{-p}|U'|^2\,dx\,dt\right)^{1/2}.
\]
导数的积分表示可先在 \(L^2(dx)\) 内求导，因
\(s\|\partial_x H_{ys^2}\|_{2\to2}=O(y^{-1/2})\)。
括号内的一维积分为 \(8^{1/16}\Gamma(1/16)\)。用
\(\Gamma(1/16)=16\Gamma(17/16)\le16\)，末步等价于均值一的指数分布对凹函数 \(y^{1/16}\) 的 Jensen 不等式。于是前因子平方至多为
\(128(8/\pi^7)^{1/8}<64\)。合并 (H4)、(H5)，得到
\[
 M_p\le
 \begin{cases}
   20480\,V(g), &g\ge0,\\
   256000\,V(g), &g\ \text{实}.
 \end{cases}                                                     \tag{H6}
\]

若 \(g=0\) 于 \(G^c\)，Hölder 给
\(M_1^p\le M_p(\int_G(Bg)^2)^{p-1}\)。代入第一节和 (H6)，(H1) 前两式所需常数分别至多为
\[
    3^{7/3}20480^{4/3}<7\,300\,000,\qquad
    1000^{7/3}256000^{4/3}<2\cdot10^{14}.
\]

## 4　回到 Poisson 水平导数

先取三角多项式，写 \(P_t=e^{-t|\partial|}\)，\(z(t)=t\partial_x P_tg(x)\)，固定 \(x\)。
由 \(\int_0^\infty e^{-a y}\sin y\,dy=(1+a^2)^{-1}\)，有
\[
 d_s(x)=\int_0^\infty\sin(t/s)\,z(t)\,\frac{dt}{t}.
\]
置 \(b=1/s\)，在平方范数积分 \(db/b\) 中先加 \(e^{-\eta b}\)，\(\eta>0\)。
此时可展开平方再交换积分，所得核为
\[
 \int_0^\infty e^{-\eta b}\sin(bt)\sin(bw)\frac{db}{b}
 =\frac14\log\frac{\eta^2+(t+w)^2}{\eta^2+(t-w)^2}
 \le\frac12\log\frac{t+w}{|t-w|}.
\]
左边的等式可对 \(w\) 求导后从零积分。把上界按 \(dw/w\) 积分，在 \(t\) 处分段并展开对数，得
\[
 2\sum_{j\ge0}(2j+1)^{-2}\le2+2\sum_{j\ge1}\frac1{4j(j+1)}
 =5/2.
\]
由核对称及 \(2|z(t)z(w)|\le|z(t)|^2+|z(w)|^2\)，送 \(\eta\downarrow0\) 得 (H1) 第三式。对一般 \(L^2\) 输入，两平方函数均连续映到 \(L^2(dx)\)，取三角逼近的共同几乎处处收敛子列即可。

最后对 \(T=D\) 或 \(S\)，设 \(G=\{Tf\le f\}\)，\(g=f1_G,\ b=f-g\)，\(A=\int_G(Tf)^2,\ B_0=\|b\|_2^2\)。令 \(C_0=7\,300\,000\)。由 (H3)、(H1) 及三角不等式
\[
 \sqrt{V(f)}
 \le\sqrt{C_0}\left(c_T\sqrt A+\sqrt{B_0/2}\right)+\sqrt{B_0},
 \qquad c_D^2=1/2,\quad c_S^2=5/2.
\]
再用一次 Cauchy 不等式，系数为
\(C_0 c_T^2+(1+\sqrt{C_0/2})^2\)，即得 (H2)。
