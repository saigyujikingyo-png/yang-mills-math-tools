# 所有零频原子都消失时，近零正能量的一阶和一致有界

使用[本轮 (1)](README.md)。\(\mathscr G\) 表示同一张第二层 Wilson 实表沿 \(n\to\infty\) 的一个非空剩余聚点族，连同所需的整数平移热权。要求该族对每个固定整数层移封闭，即每张表可连同平移后的聚点一起实现，平移后的表仍在族内。每张 \(G\in\mathscr G\) 均减到同一列的 \(h_n\)。本页额外假设
\[
                   A_G(t,x,z)=0 \quad\text{对族内全部聚点和正形状}.     \tag{26}
\]
例如全尾 \(X_n b_n^2\to0\) 时可取全部聚点，见[本轮 (5)](README.md)。一般也可取全部满足 \(A_G\equiv0\) 的聚点，只要它们非空。事实上层移 \(r=2^k\) 后 \(G'(L;S)=G(r L;r S)-\Delta\)，其中 \(\Delta\) 为常数，故 \(A_{G'}(S)=r^2 A_G(r S)\)。这一族自动满足层移要求，证明 (27) 时不需要先知道该族在紧盒收敛下闭合。

对空间 \(S\) 写 \(\mathcal E_G(S)\) 为 \(-G'''(t;S)\) 确定的正能量多重集。则在任一正紧空间盒 \(I\)，
\[
 \boxed{\quad
 \sup_{G\in\mathscr G,\ S\in I}\sum_{E\in\mathcal E_G(S),\ E<1} E<\infty,\qquad
 \sup_{G\in\mathscr G,\ S\in I,\ L\ge1}\frac{|G(L;S)|}{L}<\infty .
 \quad}                                                           \tag{27}
\]
这排除了[ATOM (23)](../physical-dilate106/ATOM.md) 在此分支中给出的无穷长度系数。该和只计正极限能量。本页没有把它换成有限 \(n\) 下所有 \(|a_n-w_i|\) 的一阶和。

## 1　若一阶和无界，取出共同的伸长幂次

令 \({\bf1}=(1,1,1)\)、\(f(v)=e^{-v}-1+v\)，取
\[
 U_G(L;S)=G(1+L;S)-G(1;S)-L\partial_tG(1;S)
          =\sum_{E\in\mathcal E_G(S)} e^{-E} f(LE).
\]
这里用 (26)，积分二阶导数。因为 \(f\) 凸且 \(f''\) 非增，\(r\ge1\) 时
\[
                 r U_G(L;S)\le U_G(rL;S)\le r^2U_G(L;S).           \tag{28}
\]
把一根空间轴伸长 \(r\) 得到 \(S'\)，则
\[
 U_G(L/r;S)-C L \ \le\ U_G(L;S')\ \le\ U_G(rL;S)+C L.              \tag{29}
\]
确实[等面积配对 §1](../physical-dilate106/AREA.md) 的有限正能窗论证对任一实伸长 \(r\) 可用。短端 \(\tau>0\) 先固定，取 \(n\) 极限后令 \(\tau\downarrow0\)，配对两端正能量 \(E,E'\) 满足 \(E/r\le E'\le rE\)。靠近零时将 \(e^{-E'}\) 换成 \(e^{-E}\) 的误差至多 \(C_r E\)，再用 \(f(LE')\le rLE\)。高端用 \(C_r L E e^{-E/r}\)，两段总和由固定正时间的二阶和控制。常数可对 \(G\) 和给定紧形状统一。(29) 也适用于缩短，用同一个 \(r\)。在 \(L\ge1\) 时
\[
                     G(L;S)=U_G(L;S)+O_S(L)
\]
一致于 \(G\)，由导数在 \(1\) 的紧盒界及二阶导数非增得到。

设 \(N(L)=\sup_{G\in\mathscr G}U_G(L;{\bf1})\)。若 \(N(L)/L\) 有界，由 \(f(LE)/L\uparrow E\)、单调收敛及 (29) 即得 (27)。反设无界，按 (28) 此比值趋于无穷。取
\[
      p=\limsup_{L\to\infty}\frac{\log N(L)}{\log L}\in[1,2].
\]
以下用一族正的加权平均，避免假设上确界总由同一张表达到。令 \(\epsilon_j\downarrow0\)，\(R_j\to\infty\)，记
\[
 \begin{split}
   w_j(L)&=\exp[-\epsilon_j|\log(L/R_j)|],\\
   T_j&=\sup_{G\in\mathscr G}\int_1^\infty U_G(L;{\bf1})w_j(L)L^{-p}\,\frac{dL}{L},\\
   [g]_j&=T_j^{-1}\int_1^\infty g(L)w_j(L)L^{-p}\,\frac{dL}{L}.
 \end{split}                                                       \tag{30}
\]
每个 \(T_j\) 有限，由 \(p\) 的上极限定义。可使 \([L]_j\to0\)。

* 当 \(p>1\)，取 \(\epsilon_j<(p-1)/2\)，使 \(N(R_j)\ge R_j^{p-\epsilon_j/2}\) 且 \(\epsilon_j\log R_j\to\infty\)。在 \([R_j,2R_j]\) 上只需在左端接近上确界的一张表，故 \(T_j\ge c R_j^{-\epsilon_j/2}\)，而未除 \(T_j\) 的一次项积分至多 \(C_p R_j^{-\epsilon_j}\)。
* 当 \(p=1\)，取 \(N(R_j)/R_j\ge\epsilon_j^{-2}\)，则 \(T_j\ge c\epsilon_j^{-2}\)，未除的积分至多 \(2/\epsilon_j\)。

若 \([|g_j|]_j=O(1)\) 且 \(g_j\) 在正紧段一致有界，对每个固定 \(s>0\) 有
\[
                       [g_j(sL)]_j=s^p[g_j(L)]_j+o(1).             \tag{31}
\]
换元后权的倍率夹在 \(e^{\pm\epsilon_j|\log s|}\) 之间。下端移动只涉及固定紧段，可用 \([L]_j\to0\)。这一步不要求任何增长函数有正则变化极限。

## 2　得到的三轴函数受到相反的伸缩界

每个 \(j\) 取 \([U_{G_j}(L;{\bf1})]_j\ge1-1/j\) 的 \(G_j\)。由 (29)–(31)，任一固定正紧形状上 \([|G_j(L;S)|]_j=O(1)\)。取子列得
\[
             a(t,x,z)=\lim_j [G_j(L;t,x,z)]_j,\qquad a(1,1,1)=1 .
\]
形状只需正有理数及下面的整数倍数。一般实数也可由逐轴凸性和内盒割线界恢复。该函数非负、对称，且
\[
     r^{-p}a(t,x,z)\le a(rt,x,z)\le r^p a(t,x,z)\quad(r\ge1),
     \qquad a(r,r,r)\le r^{-p}\quad(r\in 2^{\mathbb Z}).             \tag{32}
\]
双向界由 (29)、(31) 得到。末项使用族内全部聚点的上确界。固定 \(r=2^k\) 后，对每个 \(G_j\) 均有 \(G_j(L;r,r,r)=G'_j(L/r;{\bf1})+\Delta_j\)，其中 \(G'_j\) 是原来实现 \(G_j\) 的尺度列平移 \(k\) 层所得的某张聚点，\(|\Delta_j|\le C|k|\)。用 (30) 和 (31) 即得。

因 \(a/x^p\) 关于 \(x\) 非增，
\[
       b(t,z)=\lim_{x\to\infty}\frac{a(t,x,z)}{x^p},\qquad
       e(t)=\lim_{z\to\infty}\frac{b(t,z)}{z^p}
\]
均存在。\(b,e\) 继承 (32) 的双向界。特别地，对 \(r=2^k\ge1\)，
\[
             r^{-p}e(1)\le e(r)\le r^{-2p}a(r,r,r)\le r^{-3p}.
\]
故 \(e\equiv0\)。这是本页使用正极限谱逐根下界之处。对 (7) 中未经消去的零点原子不能直接套用 (29)。

## 3　联合接缝保证两种非负权都留下来

记 \(H_L^\theta(t;x,L,z)\) 为沿长轴 \(L\) 的极限亏量，\(H_x^\beta\) 则沿 \(x\) 轴。每次读数均取自 \(G_j\) 所在的同一张标记聚点，不同的 \(j\) 不需有共同标号。由[三角比较 (T9)](../physical-flataudit103/TRIANGLE.md)，非零标记热权的 (30) 平均在固定正紧形状有界，因为它至多为 \(G_j\) 的三个固定温度值的线性组合乘一个绝对常数。对所需有理形状和角再共同提取。由换轴及 (31)，
\[
  d_q(t,x,z)=\lim_j[H_L^{1/q}(t;x,L,z)]_j
              =a(t,x,z)-q^{-p}a(qt,x,z).
\]
右侧的余缝在固定空间 \((qt,x,z)\) 以 \(L/q\) 为时间，动量下端及短时间热权上端对聚点统一，故由 \([L]_j\to0\) 消去。令
\[
       d(t,x,z)=\lim_{q\to\infty}d_q(t,x,z)=a(t,x,z)-t^p b(x,z),
       \qquad m_\beta(t,x,z)=\lim_j [H_x^\beta(t;x,L,z)]_j .
\]
可以只让 \(q\) 取四的倍数。对 \(\beta=1/2,1/4\) 有
\[
       t^p d,\qquad t^p m_\beta,\qquad t^p(2d-m_\beta)
                        \quad\text{均非负，随 }t\text{ 非增}.      \tag{33}
\]
前两个用[本轮 (9)](README.md)，因为 \(T(rt;x,rL,z)\le T(t;x,L,z)\) 再用 (31) 就给所需倍率。第三个要保留联合缝。

具体地，对 \(q\beta\in\mathbb Z\)，让时间周期为
\((t,L/q,\pm\beta x)\)，空间周期沿 \(L,x\)。改用 \(L\) 轴作时间，旧时间周期走 \(L/q\)，其余空间有纯 \(qt\) 周期，因为旧时间的 \(q\) 倍可扣去 \(L\) 和整圈的 \(x\) 周期。两种号在新表中都有同一空间 \((qt,x,z)\) 和对应的真实余缝。分别减去 \(\beta=0\) 的读数并平均，得到
\[
 \lim_j\Big[\sum_i e^{-tE_i}
          \cos(2\pi m_{i,L}/q)(1-\cos(2\pi m_{i,x}\beta))\Big]_j=0.
\]
这里的和只涉及非零标记，右端仍由新时间的指数尾给出。原格可先对齐每个固定分母。这是[联合半缝](../../2026-12-13/physical-shear86/CUBE.md) 的同一格基。于是带权
\[
               (1-\cos(2\pi m_{i,L}/q))(1+\cos(2\pi m_{i,x}\beta))
\]
的热和在 (30) 的极限恰为 \(2d_q-m_\beta\)。该权逐项非负，可再用 (9) 和 (31)。最后送 \(q\to\infty\) 即得 (33)。没有用全体非零动量热权的极限恰等于 \(d\) 这一更强说法。

## 4　对 \(1\le p\le2\) 同时收缩

固定 \(z\) 并省略。令
\[
 F(t)=t^p b(t,z),\quad D(t)=d(t,t,z),\quad
 P(t,x)=(t/x)^p d(t,x,z),\qquad Q_q(t,x)=(t/x)^p m_{1/q}(t,x,z).
\]
由 \(e=0\) 和 (33) 除以 \(x^p\) 后送 \(x\to\infty\)，\(F\) 非增。各 \(P,Q_q,2P-Q_q\) 沿 \(t\) 非负非增。交换轴并用[本轮 §3](README.md) 的同一换基得到
\[
 \begin{split}
 P(t,x)&=F(t)-(t/x)^{2p}F(x)+(t/x)^{2p}P(x,t),\\
 D(rt)&\le F(t)+r^{-2p}D(t),\\
 |Q_q(t,x)-F(t)+q^{-2p}F(qt)|
 &\le(t/x)^{2p}[D(t)+q^{2p}D(qt)]\quad(x\ge q^2t,\ q=2,4),\\
                     Q_4(s,4s)&\le Q_2(s,4s).
 \end{split}
\]
末行在每个长轴值处先作真实斜切，再用 (30) 平均。设 \(a_0=2^{2p}\in[4,16]\)，取 \(s=8t,\ x=4s\)。仍由 \(Q_4(t,x)-Q_2(t,x)\le2[P(t,x)-P(s,x)]\)，整理得
\[
 (2a_0^2+a_0-3)F(8t)
 \le [2a_0^2+(a_0+a_0^2)/a_0^3]F(t)+6a_0^{-3}D(t).
\]
有 \((a_0+a_0^2)/a_0^3\le5/16\) 及 \(2a_0^2+a_0-3\le41(a_0-3)\)，后式只需在端点核对凸二次式。因此
\[
             F(8t)+D(8t)/200\le(99/100)[F(t)+D(t)/200].             \tag{34}
\]
右边 \(F\) 的所需系数至多 \(1-11/(16\cdot41)+1/200\)，\(D\) 的系数至多 \(6/(64\cdot33)+1/(64\cdot200)\)。

写回 \(F_z,D_z\)。对 \(z_k=8^{-k}\)，有
\[
 0\le b(1,1)\le z_k^p F_{z_k}(1)
 \le(99/100)^k z_k^p[F_{z_k}(z_k)+D_{z_k}(z_k)/200]
 \le 2(99/100)^k .
\]
第一处上界来自 \(t^p z^p b(t,z)\) 逐坐标非增，末处用 (32) 和
\(z_k^p b(z_k,z_k)\le a(z_k,z_k,z_k)\)。故 \(b(1,1)=0\)，双向界给 \(b\equiv0\)。于是 (33) 的 \(d=a\)，三根轴各自使用得到
\[
                  1=a(1,1,1)\le r^{3p}a(r,r,r)\le r^{2p}
                                  \quad (r=1/2).
\]
矛盾，(27) 得证。整个过程先在每张已取完物理限序的聚点表上固定实形状，再用 (30) 的正权。不同 \(G_j\) 从未在生成同一步的两个谱里混用。

