# 两条长边和两条短边的等尺度恒等式

承接 [AVERAGE (20)–(31)](AVERAGE.md)。全部指数和对数以自然底计。
本页证明
\[
 \boxed{\quad b\longrightarrow0,\quad
 \liminf_{X\to\infty}
 \frac{I(X)}{\max\{-\log\sup_{y\ge X-\log2} b(y),\,
                          -(17/48)\log b(X)\}}
            <0.750002
 \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .\quad}           \tag{32}
\]
在 \(b\) 有有限零点时直接用 [伸盒 (20)](../physical-seed89/THREE.md)。
正压力时，若没有共同正隙，由 [FRONTIER (R7) 前的两个必要下端及其证明](../physical-superlinear90/FRONTIER.md)
知分母趋于无穷且至多 \(\log K_1(X)+O(1)\le\Lambda(X)+O(1)\)。
因此只要推出 [AVERAGE (20)](AVERAGE.md) 的 \(c>0.750002\) 即可。
同理更直接的充分条件是 \(b\to0\) 且 \(\liminf I(X)/(1+\Lambda(X))<0.750002\)。
\(\Lambda\) 有界时无共同隙已与 [伸盒 (21)](../physical-seed89/THREE.md) 矛盾。
例如 \(b(x)\le x^{-1+o(1)}\) 且 \(\liminf I(X)/\log X<0.750002\) 即足够。
真实的上端还没有证明。

## 1　四个相同偏导关系只需用到一阶

取 \(q=6/5,\ w=1/q=5/6\)。
记 \(f(a)=J(a,1,1,1)=\tfrac34(a-1)+R(a)\)。
在 \((a,1,1,1)\)，由后三轴对称和 [AVERAGE (30)](AVERAGE.md) 的同比变化，
第二根边的偏导数是 \(1-a f'(a)/3\)。
记 \(r_a=\int k_a(v)\,d\mu_a(v)\)。
先只伸长一条边，再用第二条边的非负 Taylor 余项，
\[
 \begin{split}
 J(a,a,1,1)&= f(a)+(a-1)(1-a f'(a)/3)+r_a\\
   &=V(a)+T(a)+r_a,\\
 V(a)&=2a-\tfrac74-\tfrac14a^2,\qquad
 T(a)=R(a)-a(a-1)R'(a)/3 .
 \end{split}
\]
两条长边和两条短边交换后仍在同一条射线上，因此
\(J(q,q,1,1)=3\log q+J(w,w,1,1)\)。
整理得
\[
 D_q:=3\log q-2(q-w)+\tfrac14(q^2-w^2)
       =T(q)-T(w)+r_q-r_w>20.22\cdot10^{-6}.                     \tag{33}
\]
左端数值可用 \(\log(6/5)=2\sum_{j\ge0}11^{-2j-1}/(2j+1)\) 的前四项下控。
当 \(q\) 接近一时，抵消直至 \((\log q)^5\) 阶。这是四轴同时有长边、短边的效果。

## 2　一个逐能量的实变量上端

记
\[
 d_a(u)=k_a(u)-\tfrac13 a(a-1)u(e^{-u}-e^{-au}),\qquad z=3/25.
\]
由 (27) 的同一分位参数，(33) 右端删去 \(-r_w\) 后只需下列逐点上端：
\[
 \boxed{\quad
 d_q(u)-d_w(u)+k_q(v)
 \le 7.8\,u e^{-u}+10^{-8} k_z(u),\qquad u>0,\quad wu\le v\le qu .
 \quad}                                                         \tag{34}
\]

**小于等于 10。** 由 \(k_q(u)\le(q-1)u e^{-u}\)、
\(d_q(u)\le k_q(u)\)、\(-d_w(u)\le w(1-w)u e^{-wu}/3\)
和 \(k_q(v)\le(q-1)q u e^{-wu}\)，左端除以 \(u e^{-u}\)
至多 \(1/5+(5/108+6/25)e^{10/6}<2\)。

**大于等于 10。** 对 \(v\ge wu\ge25/3\)，
\(e^v\partial_v k_q(v)=q(1-e^{-(q-1)v})-(q-1)v<0\)，可用 \(v=wu\)。
代入后左端除以 \(u e^{-u}\) 正好等于
\[
 \left(\frac1u+\frac{2}{25}\right)e^{-u/5}
    +\frac1u+\frac{3}{25}+\frac{13}{108}
    +f_0(u),
 \qquad f_0(u)=\left(\frac{23}{108}-\frac2u\right)e^{u/6}.
\]
前三组常数和指数项（除 \(f_0\) 外）合计小于 \(0.366\)。
令 \(g_0(u)=e^{22u/25}/u,\ U_*=51/2\)，
\[
 \theta=\frac{(\log f_0)'(U_*)}{(\log g_0)'(U_*)}
 =\frac{1/6+2/[U_*(23U_*/108-2)]}{22/25-1/U_*}.
\]
因 \(\log f_0\) 严格凹、\(\log g_0\) 严格凸、\(0<\theta<1\)，
在 \(U_*\) 取切线再用加权算术几何均值得
\[
 f_0(u)\le f_0(U_*)\,[g_0(u)/g_0(U_*)]^\theta
 \le (1-\theta)f_0(U_*)+
       \theta f_0(U_*)g_0(u)/g_0(U_*)
 \le 7.31+10^{-8}g_0(u).
\]
最后一步只用 \(e^{17/4}<70.106\) 和 \(e^{561/25}>5.56\cdot10^9\)。
又 \(g_0(u)=k_z(u)/(u e^{-u})+1/u+22/25\)，于是得 (34)。

## 3　回代

若 \(c\le0.750002\)，则 (29) 给 \(m\le2\cdot10^{-6}\)。
由 (31) 在 \(z=3/25\) 有 \(R(z)<434\)，甚至可直接删去负的对数项后稍放宽到 435。
故 (33),(34) 给
\[
 20.22\cdot10^{-6}
  <D_q\le7.8 m+10^{-8}R(z)<19.95\cdot10^{-6},
\]
矛盾。由此得 (32)。若只想应用到
\(\liminf I(X)/(1+\Lambda(X))\)，整项证明没有使用动量标记或第 90 轮的高阶放大；
在 (32) 中保留分母的第二项时，才调用该轮的 \(17/16\)。
