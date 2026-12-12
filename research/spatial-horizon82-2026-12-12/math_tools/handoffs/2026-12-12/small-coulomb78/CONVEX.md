# 原格扭角势在抛物坐标下的凸性

令 \(m=L_i\ge4\)，其余两个周期也为至少四的整数。用 [第 76 轮 SHAPE](../small-coulomb76/SHAPE.md) 的单色势 \(\Phi_i(\theta)\)，角取 \(0\le\theta\le2\pi\)，设
\[
       Y=\theta(2\pi-\theta),\qquad
                \Phi_i(\theta)=G_i(Y),\qquad 0\le Y\le\pi^2 .
\]
则 \(G_i\) 严格递增且严格凸。更具体地，在开区间上
\[
   G_i'(0+)=\frac1{2\pi m},\qquad
     G_i''(Y)\ \ge\ \frac1{400\pi^3 m^3}.                          \tag{C8}
\]
这里不要求长宽比固定。该下端已经可由横向零动量一个通道给出。对其他通道，下面证明各自对二阶导数作正贡献。

## 1　单个横动量和一份精确零积分

记横向 Laplace 本征值为 \(a\ge0\)，使用 [SHAPE (P3)](../small-coulomb76/SHAPE.md) 中的一维乘积。该通道对 \(\Phi_i\) 的贡献为
\[
 \frac1\pi\int_0^\pi
   \log\frac{\cosh r_a(u)-\cos\theta}{\cosh r_a(u)-1}\,du,\qquad
 r_a(u)=m\operatorname{arcosh}(1+a/2+1-\cos u).
                                                                    \tag{C9}
\]
在 \(0<\theta<\pi\) 上逐点求导，紧子区间上的导数有可积支配。令
\[
 \varphi=\pi-\theta,\qquad z=\cos\varphi,\qquad
 c=\frac{\varphi-\sin\varphi\cos\varphi}
             {\sin\varphi-\varphi\cos\varphi},
 \qquad K(r)=\frac{\cosh r-c}{(\cosh r+z)^2}.
\]
对被积对数取两次 \(Y\) 导数，恰得
\[
             \frac{\sin\varphi-\varphi\cos\varphi}{4\varphi^3} K(r_a(u)).
                                                                    \tag{C10}
\]
前因子至少 \(1/(4\pi^2)\)。事实上
\((\sin\varphi-\varphi\cos\varphi)/\varphi^3
=\int_0^1 v^2\,\sin(v\varphi)/(v\varphi)\,dv\)，其最小值在 \(\pi\)。
有 \(1\le c\le2\)。第一式等价于
\((1+\cos\varphi)(\varphi-\sin\varphi)\ge0\)。
第二式的分子之差在零点归零，导数为
\(2\sin\varphi(\varphi-\sin\varphi)\ge0\)。

置 \(r_c=\operatorname{arcosh}c\le\operatorname{arcosh}2<4/3\)。
\(K\) 在 \([0,r_c]\) 上非正且递增，之后非负。递增性可对 \(\cosh r\) 求导，分子为 \(2c+z-\cosh r>0\)。另有
\[
                 \int_0^\infty K(r)\,dr=0 .                       \tag{C11}
\]
确实，令 \(v=\tanh(r/2)\) 得
\(\int_0^\infty(\cosh r+z)^{-1}dr=\varphi/\sin\varphi\)。再对 \(z\) 求导，得到
\(\int_0^\infty(\cosh r+z)^{-2}dr
   =(\sin\varphi-\varphi\cos\varphi)/\sin^3\varphi\)。
乘 \(c+z\) 后两式相等。

## 2　原格测度补足截掉的正尾

考察 \(m\int_0^\pi K(r_a(u))du\)。若 \(r_a(0)\ge r_c\)，则该量严格正。其余情况 \(r_a(0)<r_c\) 下，逐点有
\[
        \min(K(r_a(u)),0)\ \ge\ \min(K(r_0(u)),0)
\]
其中 \(r_0(u)\) 在本页专指 \(a=0\) 的函数。负部由此可统一比较到零横动量。

作变量代换 \(v=r/m,\ r=r_a(u)\)。在开区间内
\[
  m\frac{du}{dr}=\frac{\sinh v}{\sin u}\ge H(v),\qquad
 H(v)=
 \begin{cases}
 \cosh(v/2)/\sqrt{1-\sinh^2(v/2)},& 0\le v\le\operatorname{arcosh}2,\\
 \sinh v,&v\ge\operatorname{arcosh}2.
 \end{cases}                                                       \tag{C12}
\]
确实在第一段有 \(\cos u=2+a/2-\cosh v\ge2-\cosh v\ge0\)，故 \(\sin u\) 在 \(a=0\) 时最大。第二段用 \(\sin u\le1\)。第一段对 \(a=0\) 精确，特别覆盖整段 \(K<0\)。所有 \(a\) 的上端 \(r_a(\pi)\) 都至少
\(R=2m\operatorname{arsinh}1>7\)。故
\[
        m\int_0^\pi K(r_a(u))\,du
         \ \ge\ \int_0^R K(r) H(r/m)\,dr .                         \tag{C13}
\]

函数 \(H\) 连续递增，且
\[
        H(v)\ge1+v^2/4,\qquad D=H(r_c/m)\le1+\frac1{2m^2}.
\]
首式在第一段由 \(\sqrt{(1+t)/(1-t)}\ge1+t\) 用于 \(t=\sinh^2(v/2)\)，在第二段用 \(\cosh v>v/2\) 及接点值。对第二式，\(v=r_c/m\le1/3\)，Taylor 级数给
\(t\le (v^2/4)/(1-v^2/12)\)，于是
\(H(v)-1\le t/(1-t)\le (v^2/4)/(1-v^2/3)\le6/(13m^2)\)。

由 (C11)，(C13) 右边可写为
\[
      \int_0^R K(r)(H(r/m)-D)\,dr-D\int_R^\infty K(r)\,dr .
\]
第一项的被积函数处处非负。只保留 \(3\le r\le4\)，由
\(10<\cosh3\le\cosh r\le\cosh4<28\)，得
\(K(r)\ge(8/11)/29\)，而 \(H(r/m)-D\ge7/(4m^2)\)。
第二项用 \(K(r)\le(\cosh r-1)^{-1}\)，尾积分至多 \(2/(e^R-1)\)。
因 \(e^R=(1+\sqrt2)^{2m}\)，\(m^2/(e^R-1)\) 在整数 \(m\ge4\) 上递减，首项小于 \(16/999\)。
所以当 \(r_a(0)<r_c\) 时
\[
        m\int_0^\pi K(r_a(u))du
            \ge \frac1{m^2}
                    \left(\frac{14}{319}-\frac{33}{999}\right)
             >\frac1{100m^2}.                                     \tag{C14}
\]
这一步保留了时间动量积分的晶格截断。若逐个固定时间动量要求 (C10) 非负，在 \(r_a(u)<r_c\) 就会失败。

## 3　端点和割线

(C9) 对 \(Y\) 的一阶导数为正。由 (C10)–(C14) 求和，仅对 \(a=0\) 定量使用 (C14)，得到 (C8) 的二阶导数下端。角 \(\theta=0\) 的一阶导数只有全零动量的 \(2\operatorname{arsinh}|\sin(\theta/(2m))|\) 有贡献，其余项光滑并在正负动量配对后为偶函数。故 \(G_i'(0+)=1/(2\pi m)\)。在 \(\theta=\pi\) 附近，势光滑且关于 \(\pi\) 对称，由 \(|\partial_\theta^2\Phi_i|\le P(L)\) 可知 \(G_i'\) 延拓有界。这里及后文 \(P(L)\) 是逐处可变的固定多项式，\(L=\max_j L_j\)。

为 [CLOCK](CLOCK.md) 取
\[
         U(t)=2\Phi_i(2t)=F(X),\qquad
      X=t(\pi-t),\quad 0\le t\le\pi,\qquad A=\pi^2/4 .
\]
于是 \(F(X)=2G_i(4X)\) 严格凸增，\(4/(\pi m)\le F'\le P(L)\)。令 \(c_i=\sqrt V/L_i\) 为本页与 [CLOCK](CLOCK.md) 的弧元系数，仅限此处的 \(SU(2)\) 角约定。能量 \(q\ge0\) 处的作用和时间为
\[
  S_i(q)=c_i\int_0^\pi\sqrt{2(U(t)-q)_+}\,dt,\qquad
  T_i(q)=c_i\int_{\{U>q\}}\frac{dt}{\sqrt{2(U(t)-q)}}.
\]
对 \(0\le q<F(A)\)，取 \(a=F^{-1}(q)\) 且 \(X=a+(A-a)v\)，有
\[
   T_i(q)=\frac{c_i}{\sqrt2}
       \int_0^1\frac{dv}{\sqrt{v(1-v)}}
          \left(\frac{F(X)-F(a)}{X-a}\right)^{-1/2}.                \tag{C15}
\]
这是因为两半区合并时 \(dt\) 给 \(dX/\sqrt{A-X}\)。当 \(a\) 增大，割线两端都向右移，所以 \(T_i(q)\) 严格递减。在 \(q=F(A)\) 处左极限为 \(c_i\pi/\sqrt{2F'(A)}\)，按空集定义的 \(T_i(F(A))\) 为零。用正积分换序得
\[
   S_i(q)=S_i(0)-\int_0^q T_i(y)\,dy
               \ \ge\ S_i(0)-q T_i(0) .                           \tag{C16}
\]
该式对超过势顶的能量也成立。故 \(S_i\) 凸，给定时间 \(u>0\)，
\(S_i(q)+u q\) 在 \(q\ge0\) 上的最小点为
* \(q=0\)，当 \(u\ge T_i(0)\)。
* 唯一的 \(T_i(q)=u\)，当 \(T_i(F(A)-)<u<T_i(0)\)。
* \(q=F(A)\)，当 \(0<u\le T_i(F(A)-)\)。

若另外要求 \(q\ge E\)，取上述点与 \(E\) 中较大者即可。
