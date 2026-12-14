# 只输送超过必经份额的部分

沿用 [TRAFFIC (39)–(45)](TRAFFIC.md)。以下结论也适用于 (40) 的任一正 \(\lambda\)。
将 \(r\) 放在空间第一轴上，\(\sigma_r=\sigma_{(r,1,1)}\)，
以 \(v=\log r\) 为形状参数。对 \(\sigma_r\) 没有逐根的固定编号。
每个变形先作用在原表的完整有序谱上，最后才扣掉 \(\lambda\,dE/2\)。

## 37　一个双侧界

对任意 \(r\ge1\) 和连续紧支 \(g\ge0\) 于正半轴，有
\[
 \boxed{\displaystyle
      \int_{E>0}g(E)\frac{d\sigma_r(E)}{E}
          \le\int_{E>0} \sup_{r^{-1}\le u\le r}g(uE)
                                               \frac{d\sigma_1(E)}{E}.}    \tag{46}
\]
上下标只用固定有限的实长宽比。原点处的原子不进入此式。

**证明。** \(E_i(x,v)=U E_i(Ue^v,U,U)\) 是 [TRAFFIC](TRAFFIC.md) 中的无量纲序列。
在任一紧正能窗中，几乎处处有
\[
      -E_i-o(1)\le\partial_v E_i
                \le \partial_x E_i + E_i+o(1).                    \tag{47}
\]
第一式只伸一轴；第二式沿 \((x,v)\mapsto (x+\tau,v-\tau)\) 作微分。
这时第一根空间长度不变，另两根各付 \(-E_i-o(1)\)，单位增长返还 \(E_i\)。
误差和绝对连续性与 (44) 相同，可在每个固定 \(v\) 闭段内统一。
此外 \(|\partial_v E_i|\le E_i+o(1)\) 由同轴两向比较直接得到。
在 \((x,v)\) 平面使用局部 Lipschitz 函数的几乎处处微分，
无需选择穿过简并点的同一光滑特征向量。

在 \(dv\,dE\) 的意义下取签名测度子列极限
\[
       j=\lim_n dv\left[K^{-1}\sum_i(\partial_v E_i)\delta_{E_i}\right]_n .
\]
每个紧窗有界，(45) 的分部积分在每个 \(v\) 仍成立，
可乘紧支光滑测试 \(\phi(v,E)\) 再积分。故
\[
       -dv\,d\nu_{e^v}\le j\le dv\,(d\nu_{e^v}-\lambda\,dE).
\]
记 \(dN_v=d\sigma_{e^v}/E\)，用 (45) 后得到
\[
    j=-\tfrac{\lambda}{2}dv\,dE+u(v,E)\,dv\,d\sigma_{e^v}(E),
                       \qquad |u|\le1.                            \tag{48}
\]
在 \(E>0\) 上，对 \(v\) 作有序谱的链式求导，
\(K(x)\) 一律固定在等边盒，因而没有分母导数。第一项对 \(\partial_E g\) 积分为零。
\(d\nu/E\) 中扣去的 \(\lambda\,dE/(2E)\) 也不随 \(v\) 改变。
这就给出对任意时变光滑紧支测试的积分式
\[
 \int g(b,E)dN_b-\int g(a,E)dN_a
       =\int_a^b\!\int(\partial_v g+u E\partial_Eg)dN_v\,dv.      \tag{49}
\]
因 (43) 的弱连续性，极限式对每对端点都成立。
这是在 \(\log E\) 上速度模不超过一的正测度输送。

为直接看 (46)，把终值 \(g(E)\) 写成 \(g_0(\log E)\)。
在 \(v\le b=\log r\) 用
\(\Psi(v,z)=\sup_{|y-z|\le b-v}g_0(y)\)，\(z=\log E\)。
有 \(\Psi(v,z)\ge\Psi(v+c,z\pm c)\)，\(0\le c\le b-v\)。
故两条方向上导数在分布意义非正。先在较小开带以非负平滑核卷积，
再代入 (49)，得右端非正。先去平滑，再用端点连续性到达 \(v=0,b\)。
这完全避开了在可能带原子的 \(dN_v\) 上对最大值函数逐点求导。

## 38　用于热差

定义
\[
      J(\ell)=G(\ell)+\tfrac{\lambda}{2}\log\!\prod_i\ell_i,
          \qquad
      M(t)=\int_{E\ge0} e^{-tE}\,d\sigma_1(E).
\]
此处 \(M(t)\) 已是极限中的余量，区别于 (40) 以前的有限尺度热均值。
由 (43)、(45) 有
\[
 \partial_t J(t,\mathbf L)
             =h(\mathbf L)-\int e^{-tE}d\sigma_{\mathbf L}(E).
\]
尤其 \(J\) 在每根轴上凸。以 \(g(E)=E(e^{-E}-e^{-rE})\) 代入 (46)，
先乘从下增到一的紧支截断。反推到初端的上确界至多 \(rE e^{-E/r}\)。
所以
\[
 \begin{split}
 0&\le\partial_y J(r,r,1,1)-\partial_y J(r,1,1,1)\\
   &=\int_{E>0}(e^{-E}-e^{-rE})d\sigma_{r}(E)\ \le\ r M(1/r).
 \end{split}                                                        \tag{50}
\]
\(\partial_y\) 是第二根轴的导数。原子只在最后一步的上端可以重新加入。
这正是扣除必经份额再输送的用途。如果只用原有序根的模一速度界，
(50) 还要加一项量级为一的费用。
