# 任意实区间只付左端，逆热秩可读到整边长时长

沿用[当前热秩的指数积分](ACTION.md)。这里进一步消掉右端点，方法是对一段固定的热时间比例积分。仅在本页令
\[
  K_s=\sum e^{-s\omega_i},\quad \omega_i=uE_i/2,\quad
  X_s=K_s^2/K_{2s},\quad h_s=\log X_s,\qquad
  \delta_s=1-\frac{K_{3s/2}^2}{K_sK_{2s}} .
\]
无下标 \(X,h,\delta\) 均取 \(s=1\)。注意 \(X_2\) 在时间 \(u\)、空间 \(u^3\) 读取。

**条件定理。** 若无严格初值，则对每个 \(1<\beta<2\)，存在与区间无关的 \(C_\beta\)，使
\[
 \boxed{\quad
      \int_a^b\frac{dx}{X_2(x)}
         \le C_\beta\left[\frac{1+h_\beta(a)}{X_\beta(a)}
                                  +\int_a^b\delta(x)\,dx\right],
                        \qquad 0\le a<b .
 \quad} \tag{J1}
\]
右端点费用完全消失，左端读稍长时长 \(\beta u/2\)。也可将左端项放宽至
\[
        C'_\beta\left[\frac{1+h(a)}{X(a)}+\delta(a)^\beta\right].
\]
若在所选段首另有 \(X(a)\delta(a)=O(1)\)，就只付 \(C''_\beta(1+h(a))/X(a)\)。整段不要求绝对费用或压强上界。

## 1　热时间参数与空间伸长的两种导数

固定 \(1<\alpha<\beta<2\)。用 \(\partial_x\) 表示沿物理长度 \(u=u_0 e^x\) 的导数，\(\partial_s\) 表示固定空间改热时长的导数。记 \(M_s=\sum_i \omega_i e^{-s\omega_i}/K_s\)。对 \(s\in[\alpha,\beta]\) 有
\[
     -\partial_s h_s=2(M_s-M_{2s})\ge0,\qquad
     M_{2s}\le\frac{\log K_s-\log K_{2s}}s\le h_s .
\]
又对几乎每个 \(x\) 和有序谱的全部有限根，
\[
               |\partial_x\omega_i|\le C_\beta(\omega_i+h_s). \tag{J2}
\]
确实在 [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 取短端 \(\tau u=su/2\)。以 \(g(v)\) 表示扣双无穷压强的首指数。由[换轴 (X1)](../../2026-12-12/physical-thermal85/RECTANGLES.md)，\(u[g(\tau u)-g(u)]\le\log K_s\)。把该边放大到 \(u'=u e^\epsilon\)，令 \(\rho=(u'-\tau u)/(u-\tau u)\)。凸性给
\[
      0\le g(u)-g(u')\le(\rho-1)[g(\tau u)-g(u)] .
\]
因此两次能级差的绝对值受 \(2(\rho-1)[E_i+g(\tau u)-g(u)]\) 控制。三条边依次伸长再令 \(\epsilon\downarrow0\)，中间形状回到原立方，且 \((\rho-1)/\epsilon\to(1-\tau)^{-1}\) 一致有界。计入 \(\omega_i\) 自身的长度因子得 (J2)。这也解释 \(\beta<2\) 的用途。

## 2　先在各个稍长时长上使用完整区间估计

写 \(y_{s,i}=(K_s/K_{2s})e^{-s\omega_i}\)，沿用[多项式 \(F\)](ACTION.md) 及
\[
       T_s=\max\left(X_s/2,\sum_i F(y_{s,i})\right),\qquad f_s=1/T_s .
\]
仍有 \(X_s/2\le T_s\le3X_s\)。由 (J2)，
\[
  |\partial_x h_s|+
  |\partial_x\log(K_s/K_{2s})|\le C_\beta(M_s+h_s).
\]
对 \(y_{s,i}<1\)，\(s\omega_i\le h_s+|\log y_{s,i}|\)。在 \(F'\) 的估计里这次取绝对值，得到
\[
       |\partial_x f_s|\le
           C_\beta X_s^{-1}\delta_s(1+h_s+M_s). \tag{J3}
\]
当 \(T_s=X_s/2\) 且另一项较小时，\(\delta_s\ge1/32\)，故同式也成立。绝对连续及逐项积分使用 (J2) 和紧段稍短时长的迹上端。各时间参数可同时使用这些界。

在 [I3](ACTION.md) 中改用 \(h_s,\ g_s=\log(1+X_s\delta_s),\ f_s\)。常数对 \(s\) 一致，这里用[可变时长 (19)](../physical-bulk108/RATIO.md) 的统一性，且同谱比较的相对倍率固定。要证下式
\[
 \int_\alpha^\beta
       [f_s g_s+(1+h_s)|\partial_x f_s|]\,ds
                          \le C_{\alpha,\beta}\delta . \tag{J4}
\]
此处右边始终为短圆自身的 \(\delta\)。

## 3　两种情形

当 \(\delta\ge1/32\)，\(f_s g_s\le2\)。由 (J3)、\(\delta_s\le1\) 及首节的热时间导数，
\[
 \begin{split}
 \int_\alpha^\beta(1+h_s)|\partial_x f_s|\,ds
 &\le C_\beta\int_\alpha^\beta
      [(1+h_s)^2 e^{-h_s}+(1+h_s)e^{-h_s}(-\partial_s h_s)]\,ds
 \le C'_\beta .
 \end{split}
\]
后一项是 \((2+h_s)e^{-h_s}\) 的端点差。故 (J4) 在此处成立，允许 \(M_s\) 在个别时长很大。

当 \(\delta<1/32\)，置 \(y_i=y_{1,i}\)，\(P(v)=\sum y_i^v,\ U=X\delta\)。因 \(\sum y_i(1-\sqrt{y_i})^2\le2U\)，在 \(y_i\notin[1/4,4]\) 上的 \(y_i\) 和至多 \(8U\)，在 \(y_i>4\) 上的 \(y_i^2\) 和至多 \(8U\)。所以
\[
 \begin{split}
    &P(s)\asymp X,\qquad P(2s)\le C[X+U^s],\\
    &\sum_i y_i^s(1-y_i^{s/2})^2\le C[U+U^s].
 \end{split}
\]
第一行的上端在 \(1\le s\le2\) 可用 \(P(1)=P(2)=X\) 插值。第二行在 \(y\le4\) 用 \(|1-y^{s/2}|\le C|1-\sqrt y|\)，在 \(y>4\) 用 \(\sum y^{2s}\le(\sum y^2)^s\) 限于该段。于是
\[
 \begin{split}
 X_s^{-1}=\frac{P(2s)}{P(s)^2}
       &\le C\left[\frac1X+\frac{U^s}{X^2}\right],\\
 \frac{\delta_s}{X_s}=
       \frac{P(s)P(2s)-P(3s/2)^2}{P(s)^3}
       &\le C\,\frac{U+U^s}{X^2}. \tag{J5}
 \end{split}
\]
后一式取 \(y_i^s/P(s)\) 为概率，\(y_i^{s/2}\) 的方差不超过到 1 的平方距离。又 \(M_s\le(\log K_1-\log K_s)/(s-1)\le h/(\alpha-1)\)，且 \(X_s\le X\)。在 (J3) 代入 (J5)，得
\[
     (1+h_s)|\partial_x f_s|
          \le C_{\alpha,\beta}(1+h)^2\delta[X^{-1}+X^{\beta-2}]
          \le C'_{\alpha,\beta}\delta .
\]
最后 \(X_s\delta_s\le C(U+U^s)\)。若 \(U\le1\)，用 \(f_s\le C/X,\ g_s\le C U\)。若 \(U>1\)，则
\[
        f_s g_s\le C\delta
         \left(\frac{\log(2U)}{U}
                    +X^{\beta-2}\log(2X)\right)\le C_\beta\delta .
\]
这证明 (J4)。

## 4　回到短圆

将每个 \(s\) 的 (I3) 对 \([\alpha,\beta]\) 积分。因 \(f_s\ge1/(3X)\)，且 \((1+h_s(a))/X_s(a)\le (1+h_\beta(a))/X_\beta(a)\)，由 (J4) 得到 (J1) 左边替换为 \(\int_a^b 1/X\) 的版本。可固定 \(\alpha=(1+\beta)/2\)。

另一方面，上述 \(y_i>4\) 的平方和界对所有 \(\delta\) 有效，所以
\[
       \frac{1}{X_2}=\frac{\sum_i y_i^4}{X^2}
                 \le \frac{16}{X}+64\delta^2 .
\]
这就证明了 (J1)。段首若 \(\delta(a)<1/32\)，(J5) 给
\[
    \frac{1+h_\beta(a)}{X_\beta(a)}
    \le C_\beta\left[\frac{1+h(a)}{X(a)}
       +(1+h(a))X(a)^{\beta-2}\delta(a)^\beta\right].
\]
另一情形直接用左端至多 1。由此得两条段首简化。相应的[指数积分 (I2)](ACTION.md)中也可将热秩换成 \(X_2\)。未将短圆费用本身改读为时间 \(u\) 的费用。

按[原作用 (9)](../physical-masslower105/LOCAL.md)同一格的 \(C_t\)，有
\[
 \log\frac{X_2(x)}{X_2(0)}
   =\lim_{\rm orig}\int_0^x 4(C_{2,\rm raw}-C_{4,\rm raw})\,dz .
\]
因为 \(\log X_2=2\log K_2-\log K_4\)，两份首根导数及体积项消去。故取
\(B_2(x)=\lim_{\rm orig}\int_0^x [w\delta_{\rm raw}+4(C_{2,\rm raw}-C_{4,\rm raw})]\,dz\)，无严格初值要求 \(\int_0^\infty w e^{-B_2}<\infty\)。所有有限积分先按同一原限序取值。

**反向核查。** 一份抽象整数热谱取一根热权 1 与 \(m^5\) 根热权 \(m^{-2}\)，则 \(K_s=1+m^{5-2s}\)。因此 \(X\sim m^5,\ \delta\sim m^{-1},\ X_2^{-1}\sim m^{-2}\)，而 \(X_3^{-1}\to1\)。仅凭单谱比较，\(16/X+64\delta^2\) 中的平方阶误差无法删去，也不能将左边的时长 \(s=2\) 任改为 3。这个对照只检验本节的点态代数，不包含跨空间几何。

## 5　每个尺度可自行选取短圆

仍用 \(u/2\) 作时间单位，固定 \(1\le s_*<\beta<2\)。允许 \(r(x)\in[1,s_*]\) 为任意可测函数。无严格初值蕴含
\[
 \boxed{\displaystyle
   \int_a^b\frac{dx}{X_{2r(x)}(x)}
       \le C_{s_*,\beta}\left[
        \frac{1+h_\beta(a)}{X_\beta(a)}
                             +\int_a^b \delta_{r(x)}(x)\,dx\right].} \tag{J6}
\]
取固定的 \(s_*<\alpha<\beta\)，对各固定 \(s\in[\alpha,\beta]\) 原样用 (J2)、(J3) 和 (I3)。只在 (J4) 的点态比较中将 \(y_i\) 改为 \(y_{r(x),i}\)，将 \(X,h,\delta\) 改为 \(X_{r(x)},h_{r(x)},\delta_{r(x)}\)，幂次 \(s\) 相应改为 \(s/r(x)\)。该幂始终在 \([\alpha/s_*,\beta]\Subset(1,2)\)。此时
\[
 M_s\le\frac{\log K_{r(x)}-\log K_s}{s-r(x)}
            \le\frac{h_{r(x)}}{\alpha-s_*}
\]
可支付小误差段，另一段仍沿原 \(s\) 积分。故 (J4) 右侧可用 \(C\delta_{r(x)}\)。由 \(f_s\ge 1/(3X_{r(x)})\) 及
\(1/X_{2r(x)}\le16/X_{r(x)}+64\delta_{r(x)}^2\) 得 (J6)。全过程只对固定 \(s\) 作空间导数，从未微分 \(r(x)\)。

于是 (J1) 还可把积分内的 \(\delta(x)\) 改为
\(\min_{1\le r\le s_*}\delta_r(x)\)，常数依赖 \(s_*,\beta\)。确实 \(X_{2r}\le X_2\)，先在逐渐加密的有限网格上选使 \(\delta_r\) 最小的第一个 \(r\)，再用时长连续性和支配收敛。相应的指数积分也可保留同一最小费用。这里没有从带可变时长的原作用导数忽略形状项。
