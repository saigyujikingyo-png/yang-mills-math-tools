# 形状函数、带符号的格点修正和极端长宽比

沿用 [AXIS (1049)–(1052)](AXIS.md)。\(n=L_i,\ a=n/L_j,\ b=n/L_k\)，三者只要求来自整数周期。以下形状函数对任意正实 \(a,b\) 定义，\(y=(s,2\pi a k,2\pi b l),\ R=|y|\)。本页未另说明时 \(\sum'\) 遍历 \(\ell=(k,l)\in\mathbb Z^2\setminus\{0\}\)，\(s\) 遍历实线。设
\[
 \begin{split}
 \mathscr D(a,b)
    &=\frac1{2\pi}
         -\frac1{4\pi}\sum{}'\int_{\mathbb R} B(R)\,ds,\\
 \mathscr K(a,b)
    &=\frac\pi{12}
       +\frac1{96\pi}\sum{}'\int_{\mathbb R}
            [-B'(R)]\left(R^3+\frac{\sum_{\alpha=1}^3 y_\alpha^4}{R}\right)ds .
 \end{split}                                                        \tag{1057}
\]
两者绝对收敛。对全部 \(n,L_j,L_k\ge4\)，有统一展开
\[
 \boxed{\qquad
    \frac{D_i(\mathbf L)}{n}=
        \mathscr D(a,b)-\frac{\mathscr K(a,b)}{n^2}
         +O\!\left(\frac{(1+a^{-1})(1+b^{-1})}{n^4}\right),
          \qquad \mathscr K>\pi/12 .
 \qquad}                                                            \tag{1058}
\]
因此固定有限正比例时 \(D_i\) 的一般主阶为 \(L_i\)，若按 \(L=\max L_\alpha\) 归一，还需乘 \(L_i/L\)。比例随格逼近时右边应取实际比例。把形状直接改成极限比例要再加比例漂移费用。在形状零点，带符号的 \(n^{-2}\) 修正甚至可能小于舍入周期带来的变化。

## 1　截断及格点修正的统一费用

对任意 \(n\) 的横余数和有限积分区间，由正弦在 \([-\pi/2,\pi/2]\) 的弦下端，
\[
  cR\le R_n\le R,\qquad
    R_n= R-\frac{1}{24 n^2}
                     \left(R^3+\frac{\sum_\alpha y_\alpha^4}{R}\right)
                       +O(R^5/n^4).
\]
当 \(R/n\) 小时由 \(4\sin^2(x/2)=x^2-x^4/12+O(x^6)\) 及
\(2\operatorname{arsinh}(x/2)=x-x^3/24+O(x^5)\) 给出。其余区域 \(R\asymp n\) 可由第一式直接放宽。因 \(R>0\)，展开 \(B\) 得
\[
 \left| B(R_n)-B(R)+
        \frac{B'(R)}{24 n^2}\left(R^3+\frac{\sum y_\alpha^4}{R}\right)
       \right|
                 \le C n^{-4} R^2 e^{-cR}.                         \tag{1059}
\]
这里 \(|B^{(k)}(t)|\le C_k t^{-2-k} e^{-c_k t}\) 对 \(k=0,1,2\) 成立，\(R_n\) 与 \(R\) 可比，二阶余项在 \(R\to0\) 时仍然有界。积分求和用
\(\sum_{\ell\in\mathbb Z^2}\int_{\mathbb R} e^{-cR}ds
\le C_c(1+a^{-1})(1+b^{-1})\)。
把主项和修正项的范围放宽到无限时，新增指标必有 \(R\ge\pi n\)，故新增费用被 (1058) 的余项覆盖。

零横指标的 \(h\) 光滑，\(h(0)=h(\pi)=0,\ h'(0)=1,\ h'(\pi)=-1\)。代换 \(z=\cos t\) 得 \(\int_0^\pi h(t)\,dt=1\)。步长 \(\pi/n\) 的梯形和减积分等于
\((\pi/n)^2[h'(\pi)-h'(0)]/12+O(n^{-4})\)，可逐格围绕中点 Taylor 到四阶，先求和二阶导再用中点公式代替积分。因此
\[
                A_n=\frac1{2\pi}-\frac{\pi}{12 n^2}+O(n^{-4}).
\]
代入 [AXIS (1052)](AXIS.md)，注意 \(B'<0\)，即得 (1058)。

## 2　正负分界

\(\mathscr D(a,b)\) 在正象限光滑且互换参数对称，对每个参数严格递增，偏导均为正。这由 (1057) 逐项微分，固定比例紧集内任意阶的导数都指数求和。设
\[
     \mathscr D(a,\infty)
       =\frac1{2\pi}-\frac1{4\pi}\sum_{k\ne0}
          \int_{\mathbb R} B(\sqrt{s^2+(2\pi a k)^2})\,ds .
\]
这是 \(b\to\infty\) 的极限。两比例同趋无穷时 \(\mathscr D\to1/(2\pi)\)。一个参数趋零时即使另一参数任意大，\(\mathscr D\to-\infty\)，只保留一根轴上的项即可。故有唯一的 \(a_*,t_*\) 满足
\[
    \mathscr D(a_*,\infty)=0,\qquad \mathscr D(t_*,t_*)=0,
       \qquad
       0.38527026<a_*<0.38527028,\qquad
       0.53688964<t_*<0.53688967 .                                 \tag{1060}
\]
区间的严格复算见 [CERTIFICATE](CERTIFICATE.md)。若 \(a\le a_*\)，任何有限 \(b>0\) 都给负值。若 \(a>a_*\)，有唯一 \(b_0(a)\) 使形状为零，且它严格递减，\(b>b_0(a)\) 才有正值。最大周期方向有 \(a,b\ge1\)，形状为正。对所有有限格的直接判号另见 [SIGNS](SIGNS.md)。

## 3　极细长盒的主项

不妨 \(a\le b\)。下列估计中的常数是绝对常数。若 \(0<a\le1\le b\)，
\[
          \mathscr D(a,b)
             =-\frac{\log(1/a)}{2\pi a}+O(1/a).
                                                                    \tag{1061}
\]
若 \(0<a\le b\le1\)，
\[
          \mathscr D(a,b)
             =-\frac{1}{6ab}
                -\frac{\log(b/a)}{2\pi a}+O(1/a).                  \tag{1062}
\]
尤其 \(a,b\) 比值有界而同趋零时，\(D_i/n\) 的连续形状主项是 \(-1/(6ab)\)。一根横轴特别长时，(1062) 的对数项可以更大。把形状估计用到真实有限格时可直接叠加 (1058)，其中 \(\mathscr K\le C(1+a^{-1})(1+b^{-1})\)。

为证明，设
\[
    I(x,y)=\int_{\mathbb R} B(\sqrt{s^2+4\pi^2(x^2+y^2)})\,ds,\qquad
    J(y)=\int_{\mathbb R} I(x,y)\,dx .
\]
当 \(r=\sqrt{x^2+y^2}\le1,\ r>0\)，有 \(I(x,y)=1/r+O(1)\)，由
\(B(t)=2/t^2+O(1)\) 在小区间积分，补集用可积尾。\(r\ge1\) 有 \(I\le C e^{-cr}\)。故横轴 \(l=0\) 的贡献为
\[
        \sum_{k\ne0} I(ak,0)=\frac2a\log(1/a)+O(1/a).
\]
若 \(b\ge1\)，其余行直接指数求和给 \(O(1/a)\)，得 (1061)。

对于 \(0<b\le1,\ y\ne0\)，有 \(\int_{\mathbb R}|\partial_x^2 I(x,y)|\,dx\le C/y^2\)。确实二阶导积分前受 \(C(s^2+x^2+y^2)^{-2}\) 控制。把每个宽 \(a\) 区间在中点展开，线性项积分为零，二阶积分余项在求和并除 \(a\) 后至多为 \(Ca\int|\partial_x^2 I|\)。因而
\[
       \sum_{l\ne0,k} I(ak,bl)
                       =a^{-1}\sum_{l\ne0} J(bl)+O(a/b^2).
\]
极坐标及 \(B\) 的指数级数给
\[
 \begin{split}
    J(y)&=\int_{2\pi|y|}^\infty t B(t)\,dt
           =2\log(1/|y|)+O(1)\quad(0<|y|\le1),\\
    \int_{\mathbb R}J(y)\,dy
       &=\pi^{-1}\int_0^\infty t^2 B(t)\,dt=2\pi/3 .
 \end{split}
\]
最后用 \(B(t)=2\sum_{m\ge1}m e^{-m t}\) 和 \(\sum m^{-2}=\pi^2/6\)，后式亦由区间 \([-\pi,\pi]\) 上 \(x\) 的正弦级数 Parseval 得到。由于 \(|J''(y)|\le C/y^2\)，在 \(|y|\ge b/2\) 的各格用同一中点估计，总误差至多为 \(C b\int_{|y|\ge b/2}y^{-2}dy\le C'\)。中央一格按积分恰需扣掉 \(2\log(1/b)+O(1)\)，故
\[
            \sum_{l\ne0}J(bl)=\frac{2\pi}{3b}-2\log(1/b)+O(1).
\]
把两部分相加，\(a/b^2\le1/a\)，得 (1062)。这个分离避免在横截面只有一个特别长的方向时误用二维 Riemann 主项。
