# 单侧比较可去掉三维指数的截断

以下仍用 [ANTISYMMETRIC (56)–(58)](ANTISYMMETRIC.md) 的同一物理宽两带，正负 \(h\) 移位比较。一个容易漏掉的有利方向是，很大的正相关只会加强两种相反移位的区分。在全部正 \(g\) 上都可以得到 (53)，即使需要检出的量比空间平均的标准差小若干个幂。

## 1　一个只费下侧二矩的亲和度公式

在一个概率空间上给出实变量 \(Z,Y\) 及下界 \(Y\ge L\)。只观测一个实数 \(D\)，两种律 \(P_+,P_-\) 分别是 \(Z+hY,Z-hY\) 的分布，\(h>0\)。假设 \(E L\ge0\)，\(0<A^2=E Z^2+h^2 E L^2<\infty\)。则
\[
  \boxed{ \operatorname{Aff}(P_+,P_-)^2
               \le 1-\frac{h^2(E L)^2}{A^2} . }                  \tag{68}
\]
无需观测 \(L\)，也无需把 \(Y\) 的上尾纳入分母。证明取 \(s\ge0\)，
\[
       f_s(x)=\sqrt{1+s^2x^2}-sx,\qquad f_s(x)^{-1}=f_s(-x).
\]
对任一支配测度上的两密度有 \(2\sqrt{p_+p_-}\le f_s p_++f_s^{-1}p_-\)。
\(f_s\) 单调不增，所以
\[
 \begin{split}
 \operatorname{Aff}
 &\le\tfrac12 E[f_s(Z+hL)+f_s(-Z+hL)]\\
 &\le\sqrt{1+s^2A^2}-sh E L .
 \end{split}
\]
第二行对正负的两个平方一起用凹性。取下确界即得 (68)，端点 \(h E L=A\) 令 \(s\to\infty\)。例如 \(Z=0,\ h=1,\ L=Y=\pm1\)，两点任意偏置且 \(E Y\ge0\) 给等号。由于 \(2(1-\operatorname{Aff})\ge1-\operatorname{Aff}^2\)，(68) 也是距离平方的下端。

## 2　从固定层出发的一张有符号下表

若某支撑相在 \((0,g)\) 有正谱，取 \(0<g_1<g_2<g\) 及一张可见该窗的固定读表。选源及限序见 [SLIDE §1](SLIDE.md) 和 [COARSE §2](COARSE.md)。使用 [EMPIRICAL (47)–(50)](EMPIRICAL.md) 的 \(r=e^{-2g_2},X_J=q_{J+1}-r q_J\)。注意保留 (50) 之前的平方，得到
\[
      X_j-rX_{j-1}
         \ge 2r\,(G_{j-1,j+1}-q_j).
\]
由时间平移及 (48)，右边的**均值为零**。在固定的 \(J\) 之上，定义
\[
 \begin{split}
   L_l&=Y_l-q_l+r^{l-1-J}X_J
      +2r\sum_{j=J+1}^{l-1}r^{l-1-j}(G_{j-1,j+1}-q_j),\\
   Y_l&\ge L_l,\qquad E L_l\ge c r^l,\qquad
   E L_l^2\le C(r^{2l}+s_l^2),\qquad
        s_l^2=(1+l)^3/M,\quad M=(R/2)^3 .
 \end{split}                                                       \tag{69}
\]
第一项条件中心化。二范数只需三角不等式、(47)、\(|X_J|\le1\) 及几何和。这一步若把 \(G-q\) 全取负的绝对值，在长距会丢掉所需信号。取空间布点平均时，各个量均按 (57) 的整体表定义，包含子格间位置的平移。

## 3　原两片结论

对任何固定 \(K>0\)，在 \(b=2l\to\infty,\ b\le K\log R\) 的范围用 (68)–(69) 于 (57)，\(E Z^2\le C s_l^2\)。移位后的真实两带律映到 \(D_0\) 给两种读数，取原律为三角不等式的中点，继而用 [TWO (39)](TWO.md)。故任意 \(h\in(0,1]\) 满足 \(1/h,h/a\in\mathbb N\) 时
\[
 \begin{split}
 d_H^2(P_b,P_b^h)
   &\ge c\,\frac{h^2 e^{-2g_2 b}}{s_l^2+h^2e^{-2g_2 b}}\\
   &\ge c_g\min\{1,h^2 R^3 e^{-2g b}\}.                           \tag{70}
 \end{split}
\]
最后用 \(g_2<g\) 吸收 \((1+l)^3\)。非偶格时按 [FIXED §2](FIXED.md) 作有界延展。并未假设 \(h^2R^3 e^{-2g_2 b}\) 大于取样噪声。于是 (52) 仍成立，并有以下加强。

若 \(2b\sim C_0\log R,\ h=R^{-\alpha+o(1)}\)，沿原无界盒、各自任意深的细化，距离平方有 \(R^{-\eta+o(1)}\) 上端，\(\eta>0\)，则
\[
             \boxed{\quad\Delta_\xi\ge
                 (3+\eta-2\alpha)_+/C_0 .\quad}                   \tag{71}
\]
这是去掉 [FIXED §3](FIXED.md) 中的截断。若 \(b\) 是固定足够大的整数而 \(h=1\)，不从本式推出距离趋于最大值。低窗可以只由部分相贡献。
