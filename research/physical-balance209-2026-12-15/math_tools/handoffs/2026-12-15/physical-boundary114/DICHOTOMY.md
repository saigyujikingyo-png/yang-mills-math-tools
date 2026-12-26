# 零阈值权强迫整张双长轴表消失

## 1　结论与所用条件

固定 [B1](BOUNDARY.md) 的一张极限表，保留非零纵标记的整数重数。设 \(D=8\omega_0\{0\}\)。那么
\[
 \boxed{\quad D=0\quad\Longleftrightarrow\quad
       \text{所有非零纵标记的根均逃逸}
       \quad\Longleftrightarrow\quad \mathcal F\equiv0 .\quad}       \tag{B8}
\]
逃逸指对固定 \(m\ne0\)、固定编号 \(i\) 和固定旁观边，\(xE_i(x)\to\infty\)。各编号可以各有自己的速度。未就有限 \(x\) 的全表给出一致下界。

逆向直接由 [R5–R6](../physical-rigid113/README.md) 和 [M1](../physical-modular113/POSITIVE.md) 得到。正向的证明分两步。一个严格锥内的原子先迫使零行斜率至少有正幂增长，然后整数重数使这个增长率与模反演的平方和上端矛盾。

## 2　正斜率与平方和下端

反设 \(D=0\)，存在留下的严格锥内根。置
\[
 g(X)=1+c'(X)-c'(1)\quad(X\ge1),\qquad g(X)=1\quad(0<X<1).
\]
由 (B1)–(B2)，\(g\) 非减，且
\[
             X^{1/4}\lesssim g(X)=o(X).                            \tag{B9}
\]
右端用 \(c''(X)\to0\)。复平面还需要以下界。任意 \(b>0\)，有
\[
       |c'(s)|\lesssim_b g(1+|s|),\qquad \Re s\ge b.                \tag{B10}
\]
对 \(0<E\le1\) 用
\[
 \left|e^{-E/2}-e^{-sE/2}\right|
 \lesssim\min(1,|s-1|E)
 \lesssim e^{-E/2}-e^{-(2+|s|)E/2},
\]
两端都乘 \(d\lambda/(2E)\) 再积分。(B1) 给 (B10)，因 \(E>1\) 的尾在该半平面有界，且 \(g(t+1)-g(t)\) 在 \(t\ge1\) 有界。

沿用 [P4、P6–P8](../physical-pack113/README.md)。只记 \(m>0\)，令 \(U=2\pi m+V,\ V=(W-2\pi m)/2\)，并写
\[
 \begin{split}
 A_B(T)&=\sum V e^{-BV-TU},\qquad C_B(T)=\sum Ue^{-BU-TV},\\
 L_B(T)&=c'(T+B)-C_B(T)
       +B^{-2}\left[c'(1/T+1/B)-C_{1/B}(1/T)\right],\\
 A_B(T)&=L_B(T)-B^{-2} A_{1/B}(1/T).
 \end{split}                                                       \tag{B11}
\]
\(B>0,\ \Re T>0\)。注意 \(C\) 包含光状根。固定 \(B\)，在正实轴上
\[
               A_B(1/X)=B^{-2}g(X)+O_B(1) .                        \tag{B12}
\]
这是因为 \(C_B\) 一致有界，\(A_{1/B}(X)\to0\)，而 \(c'(X+1/B)-c'(X)\) 有界。

令
\[
  Q_B(X)=\sum_{k\ge0}e^{-2k/X}
              \left(\sum_{k\le U<k+1} V e^{-BV}\right)^2,\qquad
  G_B(X)=B^2Q_B(X)+B^{-2}Q_{1/B}(X).
\]
根重数是正整数，平方和只留同一根得到
\[
 \begin{split}
 Q_{1/2}(X)&\ge\sum V^2 e^{-V-2U/X}
   \ge A_1(2/X)-A_2(2/X)=\tfrac34g(X/2)+O(1),\\
 G_{1/2}(X)&\gtrsim g(X).
 \end{split}                                                       \tag{B13}
\]
这里用了 \(1-e^{-V}\le V\)，以及 \(g\) 在 \([1,\infty)\) 的凹性使 \(g(X/2)\gtrsim g(X)\)。零行的测度可以有任意连续部分，不承担这一步的整数条件。

## 3　小角上的直接项

先固定 \(H\ge2\)，取 \(T=X^{-1}-i\theta,\ X\ge1\)。由 (B10) 和 (B11)
\[
 \int_{|\theta|\le1/H}|L_B(T)|^2\,d\theta
 \ \lesssim_B\ 1+\frac{g(X)^2}{X}+\int_1^X\frac{g(u)^2}{u^2}\,du
       =o_B(g(X)).                                                 \tag{B14}
\]
在 \(|\theta|\le 1/X\) 用 \(|1/T|\le X\)，其余用 \(u=1/|\theta|\) 代换。为核对小量，不用假定 \(g\) 有正则变化。固定 \(M>1\)，到 \(Mg(X)\) 为止的积分是 \(o_M(g(X))\)，因被积函数趋零。余下用单调性，至多 \(g(X)/M\)。先取 \(X\to\infty\) 再取 \(M\to\infty\)。

## 4　倒数项不准在新纪录上占满

对 \(B=1/2\) 及其倒数一起用 (P6)、(P8)。在 \(|\theta|\le2/X\) 时 \(\Re(1/T)\ge X/5\)，倒数项按指数衰减。其余角分成 \(\delta_j=2^{-j}/H\) 的二进段，用 (B14) 代替 (P5) 的线性粗界。于是对任意固定 \(H\ge 4\)，\(K=200000\)，\(G=G_{1/2}\)，
\[
        G(X)\le o_H(g(X))
          +32KH\sum_{j\ge0}\delta_j G(4X\delta_j^2).              \tag{B15}
\]
两种 \(B\) 的系数正好互换。这里仅用 P6–P8 的原始不等式，没有代入 P9 中已放宽的上端。

取 \(\xi=1/8\)。由 (B9)、(B13)，\(G(X)/X^\xi\) 无界。该比值连续，在零处延拓为零，因为 \(U\ge 2\pi\)，各段的总权至多多项式增长。故可取 \(X_n\to\infty\)，使
\[
  G(u)\le (u/X_n)^\xi G(X_n)\qquad(0<u\le X_n).
\]
固定充分大的 \(H\)，使
\[
  32K\,4^\xi H^{-2\xi}/(1-2^{-1-2\xi})<1/2 .
\]
在 (B15) 代入上述纪录点，右侧至多 \(o_H(g(X_n))+G(X_n)/2\)，违反 (B13)。

故严格锥内的根全无。纯光状分支由 [R 稿 §2.3](../physical-rigid113/README.md) 的整数条件消去。该处若不保留整数重数，非零模函数的 Fourier 系数可以正比于 \(\sigma_{-1}(m)\)，所以两处整数条件都需要。证毕。

## 5　量词边界

[第 113 轮的旁观边比较](../physical-rigid113/README.md) 给 \(D\) 不随两旁观实长度改变。因此在 \(D=0\) 情形，每一组旁观边的双长极限都为零。尚未由此推出单长轴测度在严格正质量处为零。尤其没有把“某个固定 \(m\)”换成随长轴逃逸的 \(m\)，也没有从有限窗读数排除所有编号一同逃逸的可能。
