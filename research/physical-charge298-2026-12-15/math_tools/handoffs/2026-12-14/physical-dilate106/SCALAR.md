# 正原指数究竟需要多少

以下加强[逐层计数 (A1)](../physical-exaudit106/README.md)。在与它相同的上游条件下，
假定 \(X_nJ_n=O(1)\)。仍只看普通迹，扣掉共同的全无限密度。
热秩可能包含大量接近静止的根。我们只向扩大空间后**仍按正指数增长**的部分收费。

记 \(b=b_n=a_n(1,1,1)\)，\(W=W_n\) 是同一单位立方至少有一奇分量的最低能量。
若无严格有限初值，[面积审计 (I)](../physical-areaaudit106/README.md)
保证 \(0<c h_n^{-9}\le b\le C\)。定义
\[
 \begin{split}
 B_r(T)&=Z_n(T/r^3;r,r,r)=\sum_i e^{-T\nu_i(r)},\\
 \nu_i(r)&=[w_i(r,r,r)-a_n(r,r,r)]/r^3,\qquad \nu_i=\nu_i(2),\\
 R&=1+\frac{1}{b}\sum_i(-\nu_i)_+,\quad
 U=\log(e+1/b),\qquad L=\log(e+R+U).
 \end{split}
\]
正原指数指 \(\nu_i<0\)。它们每根至多 \(3b/4\) 且根数有限。
在上述反设下有
\[
 \boxed{\quad W+\log^+(1/D_n)
       \le C (U+L)[\,U+R^{1/3} L^{2/3}\,].\quad}                    \tag{54}
\]
\(D_n\) 是 [FILTER](FILTER.md) 中固定 \(4:1\) 矩形与等面积方形的普通迹差。
\(R\le 1+(3/4)\#\{w_i(2,2,2)<a_n(2,2,2)\}\le C h_n\)，
且 \(U+L=O(\log(eh_n))\)。所以 (54) 保留了 (A1) 的幂次。
例如若正原指数的总和为 \(O(b)\)，(54) 的右边只需
\(C\log^2(eh_n)\)。这里仍按根的全部重数相加。
没有将 \(R\) 用来重新定义 \(X_n\)，原前提不变。

## 1　把远尾的对数幂减到一

说明如何从[逐层计数 §2–3](../physical-exaudit106/README.md)原式得到
\[
                    \#\{i:1\le \nu_i\le c_1 W\}\le C\log(e+W).    \tag{55}
\]
取该稿 (A9)–(A12) 原记号，\(q=Wr^4,\ q'=W(r')^4\)。
对欲计数的一侧，把 \(4/T_r\) 和 \(J_r\) 之间的编号保留到原精度。
在此区间 \(P\ge(1-e^{-4}-e^{-cN\Delta^2})^2\)，而 \(N\Delta^2\to\infty\)。
增大固定阈值即可用 \(P\ge9/10\)。另一侧的三个界分别为
\(O(1),C_{r'},O(\log(eq'))\)，其中第二段乘子恰为一。
(A8) 补回的低段代价为 \(O(\log(eq))\)。所以
\[
                   C_r\le(10/9) C_{r'}+C\log(eq).
\]
由 (A5)，充分大时 \(\log(eq')\le(4/5)\log(eq)\)。
乘积 \(8/9<1\)，有界区间由原基例处理，归纳给 \(C_r\le C'\log(eq)\)。
在 \(r=2\) 得 (55)。这一步没有用下面的 (54)。

## 2　长圆只拿来计数

当 \(W\) 有界时 (54) 已由[面积审计 (F)](../physical-areaaudit106/README.md)成立。
可设 \(c_1 W>1,\,0<b\le1\)。关于 \(b\) 的限制只删掉 \(W\) 有界的部分。
确实，由同一审计 §4 的紧性和二阶测度，\(W\to\infty\) 强迫 \(b\to0\)。
该论证从半移消失所给的 (G) 开始。

写 \(F=B_2\)。使用[长时向大盒比较 (E4)](../physical-excite106/README.md)的
\(F(T)\ge h_n-C(1+\log T)e^{bT}\) 及 \(F(1)\le h_n+C\)。
在 \(b\le v\le1\)，取 \(T=1+1/v\)，得到
\[
 \begin{split}
 \sum_{0<\nu_i\le1}\min\{\nu_i/v,1\}
    &\le C\left[1+\log(1/v)+
              \sum_{\nu_i<0} e^{|\nu_i|}(e^{|\nu_i|/v}-1)\right]\\
    &\le C[1+\log(1/v)+Rb/v].                                    \tag{56}
 \end{split}
\]
第一行逐根用 \(e^{-\nu}(1-e^{-\nu/v})\) 在所计范围的下端，
舍去 \(\nu>1\) 的同号贡献。第二行用 \(0<|\nu_i|\le3b/4\) 于 \(\nu_i<0\)。
特别地，正、负两个方向都有
\[
       \sum_{-3b/4\le\nu_i\le b}(\nu_i/b)^2
            +\#\{i:b<\nu_i\le1\}\le C(U+R).                       \tag{57}
\]
如果不在原点留下零点，(57) 不能替代整张热迹的上端。

## 3　只在固定的真实时间上比较

令 \(D=U+R^{1/3} L^{2/3}\)，\(d=\max\{1,(R/L)^{1/3}\}\)，
\(\tau=\min\{1,bd^2\}\)。则 \(dL=O(D)\)，由 (55)–(56) 有
\[
       I=\{i:\tau<\nu_i\le c_1W\},\qquad |I|\le C[D+\log(e+W)] .
\]
在 \(\tau=1\) 时近段为空，无需支付 \(Rb\)。
取 \(k=\lceil C_*(D+\log(e+W))\rceil\)，并写
\[
 \alpha=e^{b/k},\quad B=e^{3b/(4k)},\quad a=e^{-\tau/k},
 \quad y_i=e^{-\nu_i/k},\quad z_i=e^{-\nu_i(1)/k},\quad R_0(y)=\frac{2y-a-B}{B-a}.
\]
第一类切比雪夫多项式用 \({\sf T}_k\) 表示。采用
\[
 P(y)= (y/\alpha)^{16k}
 \left(\frac{y-1}{\alpha-1}
       \frac{{\sf T}_k(R_0(y))}{{\sf T}_k(R_0(\alpha))}
       \prod_{i\in I}\frac{y-y_i}{\alpha-y_i}\right)^2.             \tag{58}
\]
相对于 (A16)，这里加入了**零指数的二重零点**，不需要计这个点的重数。
每个实数上 \(P\ge0\)，单位盒首根即 \(z_1=\alpha\)，有 \(P(\alpha)=1\)。

当 \(a\le y_i\le B\)，各个乘积因子模至多一。
切比雪夫分母至少 \(\tfrac12\exp(ck/d)\)，因为
\(\operatorname{arcosh}R_0(\alpha)\ge c\sqrt{b/(b+\tau)}\ge c'/d\)。
由 (57)，
\[
 \sum_{a\le y_i\le B} \left|\frac{y_i-1}{\alpha-1}\right|^2
       \le C(1+d^4)(U+R).
\]
这里 \(\log[(1+d^4)(U+R)]\le C L\)。取 \(C_*\) 充分大便有该段
\(\sum_i P(y_i)\le1/4\)。中段 \(i\in I\) 全部消去。

每个分母 \(B-a,\ \alpha-1,\ \alpha-y_i\ (i\in I)\) 至少为 \(cb/k\)。
用切比雪夫三项递推，(58) 除去 \(y^{16k}\) 后系数绝对和至多
\(\exp[C k(U+\log k)]\)，次数为 \(O(k)\)。在 \(\nu_i>c_1W\) 的尾段，
\(\sum e^{-\nu_i}\le\sum\nu_i^2 e^{-\nu_i}\le C\) 由紧盒二阶项给出，故
\[
           \sum_{\nu_i>c_1W}P(y_i)
                 \le C\exp[C k(U+\log k)-15c_1W].
\]
另一方面所有用到的时间均在固定区间 \(16\le j/k\le C'\) 内。
由[逐层审计 (A2)–(A3)、§4](../physical-exaudit106/README.md)，
三次半移和非零热权给 \(\sup_{16\le T\le C'}|B_1(T)-B_2(T)|\le C e^{-cW}\)。
按系数绝对和收费即有
\[
       \left|\sum_i P(z_i)-\sum_i P(y_i)\right|
                  \le C\exp[C k(U+\log k)-cW].
\]
所以 \(W\le C k(U+\log k)\)。若 \(\log(e+W)>D\)，这给
\(W\le C\log^2(e+W)\)，即 \(W\) 有界。余下 \(k=O(D)\)，
\(\log k=O(L)\)，得 (54)。

## 4　比直接数根更细的检验

\(W\) 很大时还可保留 (56) 中的 \(v\)。例如 \(R\le U^3/L^2\) 时
\(W\le C U^2\)。因此若 \(W/U^2\) 沿同一子列趋于无穷，沿它至少有
\[
          \frac{\sum_i(-\nu_i)_+}{b}+1
                    \ \ge\ \frac{c W^3}{(U+L)^3 L^2}.             \tag{59}
\]
而且当 \(W\to\infty\) 时所有这些正原指数最终都在零动量扇区。
这是因为[非零动量界 (1)](../physical-hotrisk106/README.md)先在单位盒成立，
再用联合标记支的双向横轴界搬到二倍盒，\(a_n(2,2,2)\) 有界。
反向使用时，用 \(\log^+(1/D_n)\) 替换 (54) 左侧，若与右侧无常数的量之比
上极限为无穷，即得严格初值，按[原相接口](../physical-roofaudit100/BRIDGE.md)
得到指定相共同正隙。本文没有给出真实运行上 \(R\) 的所需上界。
