# 真转移有非负半步时，四次闭迹的幂可取 4/3

[上一页](DENSITY.md) 只用了矩阵半正定。对实际的偶格 Wilson 弧段，
把两条弧都从中间切开，可以用到更强的条件独立性。
以下证明允许任意公共隐变量和一般概率空间。

## 1　给定同一变量的两份独立读数

令 \(X,Y\) 给定 \(U\) 后为条件独立同分布，边缘为 \(\mu\)，条件密度
\(f_u=dP_{X|U=u}/d\mu\)，\(U\) 律为 \(\nu\)。写
\[
 L(x,y)=\int f_u(x)f_u(y)\,d\nu(u),\quad F(x,y)=\sqrt{L(x,y)},\quad
 Q=\operatorname{Tr}F^4,\quad I=I(X;Y),\quad J=I(X;U).
\]
\(L\) 为联合律相对边缘积的密度，\(F\) 是对称核，\(\|F\|_{HS}=1\)。
有以下精确无维数不等式
\[
     \boxed{\qquad
        Q\ \ge\ \max\{\exp(-2I),\ \exp(I-2J)\}
            \ \ge\ \exp(-4J/3).
     \qquad}                                                         \tag{68}
\]
假设 \(J\) 有限，否则只取首个有定义的下端。
第一个下端是 \(\|F\|_4\ge\langle1,F1\rangle\ge e^{-I/2}\)，
四范数用 Schatten 约定。

为证第二个下端，取条件密度的开根 Gram
\[
              R(x,y)=\int\sqrt{f_u(x)f_u(y)}\,d\nu(u).
\]
\(R\succeq0,\operatorname{Tr}R=1\)。给片 \(x\) 和 \(y\) 的两种隐变量后验的亲和度为 \(R(x,y)\)。
后验各自再按同一条件律发一张片，亲和度只增。因而
\[
             R(x,y)\le (F^2)(x,y),\qquad
             \|R\|_{HS}^2\le Q,\qquad
             \|R\|_{4/3}\le Q^{1/4}.
\]
第一步也可对每个新片 \(z\) 用 Cauchy 后积分掉 \(z\)。故
\[
  Q^{1/2}\ \ge\ \operatorname{Tr}(FR)
   =\mathbb E_{U,X,Y}\sqrt{\frac{L(X,Y)}{f_U(X)f_U(Y)}}
   \ \ge\ \exp(I/2-J).
\]
左边用了 Schatten Hölder，右边用原联合律的 Jensen。合并两个下端即证 (68)。
这里没有假设 \(F\) 半正定，也没有在 \(X,Y\) 间添加另一次独立的隐变量。

## 2　同一原圆的时间表

设两片间隔为 \(d,s-d\)，二者均可分成真半步，短者为 \(d\le s/2\)。
取两条弧各自正中整片组成 \(U\)。给 \(U\) 后真核将圆分成两条
反向同律的半圆臂，故 \(X,Y\) 满足上节假设。底测度改用两片共同边缘
\(\mu=W_s(x)dx/z\)，\(W_t\) 仍为热核对角，\(z=K(s)\)。
则
\[
 L(x,y)=\frac{zD(x,y)C(x,y)}{W_s(x)W_s(y)},\qquad
 J\le\int\log L(x,x)\,d\mu(x)
       \le\log z+(1+\theta)\log(k/z)=\log M.                         \tag{69}
\]
这里 \(D,C,k,\theta\) 与 (66) 相同。第一步对 \(U|x\) 的相对熵用二阶矩，
\(L(x,x)=\int f_u(x)^2d\nu\)；第二步用 \(W_{s-d}\le W_d^\theta W_s^{1-\theta}\)
及 \(\mathbb E_\mu W_d/W_s=k/z\)。
因此 (67) 在未截断的真实表上改成
\[
                  \operatorname{Tr}F^4\ge M^{-4/3},
             \qquad M=k(k/z)^\theta .                               \tag{70}
\]
这条熵式也适用于可测的共同局部报告，前提是两端使用同一核及条件独立的种子。

## 3　把闭迹用于末段换号

可沿用 (66) 的分组，缩小核后再做 (68) 会改变 \(U\) 的分布。
这里直接在未截断的核上做。令
\(A(x,y)=D(x,y)/\sqrt{W_d(x)W_d(y)}\in[0,1]\)。在真两片律上
\[
       \mathbb E[1/A(X,Y)]\le
           \langle\sqrt{W_d},C\sqrt{W_d}\rangle/z\le k/z .
\]
取 \(b=\log(4(k/z)M^{2/3})\)，
\(F_0=F\mathbf1_{\{A\ge e^{-b}\}}\)。
\(\|F-F_0\|_{HS}^2\le M^{-2/3}/4\)，所以
\(\|F_0\|_4\ge\|F\|_4/2\)。按 [DENSITY 第 3 节](DENSITY.md) 的同组错位，
\[
         \boxed{\qquad
             t_d\ge\frac{M^{-4/3}}{16(1+\mathrm e)\lceil2b\rceil}.
         \qquad}                                                      \tag{71}
\]
当 \(s/d\to\infty\) 且 \(k\to\infty\)，这是 \(k^{-4/3-o(1)}\)。
给定同一物理形状，可与 (63)、(66) 及后续的 (75)、(80) 取大。
本节不从连续时间的抽象谱幂推断核的逐点非负性，
只在真格可切半的周期上使用，或由此按同一限序传递。
