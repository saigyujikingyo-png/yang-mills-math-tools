# 一次换号的 4/3 次下端没有对数损失

在 [LATENT (68)](LATENT.md) 的假设下，\(X,Y\) 给定 \(U\) 可独立同律抽取，
\(J=I(X;U)<\infty\)。令
\[
  a=L(x,y)L(x',y'),\qquad b=L(x,y')L(x',y),\qquad
  T=\int\frac{2ab}{a+b}\,d\mu^4 .
\]
零分母处填零。\(T\) 是**两臂全换**的完整条件热浴换号率的两倍。
下面不用谱、群或核的连续性。我们证明
\[
 \boxed{\quad
       T\ge (8/9)^{2/3} e^{-8/3}\,\exp(-4J/3).
   \quad}                                                             \tag{72}
\]
因此只需对共同隐变量的信息给上端，既不用枚举全部四点，也不用估计密度比的导数。

## 1　两次用同一个重叠

设
\[
   o(x,x')=\int\min\{L(x,y),L(x',y)\}\,d\mu(y).
\]
因 \(2ab/(a+b)\ge\min(a,b)\)，且后一项下控两个逐列最小值之积，
有 \(T\ge\int o^2\,d\mu^2\)。从 \(x,x'\) 的两种隐变量后验都用同一核发出 \(y\)，
重叠只增。因此对每个 \(B>0\)
\[
 \begin{split}
       o(x,x')&\ge\int\min(f_u(x),f_u(x'))\,d\nu(u)
                  \ \ge\ L_B(x,x')/B,\\
       L_B(x,y)&=\int\min(f_u(x),B)\min(f_u(y),B)\,d\nu(u),\\
       H_B&=\int L_B^2\,d\mu^2\le B^2 T .
 \end{split}                                                          \tag{73}
\]
第二次用 \(o\) 时，则将两个 \(L\) 各下控为 \(L_B\)。
令 \(p_B=\int L_B\,d\mu^2\)，\(s(t)=\Pr_{\mu^2}(L_B>t)\)。逐列按高度积分并用 Jensen，得到
\[
   \sqrt T\ge\int o\,d\mu^2\ge\int_0^\infty s(t)^2\,dt
              \ge \frac{8p_B^3}{9H_B}.
\]
最后一式取 \(l=3H_B/(2p_B)\)，以 \(s(t)\) 配 \((1-t/l)_+\)。
配对至少 \(p_B-H_B/(2l)=2p_B/3\)，后者的平方范数为 \(l/3\)。
综合两式
\[
       T\ge(8/9)^{2/3}\,p_B^2 B^{-4/3}.                              \tag{74}
\]
这也给出在隐变量条件密度有一致上端 \(B\) 时更紧的常数，此时 \(p_B=1\)。

## 2　从任意截点到 Shannon 信息

在 \(U,X\) 的真实联合律下取 \(Z=f_U(X)>0\)。
两端使用同一隐变量，故
\[
 m(B)=\mathbb E\min(1,B/Z)=\int\!\!\int\min(f_u(x),B)\,d\mu(x)d\nu(u)
                  \le\sqrt{p_B}.
\]
以 \(A=\sqrt{8/9}\,T^{-3/4}\)，(74) 给 \(m(B)\le(B/A)^{1/3}\)。
逐点有
\[
       \log(Z/A)+\int_0^A\min(1,B/Z)\frac{dB}{B}\ge1 .
\]
\(Z\le A\) 时取等，\(Z>A\) 时用 \(\log r+1/r\ge1\)。
平均并用 \(\int_0^A (B/A)^{1/3}dB/B=3\)，得到
\(J=\mathbb E\log Z\ge\log A-2\)，即 (72)。

## 3　一次只换末段

取 [LATENT (69)](LATENT.md) 的两个可切半的真弧，\(M=k(k/z)^{d/(s-d)}\)。
以原 Haar 为底，写 \(a_0,b_0\) 为短段直连、交叉的两核乘积，
\(c_0,d_0\) 为其余段对应两核乘积。给定四片，在原两短圆上只换短段的热浴概率积分为
\[
  t_d=\frac1{z^2}\int\frac{a_0b_0(c_0+d_0)}{2(a_0+b_0)},\qquad
  T=\frac1{z^2}\int\frac{2a_0b_0 c_0 d_0}{a_0 c_0+b_0 d_0}.
\]
第一式由交换两终点再平均。因 \((c_0+d_0)(a_0 c_0+b_0 d_0)\ge c_0d_0(a_0+b_0)\)，有
\[
            \boxed{\qquad
               t_d\ge T/4\ge\frac{(8/9)^{2/3}}{4e^{8/3}}\, M^{-4/3}.
                  \qquad}                                           \tag{75}
\]
作为下端可与 (63) 取大。若 \(s/d\) 与 \(\log k\) 同阶或更大，
\(M/k\) 有界。[MOMENT](MOMENT.md) 的整数步例表明该条件下 \(4/3\)
在一般正转移中不能再降。给定 Wilson 的两个真实弧，本页没有取得 \(J\) 的物理上端。
