# 一对等四体积普通盒的直接检验

[同体积恒等式](../physical-pressure91/BALANCE.md) 的输入是两个同裸参数的普通矩形，
因而对数配分之差中直接消去全部体积归一。
本篇把 [TRAFFIC](TRAFFIC.md) 所用的能级速度接到这个检验。
这里只要求 \(b(x)\to0\)，对 \(\int_0^X b\) 的增长没有任何假设。
如果不具备这个衰减条件，仍可用 [COST](../physical-pressure91/COST.md) 的另一套估计。

## 48　一条对数计数函数

写 \(u=u_0e^x,\ w_i=u E_i(u,u,u)\)，\(K=\sum e^{-w_i}\)，
\(F=\log K+b\)，所有期望均按 \(e^{-w_i}/K\)，记 \(M=\mathbb E w\)。
固定 \(L>1\)，令
\[
 a=L-1,\quad h=\tfrac14\log L,\quad D=(a-\log L)/4,\qquad
 \Phi_L=\log\mathbb E e^{-a(w-M)} .
\]
以下证明若 \(b(x)\to0\)，则每个固定 \(r<2D\)，充分大 \(X\) 都有
\[
        \int_0^X\Phi_L\,dx\ \ge\ r\log K(X)-O_r(1).                \tag{63}
\]
这允许热能均值有尖峰。核心是把能量零点附近的态等权计入，避免给它们支付绝对速度。

固定 \(\delta>0\)，写 \(R(z)=e^{-z}-1+z\)，
\[
    g(w)=R(a(w-\delta)_+),\qquad
    f(w)=\int_w^\infty e^{-s}\frac{g(s)}s\,ds,\qquad
    C(x)=\sum_i f(w_i).
\]
因为 \(0\le g(s)/s\le a\) 且递增或不变，
\(f(0)e^{-w}\le f(w)\le a e^{-w}\)，于是
\(f(0)K\le C\le a K\)。\(g(s)/s\) 在零点取零。
单调收敛和先对 \(a\) 求导再积分给
\[
                        f(0)\ \uparrow\ a-\log(1+a)=4D
                             \qquad(\delta\downarrow0).
\]

由 [横轴根比较](../../2026-12-12/physical-thermal85/ROOTS.md) 和 \(b(x)\to0\)，
以下速度界几乎处处成立，误差对编号一致，
\[
   -(2+o(1))w-o(1)\le w'\le(4+o(1))w+o(1),\qquad
   \mathbb E w'=4M-4b+b'=4M+o(1).                                \tag{64}
\]
前两式用同一任意小的固定缩短率，再令它趋零。
(R2) 的补偿能量和横向一阶导数在每个固定紧形状上都是 \(o(1)\)，
最后一式由四轴导数 \(F'=4(b-M)\) 和 \(b'=o(1)\) 得出。
\(C\) 的局部绝对连续和逐项求导同样由实根界及半时间热迹保证。

## 49　按真实热权去掉共同移动

在 \(w>\delta\) 令 \(\alpha=-w'/w\)，其他地方令 \(\alpha=-4\)。
写 \(Y=\sqrt{g(w)}\)。则
\[
        C'/K=\mathbb E[\alpha Y^2].
\]
均值很大时右端非正。事实上
\(0\le aw-g(w)\le1+a\delta\)，(64) 给
\[
        C'/K=-a\mathbb E w'+O_{a,\delta}(1)
                     =-4aM+O_{a,\delta}(1).
\]
在 \(w\le\delta\) 上直接以 \(a|w'|\) 付上端，在其余地方以
\((1+a\delta)|w'|/w\) 付上端。因此只需考虑 \(M\) 有共同常数上端的点。

在这些点令 \(q=(4+\alpha)_+,\ \mu=\mathbb E q\)。
有 \(q\le Q=6+o(1)\)，并且
\[
        \mu\le\delta^{-1}\mathbb E(4w-w')_+=o(1).
\]
最后一步由 (64) 的均值式和 \(\mathbb E(w'-4w)_+\le o(1)(1+M)\)。
因此 \(C'/K\le a\mathbb E(4w-w')_+=o(1)\)。
另有直接保留常数方向的二次估计。令 \(V=\operatorname{Var}(Y)\)，
\[
 \begin{split}
 \mathbb E(\alpha Y^2)
   &\le-4\mathbb E Y^2+
      \big(\sqrt{Q V}+\sqrt{\mu}\,\mathbb E Y\big)^2\\
   &\le\left(\frac{4Q}{4-\mu}-4\right)V=(2+o(1))V.                \tag{65}
 \end{split}
\]
首式对 \(\sqrt q(Y-\mathbb E Y)\) 和 \(\sqrt q\,\mathbb E Y\) 用三角不等式，
次式对标量 \(\mathbb E Y\) 配方。

\(z\mapsto\sqrt{R(z)}\) 在 \(z\ge0\) 上递增且凹。
二阶导数的符号由 \(2R R''-(R')^2=2e^{-z}(z-\sinh z)\le0\) 给出。
又 \(R(-z)\ge R(z)\) 对 \(z\ge0\) 成立。故
\[
     V\le\mathbb E(\sqrt{g(w)}-\sqrt{g(M)})^2
       \le\mathbb E R(a(w-M))=e^{\Phi_L}-1 .
\]
先在 \(\Phi_L\le\eta\) 用 (65)，在 \(\Phi_L>\eta\) 用 \(C'/K\le o(1)\)。
由于 \(C/K\ge f(0)\)，令 \(\eta\) 及 \(\delta\) 足够小，
每个固定的 \(0<r<2D\) 都有 \(r(\log C)'\le\Phi_L\) 于充分晚的几乎处处。
积分给 (63)。截断 \(\delta\) 从未随能级改变。

## 50　转给真实等体积差

取
\[
   J_L(x)= U^4 L P(LU,U,U,U) - F(x+h),\qquad U=u_0e^x .
\]
令 \(W_L=\frac a4 F(x)-\int_0^h F(x+v)\,dv\)，则
\(W_L'=J_L-\Phi_L\)，且 \(F'\le4b\) 给 \(W_L(X)\ge D F(X)-o(1)\)。
由 (63)，在 \(b\to0\) 时对每个固定 \(c<3D\) 有
\[
                   \int_0^X J_L(x)\,dx\ \ge\ c F(X)-O_c(1).       \tag{66}
\]
若 \(\log K\to\infty\)，下极限系数至少 \(3D\)。
以 [FOUR (54)](FOUR.md) 的同一个 \(D(X)\) 为分母，
\(b\to0\) 且左端与 \(D(X)\) 之比的下极限小于 \(3D\)，即可推出共同正隙。
\(D(X)\) 是随尺度变化的压力门槛，区别于常数 \(D\)。

更直接地由 [COST (18)](../physical-pressure91/COST.md)，无需知道 \(D(X)\)。
有下列只用两种长宽比的充分条件。
\[
 \boxed{\qquad b(x)\to0,\qquad
  \liminf_{X\to\infty}
   \frac{\sup_{0\le Y\le X}\int_0^Y J_L(x)\,dx}{\log X}
       <3D\qquad\Longrightarrow\quad \inf_\xi\Delta_\xi>0.\qquad}       \tag{67}
\]
确实，沿一列 \(X\) 取固定 \(0<c<3D,\ 0<\tau<1\)，
使上确界不超过 \(\tau c\log X\)。
由 (66)，\(\sup_{[0,X]}F\le \tau\log X+O_c(1)\)。
又 \(W_L(X)\ge-o(1)\)，故 \(\int_0^X\Phi_L=O(\log X)\)。
这正是 (18) 取 \(R=X,\ v=0\) 所需的两项。
因此这里不需要 \(\int_0^X b\) 的任何预定上端。

\(L=16\) 时 \(3D=45/4-3\log 2>9.17055\)。
两张物理盒分别为 \((16U,U,U,U)\) 和 \((2U,2U,2U,2U)\)。
当 \(b\to0\) 还未知时，保留原来的 \(D\) 门槛。
