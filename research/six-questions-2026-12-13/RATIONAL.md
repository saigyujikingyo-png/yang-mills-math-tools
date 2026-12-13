# 不求逆的有理试词及其格点读数误差

## 1　同一次选择，两种极限

沿用 [MOMENT](MOMENT.md) 的节点和 $m$。假设真实测度为 $\rho(E)\,dE$，非降，$\rho(E)\le C_*(1+E)^d$。不要求 $\log\rho$ 可积。$W=\sqrt{2S}$，$W'>0$ 满足 $W'/W\to1$，可只取 $\lfloor W\rfloor$。确定一个整数 $j>d/2$，挑 $2j+1$ 个互异正有理数 $c_1,\dots,c_{2j+1}$。取
$$
 d_i=2t_i\prod_{h\ne i}\frac{t_i+t_h}{t_i-t_h},\quad
 a_i=d_i\,\frac{t_i^{2j}}{\prod_\nu(t_i+c_\nu W')},\qquad
 g(z)=\prod_\nu(1+c_\nu z)^{-1}.
$$

给候选 $b\ge0$，选 $0\le b_n\le b,\ b_n\to b$。定义在一个时间开段内的正平方
$$
 U_n(b)=W'\sum_{i,k}a_i a_k e^{b_n(t_i+t_k)} C(t_i+t_k).                \tag{Q1}
$$
本页的 $U_n$ 单指该平方，和 (M4) 中的有限最大值分开。若 $t_i=1+i/n,\ b_n=n\log(1+b/n)$，则有理 $b$ 时每个乘子为有理数。合并相同时距后只读 $2n-1$ 个同源值。前置因子不明时可在同一提取上除以 $C(2l)$。以下两种结论分别成立。

$$
 \begin{array}{ll}
 b\le m:&\displaystyle \lim_n U_n(b)
      =\int_{\mathbb R}\rho(b+s^2)\prod_\nu(1+c_\nu^2s^2)^{-1}
                                                 \frac{ds}{2\pi},\\[4pt]
 b>m:&\displaystyle\lim_n\frac{\log U_n(b)}{\sqrt{2S}}=4\sqrt{b-m}.
 \end{array}                                                       \tag{Q2}
$$

因此，对任意无界子列，在它上面有 $\log^+U_n=o(\sqrt S)$ 当且仅当 $m\ge b$。若只证明 $\liminf\log^+U_n/\sqrt{2S}\le z$，仍有 $m\ge b-z^2/16$。与 [MUNTZ (55)–(56)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/MUNTZ.md) 的线性行相比，这一平方额外需要已知高能次数，换来在通过区间内可计算的极限，允许正反射布局。和 (58) 的极小值相比，无需拟合 $G^{-1}$，也不测各个时距不同的空间截面。

**证明。** 用 [KERNEL (K7)](KERNEL.md)，其中 $R(z)=z^{2j}/\prod_\nu(z-c_\nu)$，作简单分式。$\widehat p_n$ 在 $-t_i$ 处的留数恰为 $\sqrt{W'}a_i$，所以 (Q1) 等于 $\int |p_n(E-b_n)|^2 \rho(E)dE$。若 $m\ge b$，按 (K9) 对 $w(x)=\rho(b+x)$ 使用。移动 $b_n$ 时将 $\rho$ 往负半线延零，按 $\rho(b-\varepsilon+x)$ 和 $\rho(b+x)$ 夹住，最后由极限的无原子性和支配收敛送 $\varepsilon\downarrow0$。这一部分不需要 $w$ 在零点附近为正。

若 $m<b$，正半线部分由 (K9) 有界。负半线部分由 (M2) 的点值上端给对数上极限。对任意从 $m$ 右侧逼近它的短闭区间，避开有限多个 $b-E=c_\nu^{-2}$，区间有正权。用 (K8) 在这段上的一致下端和 $g>0$ 给下极限，再向 $m$ 逼近即得 (Q2)。任一固定有限表在 $m<b$ 也可以很小。

## 2　一个可手算的核对

$C(t)=1/t$，$b=0$，只用一根 $c>0$、$j=0$。此时不需多项式尾积分的高阶估计，直接用平空间的正交基。写 $B(z)=\prod_i(z-t_i)/(z+t_i)$，
$$
 U_n(0)=\frac{1-|B(cW')|^2}{2c}.
$$
确实 $\widehat p_n$ 是 $\sqrt{W'}[B(z)-B(cW')]/(z-cW')$。逐因子差分，正交基上系数平方求和按 $1-(x-y)^2/(x+y)^2=4xy/(x+y)^2$ 望远镜消去，得到上式。$|B(cW')|\to0$，对应 (Q2) 的 $1/(2c)$。$w(x)=x^\alpha$ 时一个以上极点的积分可以用部分分式或留数核对。

## 3　向原格交付的量

1. 对给定 $n$ 先按实际截面生成 $t_i$ 及 $b_n$。保留正臂的一组系数和负臂完全反射的同一组。先把相同的 $t_i+t_k$ 合并，得到一行 $h_\tau=\sum_{t_i+t_k=\tau} W'a_i a_k e^{b_n\tau}$，不能把不同投影、不同臂归一当作同一 $\tau$。
2. 原场时间取整必须使相同物理时点的误差可控。若只核到 $\epsilon_\tau$，则 (Q1) 的误差至多 $\sum |h_\tau|\epsilon_\tau$。若有同一可信域内整行响应的上端，允许直接用整行。原始行的方差与各单点误差的绝对和是两种不同的成本。
3. 时间紧段中 $n$ 可先固定，所需有限表先按真实 Wilson 提取匹配。只有匹配完成后才送 $n\to\infty$。所有有限阶的结论均以相应布局的上端为准。[muntz.py](muntz.py) 的 --order 生成等距表时按有理数给出合并系数和误差放大，不请求外部工具。大阶系数表可能很长。
4. 只有热谱支撑正且无标签混入时，才可把上端送入 [READER (49)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/READER.md)。在同一两点曲线上，归一化除以固定正读数不改变 (Q2) 第二行的指数。普通热圆上的正反跃迁以及零能差必须按各自真实布局另付。

## 4　反向对照

对 $C(t)=t^{-8}$，$m=0$，$b>0$ 时 (Q1) 的指数为 $4\sqrt b$，无需依靠估计 $C$ 的长时尾。在 $b=0$ 时选择 $j=4$，极限为
$$
  \frac1{2\pi\,7!}\int_{\mathbb R} s^{14}\prod_\nu(1+c_\nu^2s^2)^{-1}ds
         =-\frac1{2\cdot 7!}\sum_\nu c_\nu^{-15}
                     \prod_{\mu\ne\nu}(1-c_\mu^2/c_\nu^2)^{-1} .
$$
这个读数很小也不表示正隙。脚本同时核 $b=0$ 的有理极限和 $b=1$ 的实际有限阶行。它不是物理格生产数据。对原混合谱以极小系数加一个正无隙分量，每个有限阶仍任意接近有隙表，但足够晚的 (Q2) 由无隙分量决定。
