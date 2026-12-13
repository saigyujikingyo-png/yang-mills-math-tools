# 可任意靠近的时间节点，逆 Gram 的常数项

以下为本轮独立分析，使用 [MOMENT (M1)–(M3)](MOMENT.md) 的同一记号。在主结论中额外假设密度的高能增长至多多项式。主要用途是区分确定的指数率、阈下形状、系数选择和真实读数精度。本文不需要节点间距下界。

## 1　结果

设 $0<m<\infty$，$a=\sqrt m$，$A=2S,\ W=\sqrt A$。取

$$
  d\omega(m+x)=w(x)dx,\quad x>0,\qquad
  0<w(x)\le C(1+x)^d ,
$$

其中 $w$ 非降，$d\ge0$，没有阈点原子。定义 Poisson 平均

$$
  P_a(s)=\frac{a}{\pi(a^2+s^2)},\qquad
  \mathfrak w(a)=\exp\left(\int_{\mathbb R} P_a(s)\log w(s^2)\,ds\right)
  \in[0,\infty).
$$

当积分为负无穷，取 $\mathfrak w(a)=0$。则

$$
 \boxed{\quad
   \lim_n e^{4\sqrt{2 S m}}D_n
       = \frac{8\pi m}{C(2l)}\,\mathfrak w(\sqrt m) .
       \quad}                                                       \tag{K1}
$$

特别地，若 $w(x)\ge c x^\alpha$ 在阈上某小区间内成立，则右端为正。若改为 $w(x)=e^{-1/x}$ 靠近零，右端为零，但 [第 86 轮 (57)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/MUNTZ.md) 的 32 不变。$m=0$ 时 (K1) 的论证不用，见最后一节的反例。

这是一条半直线指数族的外点极值公式。若只关心按指数阶读 $m$，不必假定 (K1) 的多项式上端。对物理曲线，若另有短距 $C(t)\le C_0 t^{-N}$，利用密度非降，在 $[E,2E]$ 上积分便有 $\rho(E)\le e^2 C_0 E^{N-1}$，所以多项式上端可付。是否有正的 $\mathfrak w(a)$ 要单独检查。

## 2　化为外点赋值

把原试词的变量平移 $m$，系数同时乘相应的 $e^{-m t_i}$。新空间仍为 $\mathcal V_n$，原约束变成 $p(-m)=1$。记
$$
  L_n=\sup_{p\in\mathcal V_n\setminus\{0\}}
       \frac{|p(-m)|^2}{\int_0^\infty |p(x)|^2 w(x)\,dx}.
$$
则 $D_n^{-1}=C(2l)L_n$。证明需得
$$
  e^{-4Wa}L_n\longrightarrow 1/(8\pi a^2\mathfrak w(a)).                \tag{K2}
$$

用到两个标准半平面事实。上半平面 $H^2$ 用边界范数 $\int |F(s)|^2 ds$。点 $ia$ 的赋值范数平方为 $1/(4\pi a)$，可由正频 Fourier 表示和 Cauchy 等号直接算出。若 $v>0$ 几乎处处，$\log v$ 对 $ds/(1+s^2)$ 绝对可积，且 $v$ 至多多项式增长，则有解析无零点外函数 $D$ 使 $|D(s)|^2=v(s)$，$\log|D(ia)|^2=\int P_a\log v$。本处可直接把 Poisson 积分的一半加调和共轭取指数。将 $v$ 除以足够高次的 $(1+s^2)$ 可先作有界外函数，再乘回 $(z+i)$ 的相应幂。于是 $D$ 在闭上半平面逐有界区域有模上界，并有局部 $L^2$ 边界值。下文右半平面用旋转后的同一规范。[半平面 Hardy 空间的 Fourier 与边界事实](https://www.cmat.edu.uy/~mordecki/courses/medida2013/book.pdf#page=234)及 [Müntz–Legendre 基](https://people.tamu.edu/~terdelyi/papers-online/BEZmuntz.pdf)为背景。

## 3　上端的弧估计

本节假设 $\mathfrak w(a)>0$。取任意归一 $\int|p_n|^2w=1$ 的序列。首先

$$
                   \log^+\|p_n\|_{L^2(dx)}=o(\sqrt W).                \tag{K3}
$$

取 $\varepsilon=\delta/W$，$\delta>0$ 固定。右移 $\varepsilon$ 后平范数平方至多 $1/w(\varepsilon)$，故最左段上的平方积分由 [MOMENT (M2)](MOMENT.md) 至多为
$\varepsilon A e^{4\sqrt{A\varepsilon}+2u\varepsilon}/w(\varepsilon)$。由非降性及 $\int_0^1|\log w(s^2)|ds<\infty$，有 $\sqrt{\varepsilon}\log^-w(\varepsilon)=o(1)$。先令 $n\to\infty$，再令 $\delta\downarrow0$ 即得。

在上半平面取边界模平方为 $v(s)=|s|w(s^2)$ 的外函数 $D$，有 $|D(ia)|^2=a\mathfrak w(a)$。置
$$
            F_n(z)=D(z)\,e^{2iWz}p_n(z^2).
$$
其**实轴边界**范数平方为一。各 $F_n$ 在很远的虚轴可以增长，不能先验当作 $H^2$ 函数。取 $R=R_n\to\infty$，使
$$
       1+\log A+\log^+\|p_n\|_2=o(R),\qquad R=o(\sqrt W).
$$
在上半圆 $|z|=R,\ y=\Im z$，有常数 $C_u$ 给
$$
 \log^+|F_n(z)|\le
   O(1+\log A+\log^+\|p_n\|_2)+ C_u R^3/W+(C_u R^2-Wy)_+ .           \tag{K4}
$$

确实，对第 $j$ 个正交基，写 $B=2\sum_{i<j}t_i$。用 Laplace 变换 $F_j^{\rm basis}$ 在 $|\zeta|=D_j=\max(2u,\sqrt B/R)$ 上取 $e^{z^2\zeta}F_j^{\rm basis}(\zeta)$ 的留数和。积的对数去首项 $-B/\zeta$ 后绝对值至多 $u^2 B/[3D_j^3(1-u^2/D_j^2)]$。当 $D_j=\sqrt B/R$，$\Re(z^2\zeta-B/\zeta)$ 的最大值为 $2\sqrt B\, y$。若 $B\ge A/4$，误差为 $O_u(R^3/W)$。其余 $B$ 的首项至多 $Wy$，误差 $O_u(R^2)$。取 $D_j=2u$ 的小指标直接上控为 $O_u(R^2)$。周长抵消 $1/(\zeta+t_j)$ 的分母，余下常数乘 $\sqrt{2t_j}$。在正交基上用 Cauchy 得 $\sqrt A\|p_n\|_2$ 的因子。再乘外函数和 $e^{2iWz}$ 即为 (K4)。

从有界点观察，半圆弧的调和测度关于角度的密度为 $O(1/R)$，可由圆盘 Poisson 核减去镜像核得到，靠近实轴时也一致。末端正部仅占角宽 $O_u(R/W)$。所以 (K4) 的调和积分为 $o(1)$，特别最后两项各花 $O_u(R^2/W)$。直径部分的调和测度被整个半平面的 Poisson 测度支配。对 $\log|F_n|^2$ 作次调和比较，弧上只将正部另计，余下取零。再对对数使用 Jensen，有

$$
 |F_n(x+iy)|^2\le e^{o(1)}
       \left(\int P_y(x-s)|F_n(s)|^2 ds+O(1/R)\right).                  \tag{K5}
$$

误差对上半平面中任一固定有界区域一致，允许 $y\downarrow0$。严谨地可先对 $\log(|F_n|^2+\epsilon)$ 比较再去掉 $\epsilon$，每个 $n$ 只在有界半盘用局部有界解析函数的边界值。

## 4　为何常数里有额外的二

取 $F_n$ 边界弱收敛子列和上半平面内局部一致收敛的进一步子列，后者来自 (K5)。记解析极限为 $F$。在任意固定有限水平段积分 (K5)，再依次送 $n$ 和段长至无限，得 $F\in H^2$。两种极限的边界相同。对任一实轴光滑紧支撑 $\varphi$，由 Cauchy–Riemann 方程，
$$
 \left|\int [F_n(x+iy)-F_n(x)]\varphi(x)\,dx\right|
  \le\int_0^y\|F_n(\cdot+ir)\|_{L^2(\operatorname{supp}\varphi)}
                         \|\varphi'\|_2\,dr=O_\varphi(y)
$$
对充分大 $n$ 一致。先在内点取极限再降到边界即可。

实轴上的酉对合
$$
     U_n h(s)=e^{4iWs}D(s)h(-s)/D(-s)
$$
满足 $U_n F_n=F_n$，因 $v$ 为偶函数。由 Riemann–Lebesgue，$U_n$ 弱趋于零。故
$2\|F\|_2^2=\lim\langle F_n,F+U_nF\rangle\le\sqrt2\|F\|_2$，从而 $\|F\|_2^2\le1/2$。这一步保留了 $s,-s$ 两次覆盖。若只用 (K5) 给出的范数一，即多出一倍。

以 $p_n$ 为极值向量，在任一上极限列上作以上提取。在 $ia$ 用点值范数便有
$$
      \limsup e^{-4Wa} L_n\le \frac{1}{8\pi a^2\mathfrak w(a)} .          \tag{K6}
$$

## 5　逼近该常数的有限实时间组合

取 $c_\nu>0$ 两两不同、避开 $1/a$，常系数 $\alpha_\nu$。令
$$
 g(z)=\sum_\nu\frac{\alpha_\nu}{1+c_\nu z},\qquad
 R(h)=\sum_\nu\frac{\alpha_\nu}{h-c_\nu},
 \qquad g(z)=-R(-1/z)/z .
$$
这里 $R$ 是有理函数，已不使用上节的半圆半径。取整数 $D_0>d/2$，要求 $R(h)=O(h^{2D_0})$ 在零点，即 $g(z)=O(z^{-2D_0-1})$ 于无穷远。以 $B(z)=\prod_i(z-t_i)/(z+t_i)$ 组成

$$
 \widehat p_n(z)=\sqrt W\sum_\nu\alpha_\nu
                       \frac{B(z)-B(c_\nu W)}{z-c_\nu W}.                \tag{K7}
$$

分子消去正半轴极点，负极点全是简单的 $-t_i$，无穷远消失，故这是 $\mathcal V_n$ 中一把词的 Laplace 变换。

**负点的取值。** 在 $|z|=W/a$ 上取 $e^{-a^2z}\widehat p_n(z)$ 的留数和。$B(z)=\exp(-W^2/z+O(1/W))$ 一致，$B(c_\nu W)\le1$ 的减项在乘 $e^{-2Wa}$ 后指数小。置 $z=W e^{i\varphi}/a$，主项是
$$
 \frac{\sqrt W}{2\pi}\int_0^{2\pi}
      \frac{e^{i\varphi}}a R(e^{i\varphi}/a)
       e^{-2aW\cos\varphi}(1+O(1/W))d\varphi.
$$
在 $\varphi=\pi$ 作高斯缩放，余弧严格较小，得到
$$
             e^{-2Wa}p_n(-m)\longrightarrow
                         g(a)/\sqrt{4\pi a}.                           \tag{K8}
$$
对 $a$ 的正紧段且避开指定极点倒数，收敛一致。允许 $W$ 在 (K7) 的系数中换为正数 $W'$ 且 $W'/W\to1$，取积分圈仍用原 $W/a$。

**正半线的范数。** 在 $z=iW h$，$\sqrt W\widehat p_n(iW h)=B(iW h)R(ih)+o_{L^2(dh)}(1)$，因为每个 $B(c_\nu W)$ 指数小。对任意固定 $\tau$ 及 $h\ne0$，有
$$
 \frac{B(iW h+i\tau)}{B(iW h)}\longrightarrow e^{-i\tau/h^2}.
$$
用 Plancherel 计算 $\int_0^\infty e^{-i\tau x}|p_n(x)|^2dx$，作上述代换。两个 $R$ 及其平移之积有可积上端 $C/(1+h^2)$。故正测度 $|p_n(x)|^2dx$ 弱趋于 $|R(ih)|^2dh/(2\pi)$ 在 $h\mapsto1/h^2$ 下的推送，等价于 $|g(is)|^2ds/(2\pi)$ 在 $s\mapsto s^2$ 下的推送。

为换成 $w$，在频率 $y=W h$ 处，对每个 $1\le j\le D_0$，有
$$
 |\partial_y^j B(iy)|
  \le C_{j,l,u}\sum_{r=1}^j W^{2r}/(1+|y|)^{j+r}.
$$
对各因子对数求导，使用 $t_i\in[l,u]$，再乘回模一的 $B$ 即得。$|h|\le1$ 时，上端至多 $C |h|^{-2j}$。$R(ih)$ 的 $k$ 次导数为 $O(|h|^{2D_0-k})$。因此 $\sqrt W\,\partial_y^{D_0}\widehat p_n(iy)$ 在 $y=Wh$ 上的模，原点附近一致有界，无穷处为 $O(1/|h|)$。Plancherel 给 $\sup_n\int x^{2D_0}|p_n|^2dx<\infty$。$w$ 多项式增长次数严格小于 $2D_0$，单调函数的不连续点可数，极限测度无原子。于是

$$
           \int |p_n(x)|^2 w(x)dx \ \longrightarrow\
               \int_{\mathbb R}|g(is)|^2w(s^2)\,\frac{ds}{2\pi}.        \tag{K9}
$$

## 6　为什么足够的试词稠密

在右半平面取外函数 $V$，边界模平方为 $w(s^2)$。先设 $\mathfrak w(a)>0$。对 (K7) 许可的 $g$，$gV$ 在 Hardy 空间内。它们的闭线性包是全空间。事实上取 $b>0$ 避开 $a$，固定足够大的整数 $N\ge2D_0+1$，对 $k\ge N$ 用 $k-1$ 阶有限差逼近 $(z+b)^{-k}$。每次差分都是简单负极点的和，在无穷为 $O(z^{-k})$，在加权 $L^2$ 中由支配收敛逼近。故闭包含所有 $V(z)/(z+b)^k$，也包含 $V(z)/(z+b)^N$ 乘 $(z-b)/(z+b)$ 的任意多项式。

通过圆盘映射，这些是一个外函数乘普通多项式的像。把边界测度一同变换时多一个常数乘 $z+b$，只把 $N$ 减一。外函数的循环性也可直接证明。在圆盘上将外函数 $H$ 的边界模改成 $\max(|H|,\epsilon)$ 得 $H_\epsilon$，中心同相。$1/H_\epsilon$ 有界解析，$H/H_\epsilon$ 在单位球且中心值趋一，故趋一于 $H^2$。先径向缩放 $1/H_\epsilon$ 再用多项式一致逼近，就将 1 放入闭包。再乘单项式即得稠密性。

右半平面用 $ds/(2\pi)$ 的范数，赋值平方范数为 $1/(2a)$。由 (K8)–(K9) 对固定 $g$ 取下极限，再取稠密族的上确界，有
$$
 \liminf e^{-4Wa}L_n\ge
   \frac1{4\pi a}\,\frac1{2a |V(a)|^2}
    =\frac1{8\pi a^2\mathfrak w(a)}.
$$
若 $\mathfrak w(a)=0$，在 $w+\epsilon$ 上使用此下端，$L_n(w)\ge L_n(w+\epsilon)$。令 $\epsilon\downarrow0$，Poisson 平均的指数趋零，倒数发散。结合 (K6) 得 (K1)。每次选 $g$ 在取 $n\to\infty$ 之前，不需要任何节点间距下限。

## 7　核对与界线

* 对 $w=1$，$C(t)=e^{-mt}/t$ 且 $L_n=K_n(-m)$，故 $e^{-4Wa}K_n(-m)\to1/(8\pi m)$。把所有高度合并到同一高度时，换成 Laguerre 多项式极限也得到同一个数。[muntz.py](muntz.py) 用 $t_i=1+i/n$、$m=1$ 对完整 Gram 的平移逆和式作精确有理包围。
* 对 $w(x)=x^\alpha,\ \alpha\ge0$，$\mathfrak w(a)=m^\alpha$，因为 $\int P_a\log|s|=\log a$。故常数为 $8\pi m^{1+\alpha}/C(2l)$。这个常数只给整个热 Gram 的真实极小值。把旧表缩短或改为指定一行时，要改用 (K8) 与 (K9)。
* 对 $m=0$，取 $C(t)=1/t$，$D_n=l/S$，不使用 (K1)。一般阈点有原子时，(M4) 的层分解也要另付原子。带符号后验测度不在适用范围。
* 文中是解析证明。有限算术只检验留数、归一、数值极限的一些阶段和反例。没有把 Hardy 外函数或真实场匹配形式化。
