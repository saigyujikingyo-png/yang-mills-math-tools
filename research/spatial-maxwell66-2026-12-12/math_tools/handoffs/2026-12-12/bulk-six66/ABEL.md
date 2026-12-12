# 只在一对指定距离上有内积恒等式时的最优多项式界

普通圆可以自由选镜像距离，优先用 [KINETIC (670)–(672)](KINETIC.md)。本页解决限制更强的问题。只给一对相隔 \(d\) 的源、有限传播的多项式内积恒等式，以及有限多个动力学实测时刻的上端。距离矩阵和边界可以随盒改变，无需知道另一个 \(d\) 的内积。极限始终先在每个固定 \(d\) 上令 \(a\to0\)，再令 \(d\to\infty\)。

## 1　输入和输出

设 \(0\preceq X\preceq I\)，\(\|F\|,\|G\|\le1\)，对所有次数至多 \(n\) 的多项式有
\[
  \langle F,Q(X)G\rangle=M Q(0),\quad
            an\longrightarrow d+O(1),
\]
其中 \(O(1)\) 在 \(d\) 增大时有界。允许把收敛改为上下界相差 \(O(1)\)。假设两者相同的有限个实测时刻满足
\[
  \max_{H=F,G}\langle H,e^{-c_i d X/a^2}H\rangle
                          \le e^{-u_i d+o(d)},\quad c_i,u_i>0 .
\]
全部 \(o(d)\) 在先细化的限序下使用。若只知 \(G\) 的上端，反射与 \(X\) 对易且 \(F\) 为其镜像时自动有两项。取
\[
  \Phi(x)=\max_i(u_i-c_i x)_+
                    =\sum_{j=1}^k h_j(b_j-x)_+ .
\]
第二个表达把凸折线按各正折点的斜率跳变 \(h_j>0\) 分解，\(b_j>0\)。定义
\[
  N(L)=\frac2\pi\sum_j h_j\sqrt{(b_j-L)_+},\qquad
  L_*=\inf\{L\ge0:N(L)\le1\}.
\]
结论为
\[
 \boxed{\begin{split}
  |M|&\le e^{-\mathfrak m d+o(d)},\\
  \mathfrak m
    &=\frac2\pi\sum_{j:b_j>L_*}
                              h_j\int_{L_*}^{b_j}\frac{\sqrt y}{\sqrt{b_j-y}}dy\\
    &=\inf_{L>0}
       \left\{2\sqrt L+
        \int_L^\infty\Phi(x)\frac{\sqrt L\,dx}{\pi x\sqrt{x-L}}\right\}.
 \end{split}}                                                       \tag{674}
\]
对 \(X=B_{\rm kin}/p\) 和一次测量 \(c=p\tau,\ u=u_1\)，即
\(t=\tau d/a^2\)，有
\[
  \rho=\min\{1,\pi/(2\sqrt{p\tau u})\},\qquad
  \boxed{\quad \mathfrak m=\frac{2u}{\pi}
           \big(\arcsin\rho+\rho\sqrt{1-\rho^2}\big).\quad}        \tag{675}
\]
若同一对距离有正窗下端 (668)，排除 \(g_1<\mathfrak m\)。没有别处距离的附加输入时，这个指数对所有多项式都是最优的。[反射 Gibbs 链](SHARP.md) 给真实两色条件重抽的匹配例。它是非齐次自由链，因此不能作为十月 Wilson 轨迹的反例。

## 2　构造滤子

在 \(y>L_*\) 取有限测度
\[
                d\nu(y)=\sum_{j:b_j>y}
                         \frac{h_j}{\pi\sqrt{b_j-y}}\,dy .
\]
总质量 \(N(L_*)\le1\)。用 \(y=x+(b_j-x)\sin^2\theta\) 可见
\[
        2\int\sqrt{(y-x)_+}\,d\nu(y)\le\Phi(x),
            \quad x\ge0,\qquad
        2\int\sqrt y\,d\nu(y)=\mathfrak m.                          \tag{676}
\]
第一式在 \(x\ge L_*\) 取等。暂以有限个正原子 \(\nu_\ell\) 位于 \(y_\ell\) 逼近 \(\nu\)，总质量保持。这两个积分可以在全部 \(x\ge0\) 一致逼近，误差至多常数乘网宽的平方根。

第 \(\ell\) 个因子在 [归一 Chebyshev](KINETIC.md) 中取 \(\eta_\ell=a^2y_\ell\)，次数 \(n_\ell=\lfloor n\nu_\ell\rfloor\)。令 \(Q\) 为各因子的乘积，次数至多 \(n\)，\(Q(0)=1\)。对 \(0\le x\le1\)，
\[
 |Q_\ell(x)|
   \le 2\exp\left\{-2n_\ell\operatorname{artanh}\sqrt{\eta_\ell}
           +2n_\ell\operatorname{arsinh}
                 \sqrt{\frac{(\eta_\ell-x)_+}{1-\eta_\ell}}\right\}.
\]
这是在 \([-1,1]\) 上取模至多一，区间外直接写双曲余弦所得。每个因子在指数里有统一余项 \(O(n_\ell a^3)\)，因为余下两个根式至多为固定倍数的 \(a\)。取固定原子数先细化，再让 \(d\) 增大，最后使逼近误差趋零，得到
\[
   |Q(x)|\le
      e^{-\mathfrak m d+o(d)}
                  \big(1+\sum_i e^{u_i d-c_i d x/a^2}\big)
                         \quad (0\le x\le1).
\]
可等价地先对任意给定小误差构造固定原子数，把多出的固定倍数误差乘 \(d\) 写在指数中，最后送误差趋零。代入多项式内积并对 \(|Q(X)|\) 用 Cauchy，得 (674) 首行。

## 3　所有多项式的反向比较

令 \(w(x)=1+\sum_i e^{u_i d-c_i d x/a^2}\)，取 \(Q(0)=1\)，记
\[
           E_{a,d}=\inf_{\deg Q\le n,\ Q(0)=1}
                               \sup_{x\in[0,1]}\frac{|Q(x)|}{w(x)} .
\]
对任意 \(0<\ell<h\le1\)，将正实轴区间 \([\ell,h]\) 映为单位圆，使用
\[
         x(z)=(h+\ell)/2-(h-\ell)(z+z^{-1})/4,\qquad
         z_0=(\sqrt h-\sqrt\ell)/(\sqrt h+\sqrt\ell).
\]
则 \(x(z_0)=0\)，\(z^nQ(x(z))\) 是圆盘内解析多项式。在 \(z_0\) 对其对数模用 Poisson 上界，可直接把每个内部零点除以保边界模的 Blaschke 因子再用调和平均。边界零点由极限或局部对数可积处理。若在这段上 \(|Q|\le E w\)，有
\[
    -\log E\le 2n\operatorname{artanh}\sqrt{\ell/h}
       +\int_\ell^h\log w(x)
                    \frac{\sqrt{\ell h}\,dx}
                         {\pi x\sqrt{(x-\ell)(h-x)}} .            \tag{677}
\]
密度由 \((1-z_0^2)/|e^{i\theta}-z_0|^2=\sqrt{\ell h}/x(e^{i\theta})\) 换元得到，积分为一。另一种直接核对是先对每个 \(z-z_1\) 分别作圆周对数平均，内部零点只会使不等式向所需方向变化。

取 \(\ell=a^2L,\ h=1\)，把 \(\log w(x)\) 换成 \(d\Phi(x/a^2)\)，误差至多 \(\log(1+\#\{i\})\)。\(\Phi\) 支撑有界，先在固定 \(d\) 换元取极限，再除以 \(d\) 送大距离。得
\[
    \limsup_{d\to\infty}\limsup_{a\to0}(-\log E_{a,d})/d
        \le 2\sqrt L+\int_L^\infty \Phi(x)
                                  \frac{\sqrt L\,dx}{\pi x\sqrt{x-L}} .
\]
同一证明允许把原上确界区间改成 \([a^4,1-\varepsilon_d]\) 且 \(\varepsilon_d\downarrow0\)，用 \(h=1-\varepsilon_d\) 即可。

对单项 \(h_j(b_j-x)_+\)，积分在 \(b_j>L\) 时等于
\[
 \frac{2h_j}{\pi}
 \left(b_j\arccos\sqrt{L/b_j}-\sqrt{L(b_j-L)}\right),
\]
否则为零。含 \(2\sqrt L\) 的总式的导数是 \((1-N(L))/\sqrt L\)，故极小在 \(L_*\)，零点按右极限。用 \(L_*=0\) 或 \(N(L_*)=1\) 即得到 (674) 第二行的积分。与上一节的构造吻合，(675) 由单一折点直接代入。这是一项关于尺度和权重的最优性结论，不排除利用原场其它数据加强界。
