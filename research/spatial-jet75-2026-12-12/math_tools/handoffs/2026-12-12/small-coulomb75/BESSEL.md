# 同一个 \(SU(2)\) 中首差阶任意高的忠实表示

取基本表示，归一迹 \(c=\cos t\) 对 \(t=|\log U|\)。对任意固定 \(n\ge2\)，定义
\[
 \begin{split}
 E_n(c)&=2^{-n}\{(1+c)^n+(1-c)^n\},\\
 O_n(c)&=2^{-n}\{(1+c)^n-(1-c)^n\},\\
 \chi_E(c)&=\tfrac12 c+(\tfrac12-\tfrac1n)+\tfrac1n E_n(c),\\
 \chi_O(c)&=\tfrac12 c+(\tfrac12-\tfrac1n)+\tfrac1n O_n(c).
 \end{split}                                                       \tag{B1}
\]
它们是两份真实有限维酉表示的归一迹。\(c^j\) 是基本表示第 \(j\) 张量幂的归一迹。两种二项展开都是非负有理权的混合，权重和为一。以 \(n2^{2n}\) 作共同总维数，每个 \(c^j\) 的权重乘总维数再除 \(2^j\) 都是非负整数。两份表示都含基本表示，故忠实，不需要改变中心或全局群。并且 \(\chi_E'(1)=\chi_O'(1)=1\)，故两边裸参数、李群度量均相同。

以 \(S_\bullet=1-\chi_\bullet\)，则
\[
 S_O-S_E=\frac{(1-c)^n}{n2^{n-1}},\quad
 \Phi(X)=\frac{|X|^{2n}}{n2^{2n-1}},\quad
 \boxed{\ \rho_\Phi=\frac{(2n+1)!!}{3\cdot4^{n-1}}\ >0.\ }           \tag{B2}
\]
最后用 \(\mathbf E\Delta\Phi(G)=\mathbf E[G\cdot\nabla\Phi(G)]=2n\,\mathbf E\Phi(G)\)，三维标准高斯的 \(2n\) 次径向矩是 \((2n+1)!!\)。由 [RECTANGLE (R5)–(R6)](RECTANGLE.md)，尽管两作用到 \(2n-1\) 次完全相同，两个真实归一转移对同一正慢簇相对真空的各支在 \(\kappa\beta^{1-n}\) 阶严格分离。此处 \(n\) 先固定，再取弱裸耦合极限。

## 1　基本 Wilson 电核的精确角色积分

本节用一根未投影的边作独立核对，不把物理约束后的边当成独立角色。取最高权 \(j\in\mathbb Z_{\ge0}\)，归一角色为
\(\chi_j(t)=\sin((j+1)t)/((j+1)\sin t)\)，角概率为 \((2/\pi)\sin^2 t\,dt\)。
置
\[
 Z_j(\beta)=\int \chi_j(t)e^{-\beta(1-\cos t)}\,d\mu,\qquad
 I_m(\beta)=\frac1\pi\int_0^\pi e^{\beta\cos t}\cos(mt)\,dt.
\]
积化和差再分部积分得
\[
 \begin{split}
 Z_j&=\frac{e^{-\beta}}{j+1}(I_j-I_{j+2})
             =\frac{2e^{-\beta}}{\beta}I_{j+1},\\
 (-\partial_\beta)^n Z_j
  &=\frac{e^{-\beta}}{j+1}\sum_{m=-n}^n
         \frac{(-1)^m}{2^n}\binom{2n}{n+m}
         (I_{|j+m|}-I_{|j+2+m|}).
 \end{split}                                                       \tag{B3}
\]
因为求导只插入 \((1-\cos t)^n\)，对其 Fourier 展开即可。原边相对于平凡角色的归一电传递值为 \(Z_j/Z_0\)。给单边原价格加 \(\eta(1-\cos t)^n\)，其负对数对 \(\eta\) 在零处的导数恰为
\[
   \beta^{1-n}\big(R_{j,n}-R_{0,n}\big),\qquad
 R_{j,n}=\beta^n(-\partial_\beta)^n Z_j/Z_j.
\]
(B1) 的比较另有共同价格与基本 Wilson 之间的四次项。它们对首差插入的影响从额外 \(\beta^{-1}\) 起，这已高于 [RECTANGLE](RECTANGLE.md) 所需的相对 \(\kappa\) 阶。

令 \(p=(j+1)/\sqrt\beta\)。对 \(p\) 在任意固定有界区间内，直接缩放角积分给
\[
 R_{j,n}=P_n(p^2)+O_n(\beta^{-1}),\qquad
 \sum_{n\ge0}\frac{z^n}{n!}P_n(t)
     =(1-z)^{-3/2}\exp\left(-\frac{tz}{2(1-z)}\right).              \tag{B4}
\]
上端常数可依赖 \(p\) 的范围。确实，置 \(t_{\rm angle}=u/\sqrt\beta\)，
\(\chi_j(t_{\rm angle})\sin^2(t_{\rm angle})
 =\beta^{-1}u^2\operatorname{sinc}(pu)\operatorname{sinc}(u/\sqrt\beta)\)。
\(1-\cos t_{\rm angle}\ge 2t_{\rm angle}^2/\pi^2\)，故缩放后可对各因子取首项，误差以 \(\beta^{-1}\) 乘固定多项式和 Gaussian 控制。三维球面上 \(e^{{\rm i}p G_1}\) 的径向条件期望正是 \(\operatorname{sinc}(p|G|)\)，因此
\[
 P_n(p^2)=e^{p^2/2}\mathbf E\left[
             \left(\tfrac{|G|^2}{2}\right)^n e^{{\rm i}pG_1}\right].
\]
对 \(z\) 在 0 邻域按指数母函数求和得 (B4)。指数衰减给出的分母在所取 \(p\) 范围有正下端。这个局部极限只用于辨认已知的多项式，下面对所有动量的高斯平均使用多项式本身，无需把有界 \(p\) 的余项移入无界积分。

## 2　非常值动量如何改变电系数

在根切片的零场首项，投影已将规方向的 Fourier 动量设为零。把快位移的标准卷积作 Fourier 变换，在两侧放相同的磁半权快首向量。实际快动量是横向 Gaussian，每个非零动量 \(p\) 的协方差是
\(\tanh(\omega/2)P_h(p)\)。这是因为每个实振子的磁半权乘首向量后宽度为 \(e^\omega-1\)，Fourier 变换的模平方再乘标准动量卷积因子 \(e^{-|\eta|^2/2}\)，得到精度 \(1+2/(e^\omega-1)\)。故每边动量的色协方差为 \(\sigma I_3\)，其中
\(\sigma=1-s_{0i}\)。等价地，直接在 (R2) 的 Gaussian 积分中把 \(v+D b\) 反变换，规方向积分只保留零纵向动量。两种计算均保留常值位移。

由 (B4) 的多项式恒等式，对 \(Z\sim N(0,\sigma I_3)\) 和实 \(a\) 有
\[
  \mathbf E_Z P_n(|Z+a|^2)
      =(1-\sigma)^n P_n(|a|^2/(1-\sigma)).
                                                                    \tag{B5}
\]
只须对母函数作一次带平移的 Gaussian 积分。又
\[
         2P_n'(0)=-\tfrac{2n}{3}P_n(0),\qquad
               P_n(0)=(2n+1)!!/2^n.
\]
代 (B2)，(B5) 对 \(a\) 的 Hessian 除以 \(n2^{n-1}\) 正是
\(-\rho_\Phi s_{0i}^{n-1}I_3\)。每边的慢 Fourier 位移为 \(a=u k_i/\sqrt V\)。同向 \(V\) 条边相加，忽略与慢动量无关的标量，得到负对数的电项
\(-\kappa\beta^{1-n}\rho_\Phi s_{0i}^{n-1}|k_i|^2/2\)，和 (R1) 一致。若只在基本 Wilson 单边上取固定角色的比值，再将结果当成所有慢电项，会错过 \(s_{0i}^{n-1}\) 因子。

## 3　四次首差的再核对

取 \(n=2\)，奇支就是基本表示，偶支是 \(\chi_E=c/2+(1+c^2)/4\)。有 \(\rho_\Phi=5/4\)。沿用 [第 73 轮 SCALAR (E23)](../small-coulomb73/SCALAR.md) 的 \(t_\rho\)。当群度量固定，四次表示差满足
\(\mathbf E\Phi(G)=-\delta t_\rho/8\)，故 \(\rho_\Phi=-\delta t_\rho/(2d)\)。从 [MOMENT (E28)](../small-coulomb73/MOMENT.md) 的 \(b_i\) 可立即读出
\(\delta b_i=-\rho_\Phi s_{0i}\)，所有其余动能项与表示无关。这也和 (B5) 及 (R2) 的系数一致。

[check.py](check.py) 用整数重数验证 (B1)，将 (B4) 与对 \(\beta^{-3/2}e^{-(j+1)^2/(2\beta)}\) 求导得到的多项式递推逐项比较，并以有理系数直接完成 (B5)。另在有限 \(\beta\) 对 (B3) 用正项 Bessel 级数夹逼。该有限角色检验与真转移上的慢谱对应是不同步骤。
