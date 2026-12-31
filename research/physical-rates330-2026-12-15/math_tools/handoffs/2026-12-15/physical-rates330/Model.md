# 偶数投影给出的四维整重数热表

2026-12-31。给定 \(M>0\)、\(M/2\le m\le M\) 和整数 \(J\ge2\)，下述同一张四维实热表满足 [Finite](Finite.md) 所用的固定层双向谱前件，且
\[
 b>0,\qquad d_{J+1}(s)\to M,\qquad
 \lim_{s\to\infty}-\frac{\log B(s)}s=m .
                                                                    \tag{11}
\]
表同时给出任意欧氏周期格的换基、联合空间及时间缝、正定平移热迹、实正半群和所有重数的 [POWER (1)](../../2026-12-14/physical-rigid103/POWER.md) 比较。它只检验固定层热谱命题。未实现四维 \(SU(2)\) Wilson 原场、指定相、同一历史中的峰序列或全零近零堆积。

## 1　对十六个符号求和

设 \(\Lambda\subset\mathbb R^4\) 为满秩周期格，\(V\) 为余体积，\(\xi:\Lambda\to\{1,-1\}\) 为群同态。定义
\[
 G_{m,\xi}(\Lambda)=\exp\!\left\{
 \frac{V}{32\pi^2}\int_0^\infty u^{-3}e^{-m^2u}
       \sum_{v\in\Lambda\setminus\{0\}} \xi(v)e^{-|v|^2/(4u)}\,du
                    \right\},\qquad
 H_m=\frac12\sum_{\xi}G_{m,\xi}.
                                                                    \tag{12}
\]
平凡同态的因子简写为 \(G_m\)。这里只删共同的零绕数。高斯和在 \(u\downarrow0\) 指数小，在 \(u\to\infty\) 至多多项式增长，故对数绝对收敛，在正紧形状上也如此。每项为正实数，正交换轴或任意整可逆换基只置换同态。特别是联合半周缝也使用同一个格。

取任意三维空间格基 \(X\)，在其张成的超平面上用正交坐标，写时间列为 \((t,X\theta)\)，空间列为 \((0,Xe_i)\)。用 \(e(x)=\exp(2\pi i x)\) 和 \(\epsilon\in\{0,\tfrac12\},\ \alpha\in\{0,\tfrac12\}^3\) 记同态
\[
 \xi(jt,X(n+j\theta))=e(j\epsilon+n\cdot\alpha).
\]
写 \(V_X=|\det X|\)，并置
\[
 \begin{split}
 I_m(r)&=\frac1{32\pi^2}\int_0^\infty u^{-3}e^{-m^2u-r^2/(4u)}du,\\
 C_{m,\alpha}(X)&=V_X\sum_{n\ne0}e(n\cdot\alpha)I_m(|Xn|),\\
 \omega_m(p)&=\sqrt{m^2+4\pi^2|X^{-T}p|^2}.
 \end{split}
\]
沿 [#329 Amplify §1](../physical-propagate329/Amplify.md) 的高斯求和，有
\[
 G_{m,\xi}=e^{t C_{m,\alpha}(X)}
       \prod_{p\in\mathbb Z^3+\alpha}
          (1-e^{-t\omega_m(p)}e(\epsilon+p\cdot\theta))^{-1}.        \tag{13}
\]
具体地，对每个 \(j\ne0\) 将带符号空间和作 Fourier 展开，得到
\[
 \sum_n e(n\cdot\alpha)e^{-|X(n+j\theta)|^2/(4u)}
  =\frac{(4\pi u)^{3/2}}{V_X}\!
   \sum_{p\in\mathbb Z^3+\alpha}
    e^{-4\pi^2u|X^{-T}p|^2}e(j p\cdot\theta).
\]
这里 \(\mathbb Z^3-\alpha=\mathbb Z^3+\alpha\)。正负 \(j\) 反号配对，剩下 \(t(4\pi)^{-1/2}\int_0^\infty u^{-3/2}e^{-\omega^2u-j^2t^2/(4u)}du=e^{-jt\omega}/j\) 于 \(j>0\) 成立，复原对数乘积。绝对和由 \(\sum_p e^{-t\omega_m(p)}<\infty\) 支付。

固定 \(\alpha\)，对两种 \(\epsilon\) 求平均，恰留下总占据数 \(\sum_p n_p\) 为偶数的有限支撑非负整数表。于是 \(H_m\) 是八个空间符号的直和，每份占据表计 **一份**。每份的热指数和平移标记分别为
\[
        C_{m,\alpha}(X)-\sum_p n_p\omega_m(p),
        \qquad \sum_p n_p p\in\mathbb Z^3 .                        \tag{14}
\]
后者为整数正是偶数投影的作用。每个平移迹均为整数角色的正权和，且由 (12) 对每个实缝都严格正。在固定空间，首指数总取自 \(\alpha=0\) 真空，因为对非零 \(\alpha\) 至少有一个 \(e(n\cdot\alpha)=-1\)，且 \(I_m>0\)。

**正半群及倍乘。** 若要求实函数上的保正半群，可在每个空间符号中为 \(p=0\) 取一个实高斯坐标（如存在），对每对 \(p,-p\) 取两个实高斯坐标。各坐标用独立标准高斯测度，频率 \(\omega\) 的热算子为
\[
    f(x)\longmapsto\mathbb E f(e^{-t\omega}x+
                              \sqrt{1-e^{-2t\omega}}\,Z),
       \qquad Z\sim N(0,1).
\]
它保正、自伴，半群律由独立高斯叠加给出。将生成函数 \(\exp(zx-z^2/2)\) 代入只把 \(z\) 换成 \(e^{-t\omega}z\)，故 Hermite 分次的第 \(n\) 级给权 \(e^{-tn\omega}\)。生成函数两两内积为 \(e^{zw}\)（实参数），给出正交性。与全部次数正交的函数乘高斯测度后 Fourier 变换为零，由生成函数的整性即知，故这些级完备。每对实坐标的平移为转角 \(2\pi p\cdot\theta\) 的旋转，将生成函数的两个参数改为共轭坐标，次数 \(n_+,n_-\) 给标记 \((n_+-n_-)p\)。各坐标共同反号在总次数 \(N\) 上乘 \((-1)^N\)，与恒等取平均为保正的偶数投影。空间整周期造成的共同反号因此在偶空间上消失。在有限坐标柱函数上取乘积，再按 \(L^2\) 收缩和柱函数稠密性延拓，乘正标量 \(e^{t C_{m,\alpha}}\) 并作直和，即得 (14) 的算子实现。乘积的正时迹有限由 (13) 保证。

对正整数 \(k\)，把所有占据数同时乘 \(k\) 是单射，在每个空间符号内保持偶数条件，把标记乘 \(k\)，激发费用乘 \(k\)。相对全表首指数的各分量真空差非负且保持不变。因此同标记内按重数排序的每个费用满足 \(E_{j,\chi^k}\le k E_{j,\chi}\le k^2 E_{j,\chi}\)，对任一有限平移限制也成立。下文的独立因子与直和均保留这一单射。

## 2　两份真空和另一种粒子

先取 \(J=2\)，定义
\[
              Z(\Lambda)=h+G_M(\Lambda)H_m(\Lambda),\qquad
                       h\in\mathbb Z_{\ge0}.                       \tag{15}
\]
\(h\) 是可选的零指数、零标记份数。沿所有直角边同时趋无穷，(12) 对数除体积趋零，对每种同态由无符号和支配，故全无穷压强为零。

现在 \(X=\operatorname{diag}(s,1,1)\)，写 \(\alpha=(\delta,\kappa)\)，\(\kappa\in\{0,\tfrac12\}^2\)。有
\[
 \begin{aligned}
 q_m(\kappa)&=\sum_{l\in\mathbb Z^2\setminus\{0\}}e(l\cdot\kappa)I_m(|l|),\qquad q_m=q_m(0)>0,\\
 C_{m,\alpha}(X)&=s q_m(\kappa)
 +s\sum_{j\ne0,\ l\in\mathbb Z^2}
       e(j\delta+l\cdot\kappa)I_m(\sqrt{j^2s^2+|l|^2}).
 \end{aligned}
\]
对 \(\kappa\ne0\) 有 \(q_m(\kappa)<q_m\)。记第二项在 \(\kappa=0\) 时为 \(R_{m,\delta}(s)\)，一般时绝对值至多 \(R_{m,0}(s)\)。对两根横向用高斯 Fourier 展开再换元 \(u=s|j|e^z/(2a_l)\)，得
\[
 R_{m,\delta}(s)
 =\sum_{j\ne0,\ l\in\mathbb Z^2}
     e(j\delta)\frac{a_l}{4\pi |j|}
          \int_{\mathbb R}e^{-z-s|j|a_l\cosh z}\,dz,
      \qquad a_l=\sqrt{m^2+4\pi^2|l|^2}.
\]
固定 \(m\)，最小频率在 \(j=\pm1,l=0\)，其余与 \(m\) 有正间隔。由 \(\cosh z\ge1+z^2/2\) 及频率的多项式计数，余和指数较小。主项用 \(z=w/\sqrt{ms}\) 作支配收敛，故
\[
 R_{m,0}(s)\sim D_m(s),\qquad R_{m,1/2}(s)\sim-D_m(s),\qquad
 D_m(s)=\sqrt{m/(2\pi s)}\,e^{-ms}.                                 \tag{16}
\]
在无符号情形，用 \(u=s^2v\) 也得
\[
 s R_{m,0}(s)=\frac1{8\pi}\sum_{j\ne0,l}
          \int_0^\infty v^{-2}e^{-s^2a_l^2v-j^2/(4v)}dv.
\]
所以 \(s R_{m,0}(s)\) 非增，固定另外两根正旁观边时只需在 \(a_l\) 中改用对应的对偶长度。

由 (14)–(16)，\(b=q_M+q_m>0\)，\(B(s)=R_{M,0}(s)+R_{m,0}(s)>0\)。首簇两份均为平凡角色真空，相对于 \(bs\) 的热指数为
\[
             R_{M,0}(s)+R_{m,0}(s),\qquad
             R_{M,0}(s)+R_{m,1/2}(s).
\]
其余符号真空有线性费用，平台若有也如此。保留的两种真空上，普通因子 \(G_M\) 首个激发费用为 \(M\)，取零动量即可，符号因子因投影首个激发费用至少 \(2m\ge M\)。故充分大时恰有 \(d_3(s)=M-B(s)\)。同时对角迹有界，由 (13) 中每种符号的 \(\sum_p e^{-s\omega_m(p)}\le C(1+s)e^{-ms/2}\) 即得。此式可将指数一半用于质量，另一半以 \(s\omega_m(p)\ge c(|p_1|+s|p_2|+s|p_3|)\) 求和。于是 (11) 成立。在 \(m<M\) 时两份的一次主项正负相消，平方和则在率 \(2m\) 上相加。

## 3　任意给定的份数

\(J>2\) 时选整数 \(N\) 使 \(Nq_M>b\)，置 \(\Delta=Nq_M-b>0\)。在 (15) 上再加
\[
                  (J-2)e^{-\Delta V}G_M(\Lambda)^N .
\]
这是同一周期格上的直和，\(\Delta\) 为所加分量的固定体积能量，所有切向使用同一数值。全无穷压强仍为零。每一份新增真空热指数为 \(bs+N R_{M,0}(s)\)，新增第一激发与各自真空间隔 \(M\)。故
\[
 B(s)=\max\{R_{M,0}(s)+R_{m,0}(s),\ N R_{M,0}(s)\},\qquad
 d_{J+1}(s)=M-B(s)\quad(s\text{ 充分大}).
\]
这保留 \(s B(s)\) 非增和 (11)。对于任意另外两根旁观边，同样先取各分量热顶的最大无穷斜率。各自减去此共同斜率再乘 \(s\) 后，余项是非增函数加非正系数乘 \(s^2\)，取最大值仍非增。

特别地，固定层的正谱、正核、整数重数及全部格换基允许任意中间率。用这些例子不能推出指定 Wilson 史也出现中间率。
