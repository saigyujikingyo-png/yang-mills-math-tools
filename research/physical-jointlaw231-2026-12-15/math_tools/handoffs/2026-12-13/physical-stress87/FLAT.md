# 有隙和无隙的正张量二点可有完全相同的短距渐近

本例加强 [EXPOSED §3](EXPOSED.md) 对紫外首项的检验。构造两套守恒、正谱、真空剔除的四维应力二点。一套的 \(m_D=m_2=1\)，另一套的 \(m_D=m_2=0\)。它们保留两个真实的紫外二点首项，并且**任一张量分量的差及其任意固定阶位置导数均比短距的任意幂小**。第二套可任选 \(\kappa>1\) 达到 [MASS §5](MASS.md) 的临界对数例，还可选择是否存在非零纵向光锥。它们不是两套实际 Wilson 多点函数。以下结论只检验从二点短距渐近向长距延伸的推理。

## 1　带对数矩的显式有符号修正

定义整函数
\[
      P(z)=(1-z)\prod_{n=1}^\infty (1-2^{-n}z)^2
                         =\sum_{k\ge0}a_k z^k .
\]
乘积在紧集上一致收敛，系数按 \((-1)^k\) 交替，且
\(\sum |a_k|R^k=P(-R)\)。\(P(1)=0\)，在每个 \(2^n,\ n\ge1\) 都至少二重为零。对 \(\delta>0\) 写 \(d\lambda_\delta=\mathbf1_{0<s<1}s^{\delta-1}ds\)，以 \(D_r\) 表示 \(s\mapsto rs\) 的推前，令
\[
       \mu_\delta=\frac1{P(2^{-\delta})}
                     \sum_{k\ge0} a_k D_{2^k}\lambda_\delta .
\]
固定 \(\delta\) 后各非负整数次绝对矩均有限，且 \(\Re z>-\delta\) 时
\[
           \int s^z d\mu_\delta(s)=
                  \frac{P(2^z)}{(z+\delta)P(2^{-\delta})}.       \tag{102}
\]
于是在 \(n\ge0\) 的幂矩为零，在 \(n\ge1\) 的 \(s^n\log s\) 矩也为零。

在 \(0<s<1\) 密度恰为 \(s^{\delta-1}\)。在 \(2^{j-1}<s<2^j,\ j\ge1\) 时，密度为
\[
     \frac{s^{\delta-1}}{P(2^{-\delta})}\sum_{k\ge j} a_k 2^{-k\delta}.
\]
由于 \(\prod_{n\ge1}(1-2^{-n})\ge\frac12(1-\sum_{n\ge2}2^{-n})=1/4\)，有 \(P(2^{-\delta})\ge\min(1,\delta)/32\)。后一段的密度绝对值因此被
\[
                \frac{32}{s\min(1,\delta)}\sum_{k\ge j}|a_k|     \tag{103}
\]
支配。此处对 \(\delta>1\) 也适用，因 \(s\le2^k\)。

固定 \(\kappa>1\)，记
\[
       \mu=\frac1{\Gamma(\kappa)}
              \int_0^\infty \delta^{\kappa-1}e^{-\delta}
                                     \mu_\delta\,d\delta .
\]
低端总变差的内层积分为 \(1/\delta\)，高端用 (103)。故定义及 (102) 给出的全部幂矩和对数矩消去均合法。低端密度恰为 \(1/[s\log^\kappa(e/s)]\)。

另有 \(\mu_0^\circ=\lim_{\delta\downarrow0}\delta\mu_\delta\)，极限为有限测度的弱极限。低端给 \(\delta_0\)，高端在上面的第 \(j\) 段给密度
\[
               \frac{\sum_{k\ge j}a_k}
                    {s\log2\prod_{n\ge1}(1-2^{-n})^2}.
\]
在 (103) 乘 \(\delta\) 后可支配过限，所有幂矩和正整数阶对数矩仍为零，后者取 \(s^n\log s=0\) 在零点的连续值。

令 \(\omega=\mu+\beta\mu_0^\circ,\ \beta\ge0\)。有
\[
 \boxed{\displaystyle
     \int s^n d\omega=0\ (n\ge0),\qquad
     \int s^n\log s\,d\omega=0\ (n\ge1).}                         \tag{104}
\]
因 \(P(-1)\le2 e^2<18\)，在 \(s\ge1\) 上密度绝对值至多
\(B=576(1+1/(\kappa-1)+\beta)\)，且在无穷远快于任一固定逆幂。更细地，由 (103) 求和以及 \(P(-2^n)\le\exp(C(n+1)^2)\) 得
\[
          \int (1+s^n)\,d|\omega|(s)\le \exp(C'(n+1)^2).
\]
乘积的估计只需在 \(j\le n\) 用 \(1+2^{n-j}\le2^{n-j+1}\)，在 \(j>n\) 用 \(\log(1+2^{n-j})\le 2^{n-j}\)。

## 2　两套正谱

用 [LIFT (5)](LIFT.md) 和 [LONGITUDINAL §2](LONGITUDINAL.md) 的单位，\(d\nu_2=s^{-2}d\sigma,\ d\nu_0=s^{-2}d\rho\)。把 \(\nu_2\) 临时扩至 \(s=0\)，该原子 \(b\) 解释为纵向光锥 \(c=4b/3\)，不计入正质量 \(d\sigma\)。取 \(g=\dim\mathfrak g,\ d_0=g/(160\pi^2)\)。令
\[
   d\nu_{2,+}=d_0\mathbf1_{s\ge1}ds,\qquad
   \nu_{2,-}=\nu_{2,+}+\varepsilon\omega,\quad
   0<\varepsilon\le d_0/(2B),\qquad
   d\nu_{0,\pm}=\frac{g\,\mathbf1_{s\ge e^2}}{16\pi^2\log^2s}\,ds .
\]
(103) 保证两套均正，且 \(s\ge1\) 上的自旋二密度至少为 \(d_0/2\)。它们在正质量低端的逆二次矩均有限，且具有同一真实紫外首项。第一套的两种剪切阈均为 1，第二套均为零。第二套有 \(c=4\varepsilon\beta/3\)，变换 \(W\) 的低端与 [MASS §5](MASS.md) 的模型只差正常数 \(\varepsilon\)，故 \(\mathcal V\to V(6)\)，并有 \((\mathcal V-V(6))\log t\to\kappa V'(6)\)。两套都符合 (56)、(57)、(67)、(98) 的定量约束。低端对数谱一侧可直接用 [SEPARATION §末](SEPARATION.md) 的第 III 组估计，有隙一侧 \(d>2\) 时 \(H(dR)\) 至少按 \(e^{-dR}\) 乘多项式衰减，在 (56) 取 \(M\le1+ (d-1)/2\) 用指数项，较大的 \(M\) 用固定质量窗。在 (57)、(67)、(98) 使用固定质量窗的逆幂下界即可。

## 3　全张量在短距平坦

在任意分离点 \(x\)，两点张量的差为固定系数乘以下函数及其至多四阶位置导数的有限线性组合
\[
       I_p(y)=\int s^p\Delta(|x|;s)d\omega(s),\qquad
                       y=|x|^2/4,\quad p=0,1,2 .
\]
这是因为自旋二极化是两个 \(p_\mu p_\nu-s\eta_{\mu\nu}\) 的乘积，此处动量指标与 \(I_p\) 的整数下标无关。光锥的解释也恰为同一多项式在 \(s=0\) 的值。

令 \(F_p(v)=\int s^p e^{-vs}d\omega(s)\)。四维热核给
\[
          I_p(y)=\frac1{16\pi^2}\int_0^\infty
                               v^{-2}e^{-y/v}F_p(v)\,dv .
\]
可先对四维标量谱的 Euclidean Fourier 核 \((|\zeta|^2+s)^{-1}\) 用指数积分和高斯变换，也可先对时间频率积分得到 (1) 所用的 \(\Delta\)。由 (104)，\(F_p\) 在 \(v=0\) 处平滑且所有导数都为零。在 \(v\ge1\) 上每个固定导数有界。故 \(I_p(y)\) 平滑延至 \(y=0\)。其第 \(n\) 导数在 0 的值正比于
\[
 \begin{split}
    \int_0^\infty v^{-n-2}F_p(v)\,dv
       &=\frac1{(n+1)!}\int_0^\infty
                            \frac{F_p^{(n+1)}(v)}v\,dv\\
       &=\frac{(-1)^{n+2}}{(n+1)!}
                         \int s^{p+n+1}\log s\,d\omega(s)=0 .
 \end{split}
\]
第一次等号分部积分 \(n+1\) 次，所有边界均为零。第二次先在 \(e^{-vs}\) 中减去 \(e^{-v}\)，由零幂矩允许，再用 \(\int_0^\infty (e^{-vs}-e^{-v})dv/v=-\log s\)。绝对积分以 \(|\log s|\) 代替即得，在零点因 \(s^{p+n+1}\) 而无贡献。所需正整数阶对数矩恰由二重零点支付。

甚至在 \(0\le y\le1\) 上有 \(\sup|I_p^{(n)}(y)|\le\exp(C''(n+1)^2)\)。只需在 \(v\le1\) 处用 (104) 减掉 \(e^{-vs}\) 到 \(n+1\) 阶的 Taylor 多项式，以 \(v^{n+2}\int s^{p+n+2}d|\omega|/(n+2)!\) 控制 \(F_p(v)\)，再用第 1 节的矩界。由 Taylor 余项取阶数为 \(\log(1/y)\) 的足够小的固定倍数，对任一固定位置多重指标 \(\gamma\) 得
\[
   \boxed{\displaystyle
     \left|\partial_x^\gamma
       [\,\langle J_{ab}(x)J_{cd}(0)\rangle_-
             -\langle J_{ab}(x)J_{cd}(0)\rangle_+\,]\right|
       \le C_\gamma \exp[-c_\gamma \log^2(1/|x|)]}                \tag{105}
\]
于充分小的正距离成立，\(c_\gamma>0\)。若只给这些模型分别按高斯 Wick 因子化，同样的短距差界会保留在各固定阶的整体缩小分离构形上。但这些高斯场没有原应力生成平移的多点 Ward 或真实的高点紫外匹配。

所以即便二点短距的**全部渐近数据**相同，真空剪切谱阈也可在零与一之间改变。任一正开时间区间的精确函数值仍由解析唯一性固定阈值，和 [MUNTZ](../physical-shear86/MUNTZ.md) 并不冲突。本例没有否定使用同一场词 OPE 的强余项、真实四点约束或直接的原格有符号行。

