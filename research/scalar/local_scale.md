# 阶段二十七　低能态的局域制备半径

固定存在性构造的一个真空相，在实时间局域场多项式的共同定义域上取有限场词和 \(A\)。把每个字母的紧支撑包含在同一有界时空集 \(\mathcal O\) 中。取光速和 \(\hbar\) 为 1，记

\[
D=\operatorname{diam}(\operatorname{pr}_{\rm space}\mathcal O)
  +\operatorname{diam}(\operatorname{pr}_{\rm time}\mathcal O).
\]

设 \(\mu,\nu\) 分别是 \(A\Omega,A^\dagger\Omega\) 的正能四动量谱测度，\(\Sigma=\mu+\nu\)，\(M=\Sigma(\mathbb R^4)\)。可预先把 \(A\) 换为 \(A-\langle A\rangle I\)，以消去两边的真空贡献。对 \(0<Du<2\pi\)，有以下局域性推论，其中 \(\operatorname{sinc}(z)=\sin(z)/z\)。

\[
 \boxed{\quad
 \frac{\Sigma(0<H\le u)}{M}
 \ \le\ \min\!\left\{1,\frac{5}{2\pi}
          \frac{(Du)^2}{\operatorname{sinc}^2(Du/2)}\right\} .\quad}
\]

在分母非零时使用相对式。若 \(A=A^\dagger\)，左侧就是单个归一化向量 \(A\Omega\) 在该能窗中的概率。特别是，若概率至少为一半，则 \(Du>3/4\)。这个常数并无最优性主张。结论对任一相分别成立，给出一个单位态能以多大权重集中于低能窗所需的最小制备尺度。它也揭示了不一致性的一个具体来源。[原构造的抽象环带估计及其场词实现](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L43)

## 从原始常数恢复支撑尺度

当 \(|\mathbf x|>D+|t|\) 时，平移后的每一字母与伴随词中每一字母类空分离，真空交换子 \(K(t,\mathbf x)\) 为零。伴随只反转实时间场字母的次序并作共轭，支撑仍在 \(\mathcal O\) 内。将两份谱测度同时按 \(p\mapsto\tau p\) 推前，新交换子为 \(K(\tau t,\tau\mathbf x)\)，单位时间区间内的空间半径是 \(1+D/\tau\)。这属于谱变量的换元，对杨–米尔斯耦合随尺度的行为没有假设。

先直接采用原文件的 \(\text{annulus}\)，对能窗 \((u/2^{j+1},u/2^j]\) 精确求和 \(\sum_{j\ge0}4^{-j}=4/3\)。由 \(V_3=4\pi/3\) 和原傅里叶归一化 \((2\pi)^3\)，当 \(\tau u\le1\)，得到

\[
 \mu(0<H\le u)\ \le\ \frac{128}{27}\,
    M\,u^2\frac{(D+\tau)^3}{\tau}.
\]

取 \(\tau=D/2\) 得 \(32 M(Du)^2\)，适用于 \(Du\le2\)。恒等式 \(4(1+x)^3-27x=(2x-1)^2(x+4)\) 给出该项真正的最小值。这条较松的界完全沿用原来的环带常数。[源代码中的时间平均](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Average.lean#L20) · [原傅里叶约定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Distribution/Tests.lean#L47)

## 保留光锥时间截面并合并能窗

1. 对 \(K\) 取时间奇部 \([K(t,\mathbf x)-K(-t,\mathbf x)]/(2i)\)，再在 \(0<t<\tau\) 上取平均。固定 \(t\) 的奇部模至多为 \(M\)，空间支撑在半径 \(D+t\) 以内。原证明的傅里叶恒等式把平均变为两份正测度之和，权重是
   \[
   h(\tau E)=\frac{1-\cos(\tau E)}{\tau E}
       =\frac{\tau E}{2}\operatorname{sinc}^2(\tau E/2).
   \]
   第二份的空间动量反向，对径向测试没有影响。正能锥给出 \(|\mathbf p|\le E\)。
2. 对任意 \(0<v\le u\)，取径向光滑动量函数，在 \(|\mathbf p|\le v\) 等于 1，在 \(|\mathbf p|>(1+\epsilon)v\) 为零，且介于 0 和 1 之间。其空间傅里叶变换的模至多为 \(V_3(1+\epsilon)^3v^3\)。在真实时空支撑内积分后令 \(\epsilon\downarrow0\)，由正性得到
   \[
   \int_{0<E\le v}h(\tau E)\,d\Sigma
        \le \frac{V_3^2}{(2\pi)^3}M\,V_\tau v^3,\qquad
   V_\tau=\frac1\tau\int_0^\tau(D+t)^3\,dt.
   \]
3. 若 \(\tau u<2\pi\)，则 \(\operatorname{sinc}(\tau E/2)\ge\operatorname{sinc}(\tau u/2)>0\) 对整个所需能窗成立。于是 \(I(v)=\int_{0<E\le v}E\,d\Sigma\le c v^3\)，其中 \(c=2V_3^2 M V_\tau/[(2\pi)^3\tau\operatorname{sinc}^2(\tau u/2)]\)。写 \(1/E=1/u+\int_E^u v^{-2}dv\)，在非负测度下交换积分，有
   \[
   \Sigma(0<H\le u)=I(u)/u+\int_0^u I(v)v^{-2}dv
           \le\tfrac32c u^2 .
   \]
   取 \(\tau=D\)，代入 \(V_D=15D^3/4\) 即得上式。右侧在 \(0<Du<2\pi\) 的非截断部分单调。在 \(Du=3/4\) 处，仅用 \(\sin x/x\ge1-x^2/6\) 和 \(\pi>3\) 已得上界严格小于 \(1/2\)。

## 二次幂的可解检验

在四维自由无质量实标量场中，取实的时间三角函数，由两个归一化的 \([-d/2,d/2]\) 矩形函数卷积而成。空间先取原点，在最后用平滑紧支撑的近似恒等核平滑全部四个坐标。时间支撑直径是 \(2d\)，Fourier 变换是 \(\operatorname{sinc}^2(dE/2)\)。无质量壳层测度的径向部分正比于 \(p\,dp\)。所以极限局域探针的归一化能窗概率为

\[
 F(Du)=\frac{1}{4\log 2}\int_0^{Du/2}
     v\,\operatorname{sinc}^4(v/2)\,dv
       =\frac{(Du)^2}{32\log2}+O((Du)^4),\qquad D=2d.
\]

归一化跟随恒等式 \(\int_0^\infty\sin^4(x)x^{-3}\,dx=\log2\)。分部积分两次后用 \(\int_0^\infty(\cos(2x)-\cos(4x))dx/x=\log2\) 即可。平滑核取非负且积分为 1，其傅里叶变换模至多为 1；原范数的径向积分有限，故平滑探针在单粒子范数中收敛，支撑直径趋于 \(2d\)。也可固定一个积分非零的实四维光滑紧支撑测试，直接从零动量附近的壳层积分读出相同二次幂。因此积分公式的支撑近似不会人为产生这个幂次。[直接求积与常数检查](local_scale.py) · [局域制备的数学背景](https://arxiv.org/abs/1803.04993)

精确解说明，随 \(u\) 缩小而把局域探针放大到 \(1/u\) 的尺度，确实可以保留非零的低能权重。要排除这种行为，需要真实 Wilson 转移算子的动力学约束。有限个探针共享一个常数，或者仅增加局域交换子估计的幂次，都不能保证范数为一的多块叠加共享这个常数。[密集场词与整个哈密顿谱](phase_words.md)
