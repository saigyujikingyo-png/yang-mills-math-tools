# 原 \(SU(2)\) 扭转热迹在所有多项式格步上的作用

设 \(L_i\ge4,\ L=\max L_i=h^{-o(1)}\)，取 [PAIR](../spatial-clock77/PAIR.md) 的基本度量和任一二次型相同的忠实 Wilson 价格，\(E=\kappa E_0\)。给定非平凡中心特征 \(\chi\)，在被检测的轴中取一条最长轴 \(i\)。以下只在本页写
\[
 c=\sqrt V/L_i,\quad
 U(t)=2\Phi_i(2t)=F(t(\pi-t)),\quad M=F(\pi^2/4),\quad
 S(q)=c\int_0^\pi\sqrt{2(U(t)-q)_+}\,dt.
\]
\(T(q)=-S'(q)\) 用于 \(0\le q<M\)，\(T_0=T(0),\ T_b=T(M-)\)。
沿用 [TWIST (12)](../spatial-clock77/TWIST.md) 的 \(Z_0,Z_\chi\)，格步改为 \(n\ge2\)。\(Z_0\) 是平凡特征投影迹，\(Z_\chi\) 是平凡与指定扇区的迹差，具有正的扭转路径表示。令 \(u=nh\)，则对任一固定 \(C>0,\ n\le h^{-C}\)
\[
 \boxed{\displaystyle
  -h\log \frac{Z_\chi(B)}{Z_0(B)}
      =I(u)+O_*(h^{7/10}),\qquad
        I(u)=\min_{E\le q\le M}\{S(q)+(q-E)u\}.}                    \tag{R1}
\]
误差为对数乘 \(h\) 的绝对误差。特别在固定少数格步它可以比 \(I\) 大。

[CONVEX (C8)–(C16)](../small-coulomb78/CONVEX.md) 给 \(F',F''\) 至少为固定逆多项式，\(T\) 严格递减。由于 \(M\gtrsim 1/L\)，最终 \(M>E\)。最小点为
\[
   q_*=\begin{cases}
       M,& u\le T_b,\\
       T^{-1}(u),& T_b<u<T(E),\\
       E,& u\ge T(E).
   \end{cases}                                                     \tag{R2}
\]
(C24) 在 [CLOCK](../small-coulomb78/CLOCK.md) 已给 (R1) 的下端，来自真实两份谱的逐序配对。\(h\log n=O_*(h)\)。下证反方向。

## 1　从中间往返的原路径

令 \(\Gamma(t)\) 有 \(i\) 向常边 \(\exp(tH/L_i)\)，其他方向为单位，\(H\) 为单位虚四元数。单轴中心缝 \(\xi\) 送 \(\Gamma(t)\) 到与 \(\Gamma(\pi-t)\) 规范等价的表。先使 \(H\) 反号，再把缝沿该轴摊开即可。特别允许两端停在同一个 \(t=\pi/2\)。指定的末缝在正迹中权有固定正下端。

* \(u\le T_b\) 时，取整程 \(t=\pi/2\)。路径费用为 \(u M\)。
* \(T_b<u\le T_0\) 时，取 \(q\in[0,M)\) 使 \(T(q)=u\)。从较小的 \(U(t)=q\) 根 \(t_-\) 到较大根 \(\pi-t_-\)，用
  \[
            c\,\dot t=\sqrt{2(U(t)-q)} .
  \]
  时间由积分反演规定，端点不另停。积分动能加势能为 \(S(q)+q u\)。

这些路径均可用 [PIN (P2)–(P9)](../small-bridge77/PIN.md) 及 [KERNEL (K1)](../small-bridge77/KERNEL.md) 的小球证明。核对变化如下。

1. 格时取样给
\[
 \tfrac h2\sum|\Delta\Gamma/h|^2+h\sum_{\rm 内点} U(t_j)
              \le S(q)+q u+O_*(h).
\]
取驻峰时用 \(q=M\)。速度先增后减，最大值和总变差为 \(O_*(1)\)。同样有 \(u\le T_0=O_*(1)\)。频率的单调区间数有共同上端，频率标架、(K2) 的非线性修正仍取同一根 \(t/\pi\)。
2. (P3) 的近端时长仍为 \(O_*(h^{1/10})\)。若进入 \(t\le\pi h^{1/5}\)，则在此段 \(U(t)-q\ge(t-t_-)/P(L)\)，由 \(F'\) 的下端即得。反向同理，驻峰不进，取格步只多 \(O(h)\)。因而 (K6)–(K8) 的磁误差即使转折点随 \(h\) 变也仍为 \(O_*(h^{7/10})\)。电误差只需有界变差、相同标架和切换次数，(K9) 以下的证明逐式适用。配平价格的替换见 [PAIR §1](../spatial-clock77/PAIR.md)。
3. 在首片取距 \(\Gamma(t_-)\) 至多 \(h/4\) 的表，允许的末端规范变换有 Haar 测度至少 \(\exp[-O_*(1)]\)，使扭转末片距 \(\Gamma(\pi-t_-)\) 至多 \(h\)。例如在所选规范变换上逐点扰动 \(c' h/\sqrt V\)。首片小球的对数费用同阶。两端用 (K1) 对端点扰动的界，故受限迹除 \(\Lambda^n\) 的负对数乘 \(h\) 至多 \(S(q)+q u+O_*(h^{7/10})\)。

由二步迹和原谱非负，\(1\le Z_0(B)/\lambda_0^n\le e^{O_*(1)}\)。代入真空归一项 \(-uE+O_*(h^{4/3})\)，得到 (R1) 上端。此处取的是 \(q\ge0\) 的最小点，因此即使 \(0\le q<E\) 也可用。

## 2　多出的时间

置 \(n_0=2\lceil h^{-1/2}\rceil+\lceil T_0/h\rceil\)。当 \(T_0<u\le n_0 h\)，把零能完整路径匀比放慢，倍数 \(r=u/T_0=1+O_*(h^{1/2})\)。速度和近端费用的界不变。动能与势能的原积分各为 \(S(0)/2\)，故新费用为
\[
       \tfrac12(r+r^{-1})S(0)=S(0)+O_*(h).
\]
真空归一后是 \(S(0)-E T_0+O_*(h^{7/10})\)，由 (C16) 有 \(S(E)\ge S(0)-E T_0\)。在此段 \(I(u)=S(E)\)，上端成立。

在 \(n>n_0\) 时不要把路径全程再匀比拉伸。用 \(\mathcal B=\Pi B\Pi/\lambda_0\)，首函数 \(\psi\) 归一。按 [原真空桥 (7)](../spatial-clock77/CLOCK.md) 取中心井 \(\mathcal G\) 满足 \(\int_{\mathcal G}\psi^2\ge7/64\)，在 \(X,Y\in\mathcal G\) 上有
\[
           \mathcal B^{n_0}(X,\xi Y)\ge
             \psi(X)\psi(Y)\exp[(-S(0)+E T_0-O_*(h^{7/10}))/h].
\]
后段核非负且作为算子 \(\mathcal B^{n-n_0}\succeq\psi\psi^*\)。把上式与后段核相乘积分，利用 \(\xi\) 的作用与 \(\mathcal B\) 对易，
\[
 \begin{split}
 \operatorname{Tr}(U_\xi\mathcal B^n)
 &\ge\iint_{\mathcal G^2}
       \mathcal B^{n_0}(X,\xi Y)\mathcal B^{n-n_0}(Y,X)\,dX\,dY\\
 &\ge(7/64)^2 \exp[(-S(0)+E T_0-O_*(h^{7/10}))/h].
 \end{split}
\]
第二步对同一个测试 \(1_{\mathcal G}\psi\) 用算子序，未用点态谱下端。正迹中保留此缝即证 (R1) 余段。

## 3　时间门槛的两面

令 \(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)，并设
\[
             R_n=\frac{Z_\chi(B)}{n\delta_\chi\,Z_0(B)} .
\]
任一固定 \(0<\varepsilon<1/30\)，在 \(nh\ge(1+h^\varepsilon)T_0\) 且 \(n\le h^{-C}\) 时，对每个固定 \(M'>0\)，[CLOCK (C25)](../small-coulomb78/CLOCK.md) 给
\[
                          R_n=1+O_{M'}(h^{M'}).                     \tag{R3}
\]

提前取样时有相反的定量判断。令 \(\mathfrak c=S''(0+)/2\)，
\[
  S(q)=S(0)-T_0q+\mathfrak c q^2+O_*(q^3),
       \qquad 1/P(L)\le\mathfrak c\le P(L).
\]
展开由 [ACTION (1289)–(1290)](../small-shape77/ACTION.md) 给出，二阶导的定量下端也可直接对 (C15) 在 \(q=0\) 求导。割线写成 \(F'\) 沿所涉区间的均值，端点参数对 \(a=F^{-1}(q)\) 的导数为 \(1,1-v\)，故割线对 \(a\) 的导数至少为 \(\min F''/2\)。结合 (C8) 即得。

对任一固定 \(0<\gamma<7/20\)，设 \(T_0-nh=\ell\) 为正且 \(\ell=h^{\gamma+o(1)}\)。此时
\(q_*=\ell/(2\mathfrak c)+O_*(\ell^2)>E\)。用 (R1) 和 [第 77 轮 (3)](../spatial-clock77/CLOCK.md) 相减，
\[
 \boxed{\displaystyle
      h\log R_n=\frac{\ell^2}{4\mathfrak c}-E\ell
                   +O_*(\ell^3+h^{7/10})
            =(1+o(1))\frac{\ell^2}{4\mathfrak c}.}                 \tag{R4}
\]
因为 \(I(u)\) 非降，\(nh\le(1-h^\gamma)T_0\) 时 \(R_n\) 一致快于任意 \(1/h\) 的固定次幂增长。故用正扭转比除格步估计真实分裂的首阶交界就在 \(T_0/h\)。式 (R3) 与 (R4) 并未给出中间更窄窗口内的相对误差，也没有假设带正扭转权的路径积分自身是单个正谱 Laplace 变换。
