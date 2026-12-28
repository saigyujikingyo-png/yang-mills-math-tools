# 一次错号率与两种环区的四次幂

2026-12-17。沿 [CR1–11](ROOT.md) 与 [CR19–21](ERROR.md)。以下给一条更强的双边曲线。只要两种交比门槛 \(k_1,k_2\ge1\) 满足 \(k_1=o(M^2),\, k_1 k_2=o(M^4)\)，则
\[
 \boxed{
 \sqrt{\Pr_1(D_1>k_1)}+\sqrt{\Pr_2(D_2>k_2)}\ge1-o(1).
 }                                                             \tag{CR26}
\]
两份概率可以独立测。第一种完全无条件。第二种先给两张指定截面落在环区内的原边，两根再独立抽，始终按这些边的实际边缘平均。该结论允许将第二种门槛提高到略低于四次幂，同时缩小第一种门槛。它也可以与 [CR23](ERROR.md) 的两档和式取交。

## 1　行列方向不同的两个收缩

对每一种，先给各自的 \(m_i\)。真实内侧记录记 \(s\)，外侧记 \(t\)，各含自己的壳，且只加这些壳外各自一侧的边。第一种包括 \(H_1\) 与 \(Y\)，第二种包括 \((U,H_2)\) 与 \((V,Y)\)。记两边缘 \(\alpha,\lambda\)，联合律对边缘积的密度 \(\Lambda=e^{L_i}\)。扩展不改变密度比，这是 CR3 的两次分隔。此页的 \(s,t\) 与物理时长无关。

若 \(A(s,t)=\sqrt{a(s,t)b(s,t)}\)，
\[
 \int a(s,t)d\lambda(t)\le1\quad\forall s,\qquad
 \int b(s,t)d\alpha(s)\le1\quad\forall t ,
\]
则 \(\|A\|_{L^2(\lambda)\to L^2(\alpha)}\le1\)，因为双线性积分用 \(\sqrt a\,f(s)\) 与 \(\sqrt b\,g(t)\) 作 Cauchy。各处只需几乎处处，无须同一正函数同时按两侧归一。取
\[
 \begin{array}{c|cc|c}
     & a & b & A\\ \hline
   1 & \Lambda &R/p_Y&\sqrt{\Lambda R/p_Y}\\
   2 &{\bf1}_G/R &\Lambda &{\bf1}_G\sqrt{\Lambda/R}
 \end{array}                                                    \tag{CR27}
\]
\(R=r_Y(m,V)\) 取 CR4 的同一个原后验。第一行中 \(m,V\) 都从 \(s\) 读出，固定 \(t\) 后 \(Y\) 固定。积分 \(r_Y(m,V)\) 得 \(p_Y\)。第二行中 \(m\) 已给，\(V,Y\) 从 \(t\) 读取，固定 \(s\) 后 \(\widehat Y\) 只再依赖 \(V\)。按 \(V\) 给定后积分 \(Y\)，正确事件除其条件概率得至多一。\(R=0\) 时该项约定零。全程均在同一个有限格的两种不同条件表内进行。

若有两个收缩 \(A,A'\) 及任意 Hilbert–Schmidt 核 \(B,B'\)，则
\[
  \left|\int A_{11}A'_{22}B_{12}B'_{21}\right|
         \le\|B\|_{\rm HS}\|B'\|_{\rm HS}.                     \tag{CR28}
\]
下标按 \(\alpha^{\otimes2}\otimes\lambda^{\otimes2}\) 的两行两列读，先在两列分别相乘积分，所得两个行算子各用一次收缩，再以 HS Cauchy 配对。实核即可。

## 2　按实际错率直接结算

第一种用 CR27 首行两次和 \(B=B'=\sqrt\Lambda\)，第二种用末行两次。令 \(D\) 取当前两根的正配对密度与交叉配对密度之比。CR28 给
\[
 \begin{split}
 E_1\sqrt{RR'/(p_Yp_{Y'}D_1)}&\le1,\\
 E_2\frac{{\bf1}_{G,G'}{\bf1}_{\text{两次交叉猜测都错}}}
                    {\sqrt{RR'D_2}}&\le\varepsilon.
 \end{split}                                                   \tag{CR29}
\]
第二行先用 \(B=B'={\bf1}_{G^c}\sqrt\Lambda\)，给 \(m\) 的 HS 范数平方为 \(e_m\)，再按 \(m\) 的边缘积分。若只要求指定一侧交叉猜测错，另一侧不加限制，用 \(B'=\sqrt\Lambda\)，最终上端为 \(E\sqrt{e_m}\le\sqrt\varepsilon\)。两式中负半次幂来自两个正配对和两个交叉配对密度各取平方根。这里不需要 \(\sup e_m\) 小，也未将 \(e_m^2\) 的均值误代为 \(\varepsilon^2\)。

给任意 \(0<\tau<1\)，\(\pi=\Pr(R>\tau)\)，\(\pi_m=\Pr(R>\tau\mid m)\)。以 \(p_{\max}=\max p_a\) 记最大先验。按 \(R,R'\) 同在大原子或同在小原子的两种事件，
\[
 \boxed{\begin{split}
 \Pr_1(D_1>k_1)&\ge\pi^2-p_{\max}\sqrt{k_1}/\tau,\\
 \Pr_2(D_2>k_2)&\ge E(1-\pi_m)^2-2(\tau+\varepsilon)
                                      -\varepsilon\tau\sqrt{k_2}.
 \end{split}}                                                  \tag{CR30}
\]
首式由 CR29 和两根独立。次式给 \(m\) 后两根的小原子事件同时发生的概率为 \((1-\pi_m)^2\)。去掉任一真实猜错和任一交叉猜对，后者由 CR21 之前的单根比较付 \(2\tau\)。其余在 \(D_2\le k_2\) 上的积分由 CR29 末式控制。上端只含全局错率。

令 \(a=p_{\max}\sqrt{k_1},\ b=2+\varepsilon\sqrt{k_2}\)。若 \(a<b\)，取 \(\tau=\sqrt{a/b}\)。由 \(E(1-\pi_m)^2\ge(1-\pi)^2\)，立得
\[
 \sqrt{\Pr_1(D_1>k_1)+\sqrt{ab}}+
 \sqrt{\Pr_2(D_2>k_2)+\sqrt{ab}+2\varepsilon}\ge1 .
                                                               \tag{CR31}
\]
CR1 和 XL3 给 \(ab=O(\sqrt{k_1}/M+\sqrt{k_1k_2}/M^2)\)，故有 CR26。若要改为可由成功流下控的 \(O_i(k_i)\)，可在 CR31 的门槛上各乘一只慢增因子，仍保持前提。因为 \(1-O_i(k_i)\ge(1-1/c)\Pr(D_i>c k_i)\)，得到
\[
        \sqrt{1-O_1(k_1)}+\sqrt{1-O_2(k_2)}\ge1-o(1).
                                                               \tag{CR32}
\]
若同时有 \(k_1=o(M),\,k_2=o(M^2)\)，[CR25](ERROR.md) 的非平方根形式更直接。每式都只作与自身条件相合的比较。

## 3　中间档也可以保留

在第二种，若至少一根满足 \(R\le\tau\)，只要求它对应的交叉猜测出错，按 CR29 单错版先对指定的一根使用 \(RR'\le\tau\)，再取两根并。故
\[
       \Pr_2(D_2>k)\ge 1-E\pi_m^2-2\varepsilon-2\tau
                                 -2\sqrt{\varepsilon k\tau}.
                                                               \tag{CR33}
\]
在第一种，若至少一根 \(R>\tau\)，在该行用 CR27 首行，另一行仅用 \(\sqrt{\Lambda}\) 仍为收缩。故
\[
       \Pr_1(D_1>k)\ge 2\pi-\pi^2-2\sqrt{p_{\max}k/\tau}.
                                                               \tag{CR34}
\]
因此可取 \(k_1=o(M),\ k_1k_2=o(M^2)\)，以 \(\tau=\sqrt{p_{\max}k_1/(1+\varepsilon k_2)}\)，两路相加的下端仍为 \(1-o(1)\)。CR34 只需 XL3 的先验及原几何，未用额外热容或守恒量。
