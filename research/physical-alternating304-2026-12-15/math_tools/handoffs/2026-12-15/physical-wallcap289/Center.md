# 整片墙的一个条件均值和一个条件方差

沿 [正文](Boxes.md)。这里与 [局部删失](Local.md) 可并用。两个端点的中心须来自同一控制。改用两端实际长矩形的四元数全表，左乘产生**确定的正交变换**。这给出适用于全部改层、任意近处控制的独立充分条件。未证明一般表自动满足。

## 1　精确中心和标量检验

记 \(P^\partial\) 为原圆墙边缘的概率，\(c\) 补入 WA1 所需过去墙。对每个 WA1 指标 \(\lambda=(\text{层},s,r,q,d,i)\)，写 \(h=i+qe_d,\ w_\lambda=\beta/(s^2|I_s||J_s|)\)，其中 \(I_s=[8s,9s],\ J_s=[12s,20s]\) 均取整数。\(Y_\lambda^\pm\) 沿时刻 \(\pm r\) 的切向直段 \(i\to h\)，\(W_r\) 是真墙 \(-r\to r\) 的时键积。这一页用 [AP1](Selection.md) 的对称时段。置
\[
 \begin{aligned}
 Y_\lambda&=\sqrt{w_\lambda}Y_\lambda^-,
 &T_\lambda(q_{\rm wall})&=\sqrt{w_\lambda}\,W_r(i)Y_\lambda^+W_r(h)^{-1},\\
 \mathcal U_\lambda B&=G_r(i)B G_r(h)^{-1},
 &d&=(\mathcal U-I)Y,\qquad \|d\|^2=\mathcal A_R .
 \end{aligned}                                                       \tag{IC1}
\]
\(q_{\rm wall}\) 表整墙，长度 \(q\) 是整数。所有向量空间取实四元数计数二范，\(\mathcal U\) 按指标分块。共同中心号不改 \(\mathcal U\)，有 \(T(S_g q_{\rm wall})=\mathcal U T(q_{\rm wall})\)。

给定 \(c\)，记 \(\pi_c=P^\partial(dq_{\rm wall}\mid c)\)，
\[
 M=E_{\pi_c}T,\qquad \Sigma=\operatorname{Cov}_{\pi_c}(T),\qquad
 D=(\mathcal U-I)M,\qquad S=\Sigma+\mathcal U\Sigma\mathcal U^\top .
\]
给 \(c,g\) 定义
\[
 J(c,g)=\sup_{t:\|t\|=1}\frac{|\langle t,D\rangle|^2}{t^\top S t}.
                                                                    \tag{IC2}
\]
分母为零而分子非零取正无穷，零除零取零。可取可数稠密方向上确界，或用 \(\lim_{h\downarrow0}D^\top(S+hI)^{-1}D\)。给任意只用 \(c,g\) 选的事件 \(B\)，有
\[
 \boxed{\quad
 \nu(B)\le C_{\rm win}\int_B
       \min(1,\sqrt{2/J(c,g)})\,P^\partial(dc)\Lambda_c(dg).
 \quad}                                                              \tag{IC3}
\]
这里 \(J=0\) 时取一，\(J=\infty\) 时取零。无须能量、支撑、选址和信息条件。

证明。由 ST4 的两端逐点支配及 \(S_g\) 保 \(dq_{\rm wall}\) 且保 \(c\)，
\(\nu(B)\) 上端为 \(C_{\rm win}\) 乘 \(B\) 上两个条件律 \(\pi_c,(S_g)_*\pi_c\) 的 Hellinger 亲和度的平均。确实以 Haar 在给定 \(c\) 后的条件分解为底，密度相乘开根号即可。\(c\) 为未改键或其函数，即使选表不连续，给定未动键后的 \(a\) 仍是 Haar 底。令两条件律为 \(P_0,P_1\)，取 \(f=\langle t,T\rangle\)，其均差为 \(\langle t,D\rangle\)。若亲和度为 \(H\)，
\[
 H|\langle t,D\rangle|
 \le\int(|f-E_0f|+|f-E_1f|)\sqrt{dP_0\,dP_1}
 \le\sqrt{\operatorname{Var}_0 f}+\sqrt{\operatorname{Var}_1 f}
 \le\sqrt{2t^\top S t}.
\]
另 \(H\le1\)。逐控制优化即得 IC3。实际计算可只用任何一个方向的商。无需确定全表协方差矩阵。两个方差都可在 \(\pi_c\) 下用两份独立副本的实投影差平方除二计算。

## 2　用真环价比较中心和过去墙

对于每个 \(p>0\)，有一个 \(P^\partial(dc)\) 失效概率 \(O_p(k^{-p})\) 的好集，在集上**同时对所有 \(E\le c_p/\ell\) 的 \(g\)** 有
\[
 E_{\pi_c}\|(\mathcal U-I)(T-Y)\|^2\le C_p L E\ell,\qquad
                    \|D-d\|\le\sqrt{C_pLE\ell}.                   \tag{IC4}
\]
在 [RB8–9](../physical-fourpath286/Interpolation.md) 给出的整块 \(Q\) 上，
\[
 E_{\pi_c}\sum_{\lambda:\ i\ {\rm 或}\ h\in Q}|T_\lambda-Y_\lambda|^2
                                                         \le C_p L .
                                                                    \tag{IC5}
\]
确实 AP1 取每档集合为同一整块，\(\sum_s|Q|/s=O(L)\)。将上端按 \(\pi_c\) 取期望，用 Jensen 对指数矩，再对所有 \(k^{O(1)}\) 只块并界，给 IC5。也可对一切指定半边 \(O(\sqrt L)\) 的平移盒同时做此事。

由 \(\| \mathcal U_\lambda-I\|\le\theta_i+\theta_h\)，各切向端点各付一次。每块 \(\theta_i^2\le C_*^2\ell U_Q^2\) 的部分由 IC5 及 \(\sum_Q U_Q^2\le C_pE\) 支付。超出者按 RB9 取 \(r=\ell\)，总角平方至多 \(C_p L E e^{-6\ell}\)。用 \(|T_\lambda-Y_\lambda|^2\le 4w_\lambda\)，每点全部权之和 \(O(\beta)\)，得到 IC4 的第一式。均值按 Jensen 给第二式。这里 RB8–9 只查 \(c\) 中的 \(V\)。IC4 未令 \(E\ell\) 预先趋零。

在 \(B=\{E\le c_0/\ell,\ \mathcal A_R\ge\epsilon L\}\) 上取 \(u=d/\|d\|\)，对给定 \(\epsilon,p\) 把 \(c_0\) 取得充分小，则 \(|\langle u,D\rangle|\ge\sqrt{\mathcal A_R}/2\)。此外
\[
 \sqrt{u^\top\mathcal U\Sigma\mathcal U^\top u}
   \le \sqrt{u^\top\Sigma u}+\sqrt{C_p L E\ell}.
\]
故若只有源端的标量方差可用，也有
\[
 \nu(B)\le C_p k^{-p}
 +C\int_B\min\left(1,
       \frac{\sqrt{u^\top\Sigma u}+\sqrt{C_p L E\ell}}
            {\sqrt{\mathcal A_R}}\right)\,d(P^\partial\Lambda).
                                                                    \tag{IC6}
\]
此式在 \(E\ell=o(1)\) 时适于以单一方向方差检查。在固定小 \(c_0\) 时，余项不能直接丢掉，改查 IC3 或下一节的单方差尾。

## 3　固定小 \(c_0\) 只看源端的一个方向

IC4 第一式还有**未作条件平均**的版本
\[
          \|(\mathcal U-I)(T-Y)\|^2\le C_pLE\ell                    \tag{IC7}
\]
除原墙 \(O_p(k^{-p})\) 的单端失效外所有 \(E\le c_p/\ell\) 的 \(g\) 同时成立。只要在 IC5 证明中不作条件 Jensen 即可。令 \(B\) 仍如上，\(c_0\) 再小些。在 IC7 好源端
\[
 \langle u,T(S_gq)-T(q)\rangle
    \ge \sqrt{\mathcal A_R}-\sqrt{C_pLE\ell}\ge 3\sqrt{\mathcal A_R}/4.
\]
记 \(t=t(c,g)\) 为 \(\langle u,T\rangle\) 在 \(\pi_c\) 下的任一中位数，取下分位数即 Borel。至少一个端点与 \(t\) 相距 \(\ge\sqrt{\mathcal A_R}/3\)。对任何实读数及其独立副本，原值到中位数的绝对差达到门槛的概率至多为两副本绝对差达到同一门槛的概率的两倍。由 IA2 可得
\[
 \begin{aligned}
 \nu(B)&\le C_p k^{-p/2}
  + C\left[\int_B\Pr_{\pi_c^{\otimes2}}
       \left\{|\langle u,T-T'\rangle|\ge\sqrt{\mathcal A_R}/3\right\}
                                      d(P^\partial\Lambda)\right]^{1/2}\\
 &\le C_p k^{-p/2}
   + C\left[\int_B\min\left(1,\frac{18\,u^\top\Sigma u}{\mathcal A_R}\right)
                                      d(P^\partial\Lambda)\right]^{1/2}.
 \end{aligned}                                                       \tag{IC8}
\]
特别地，右侧积分 \(o_*(1)\) 使此分支可删。合 WA3 即在 \(E\le c_0/\ell\) 下给 [WI3](Boxes.md)，把最后的正幂误差换成 IC8。可在所有式中把 \(B\) 缩到其任意 \(c,g\) 子集。

更一般地，可把 \(u\) 换成任意 \(c,g\) 所选单位向量 \(v\)，将 \(\sqrt{\mathcal A_R}\) 换成 \(a=|\langle v,d\rangle|\)，只要 \(a\ge4\sqrt{C_pLE\ell}>0\)。例如写 \(P_{\le tL}\) 为 \(\Sigma\) 的低谱投影。给定固定 \(\lambda>0\) 且 \(c_0\) 依 \(\lambda\) 足够小，则
\[
 \nu\{E\le c_0/\ell,\ \|P_{\le tL}d\|^2\ge\lambda L\}
               \le C_p k^{-p/2}+ C\sqrt{t/\lambda}.               \tag{IC9}
\]
取 \(v\) 为该投影的单位化即可。这一结论不需控制其余谱有多大。

## 4　任意后选组件上的维数反查

在 \(c\) 给定后，选出 \(b\) 只半边 \(O(\sqrt L)\) 的盒，允许各在不同层。令 \(\mathcal I\) 为任一端点落入这些盒的指标集合，\(P_\mathcal I\) 为对应投影。可由 \(c\) 决定位置，无须预列。由 IC5，
\[
 \operatorname{tr}(P_\mathcal I\Sigma P_\mathcal I)\le C_p bL .
\]
因此限制矩阵中大于 \(tL\) 的独立实特征方向至多 \(C_p b/t\)。若把 IC9 的 \(v\) 限制在 \(\mathcal I\)，则对固定 \(\lambda\) 不被该检验删去的墙差只能在这一小维数的子空间外有不足 \(\lambda L\) 的平方范，允许 \(C_p k^{-p/2}+C\sqrt{t/\lambda}\) 的两端例外。对单个 \(g\) 也可由 \(c,g\) 选这些盒，先在限制矩阵上求本次的投影即可。

当所选盒仅由 \(c\) 决定、\(B'\subset B\) 上 \(\|P_\mathcal I d\|^2\ge\lambda L\) 时，写 \(v=P_\mathcal I d/\|P_\mathcal I d\|\)，
\(N_c=\int\mathbf1_{B'}v v^\top\,\Lambda_c(dg)\)。则 IC8 的方差积分（略去因子 18）至多
\[
          C_p\lambda^{-1}\int b\|N_c\|_{\rm op}\,P^\partial(dc)
                 +O_p(k^{-p}).                                    \tag{IC10}
\]
这是因为给 \(c\) 后的积分是迹配对。故平均上 \(b\|N_c\|_{\rm op}=o(1)\) 足够。例子为在一只后选盒上给控制后，在 \(M\) 份两两正交的单位墙差之间等概选择，\(M\to\infty\)。本例只是条件的代数应用，不断言真场上总存在这么多高压方向。确定表的 \(N_c\) 只有秩一，此时仍可直接用 IC8。

[SP8](Spike.md) 的大环价是相对单位元的平方和。它可以由给 \(c\) 后的共同偏移单独造成，不是 IC8 要求控制的两个副本在一个方向上的差。反过来 AP1、IC5 只给每块 \(O(L)\)，无法由迹界本身推出该方向的 \(o(L)\)。[管律 #288](../physical-tube288/README.md) 使用放开管内键的记录，且熵控制在平均意义下，尚未给出这里对允许全部近处控制和自适应选址的条件方差。
