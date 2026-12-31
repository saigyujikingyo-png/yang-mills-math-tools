# 数量增长的分散小盒

沿 [Slot.md](Slot.md) 的真实两窗和原格槽。这里先保留每只盒的实际角幅，改进 [IS13](Score.md) 中误差对该角幅的幂次。由此允许盒数随格增长，不按盒数重复支付一个固定的删失门槛。

## 1　结论

给定 \(p>0,C_0>0\)。对校正后的转动，允许按 \(c,g\) 任选有限多只方盒，核心半边 \(n_j\le C_0 L^{1/4}\)，\(n_j\ge1\)，同心四倍半边的放大盒 \(Q_j\) 在同一改层内两两不交。不同改层仍按全局格距隔开。所有非恒等点包含在这些核心中。令 \(\Theta_j\) 为盒上最大角，\(E_j\) 为 \(Q_j\) 内边的下端能量，\(m_j\) 为盒内角平方和。设
\[
 t_j=(\rho E_j+\Theta_j^2)^{1/3},\qquad
                 \sum_j t_j\le c_1 .                              \tag{IM1}
\]
给定足够小的固定 \(c_1=c_1(p,C_0)>0\)，存在同格两只非负原词，和至多一，所用横宽与带宽如 WI3，误差至多
\[
 C_p\big(k^{-1/12}+Rk^{-1/4}+k^{-p/2}+\exp(-c_p L^{2/3})\big).  \tag{IM2}
\]
可将 IM1 放宽为另有任意位置的余部，其总角平方乘 \(\rho\) 足够小，且与上述各放大盒分离至少两步，直接在首墙支付。配对掩膜、任意候选数及无预列选址均可。

**只用总能量。** 对 \(M\ge1\) 只这类后选盒，充分条件为
\[
                E\le c_2/[M^2(1+\log L)] .                        \tag{IM3}
\]
确实每个核心有空环，故 \(m_j\le C n_j^2 E_j\)。对其角作 [RB9](../physical-fourpath286/Interpolation.md) 的二维镜像 Fourier 估计，取尽频率即有
\(\Theta_j^2\le C(1+\log n_j)E_j\)。故由 Hölder，
\(\sum_j t_j\le C_{C_0}(M^2(1+\log L)E)^{1/3}\)。在 \(\beta\asymp L\) 时分母是 \(O(M^2\ell)\)，对 \(M=o(\ell)\) 比 \(c/\ell^3\) 大发散倍数。即使 \(M\) 很大，IM1 仍可在能量分布不平时直接使用。若 \(\beta<\sqrt L\)，还可用 \(m\le C\sqrt L\,E\) 得 \(\rho m\le CE\)，由首墙直接换元在 \(E\) 小常数时就够。若 \(\beta\ge\sqrt L\)，则 \(1+\log L\le2\ell\)。因此 IM3 对全文原档都可换成 \(E\le c_3/(M^2\ell)\)。

## 2　单只盒上的误差保留尺度

先略去 \(j\)。以 \(\gamma=\Theta>0,\ \mu=0\)，用 IA1–13 及 IS1–17。\(t=(\rho E+\gamma^2)^{1/3}\) 此处和以下只数这只盒内的代价。\(t=0\) 时跳过。令 \(D\) 为不超过 \(\min(R,n\sqrt t)\) 的最大二幂。若后者小于一，下一节按小盒处理。设 \(D\ge 2^{16}\)。固定 \(t\le c_1\)，故 \(D/n\) 充分小。由 \(m\le C n^2\gamma^2\) 和 \(\rho/R^2\le C\ell/L\)，
\[
          \rho m/D^2\le C_{C_0} t^2,\qquad n^2D^2\le C_{C_0} L.
                                                                    \tag{IM4}
\]
两端仅在这只盒的真实补齐上检验 IA3，用同一只 \(C_p\) 事先同时覆盖全部可选盒及深度。记
\[
 W=\sum_{s\le4D}\bar K_s,\qquad
 b=\rho E+\gamma^2+\gamma\sqrt W,\qquad
 J=\int_{u_1}^\infty K_{r(u)}\frac{\zeta_D(u)\,du}{\pi u}.
\]
则
\[
 \begin{aligned}
 W&\le C_p(J+t^3),\\
 |\rho(S_1'(0)-S_0'(0))-2J|
     &\le C_p\left(\sqrt{b+\rho m/D^2}+(D/n)\sqrt W\right),\\
 \sup_{|z|\le1}|\rho S_\tau''(z)|
     &\le C_p(W+b+\rho m/D^2).
 \end{aligned}                                                       \tag{IM5}
\]

逐项核对如下。IA11 的 Cauchy 保留 \(\gamma\sqrt W\)，给
\[
        \sum_{s\le D}\bar M_s+\sup_{s\le4D}\bar K_s\le C_p b .
\]
IA12 的双向梯度误差同样是 \(C_p(\gamma\sqrt W+\gamma^2)\)，质量项仍由刚得的上端支付。因此 IA12 右侧可用 \(C_p b\)。对 \(s\le D/8\)，\(\bar K_s\) 的总和由 \(C J\) 支付，余下固定几个档用刚得的上确界。把 \(C_p\gamma\sqrt W\) 吸收一半，得 IM5 第一行。

IS3 第一、三行只用刚得的小量及 \(\gamma^2\mathcal S\)，故为 \(C_p b\)，第二行是 \(C_p(W+\gamma^2)\)。截断 \(\chi\) 的额外项由 \(C\sum_{s\le D}\bar M_s\) 支付。代入 RB17 即得 IM5 第三行。IS7–9 的替换误差用 IS3 第三行及 IA12 小量，弧上的非线性三角损失 \(C\gamma\mathcal S\le C_p\sqrt b\)。IS12 中常数部分用 \(\gamma^2 W\)，由 IA9 为 \(O_p(b)\)，余部照 IS11 用 IA5，故仍为 \(C_p b\)。IS13 的切向换位误差中，\(X_h\) 乘 \(\partial_Y B\) 由外环上 \(A_r=0\) 及 IA5 给 \(C_p(D/n)\sqrt b\)，\(\operatorname{Im}B_h\) 乘 \(\partial_Y X\) 的部分由 \(G_r=1\) 及 IA5 给 \(C_p(D/n)\sqrt W\)。Euler 配对误差仍为 \(C_p\sqrt b\)。这给第二行。

取固定 \(A\) 充分大。若 \(J>A t\)，则 \(W\le C_p J\)。IM5 的第二行误差除以 \(J\) 后至多
\[
                 C_p(A^{-1}+A^{-3/4}+A^{-1/2}),
\]
因为 \(\gamma\le t^{3/2}\)、IM4 及 \(D/n\le\sqrt t\)。于是至少一端的 \(|\rho S_\tau'(0)|\ge J/2\)，该端的 \(\sup|\rho S_\tau''|\le C_p J\)。在 IS17 的换元中可取同一固定小步长，两种符号分开。IS16 的损失除以 \(L\) 后至多 \(C_{C_0}|z|t^{3/2}\)，由 \(J>A t\) 可吸收至 \(|z|J/8\)。所得条件上端为 \(2\exp(-c_p Lt)\)，其中把 \(t,J\) 作为给定的控制值。仅查一只见证盒时，其余所有转动不进入这个换元。

## 3　构词

把 \(t_j<L^{-1/3}\) 或 \(D_j<2^{16}\) 的各盒先挑出。对前者
\[
       \sum \rho m_j\le C_{C_0}\sqrt L\sum t_j^3
                         \le C_{C_0}L^{-1/6}\sum t_j .
\]
对其余小 \(D_j\) 的盒，充分晚时 \(R\to\infty\) 已超过固定门槛，故 \(n_j^2t_j\le 2^{32}\)，有 \(\rho m_j\le C\,2^{32}t_j^2\)。这些盒总计在首墙直接以 \(\log g\) 左乘，IW6 的额外费用除 \(L\) 后至多上述总和的固定倍数。其余大盒中若有 \(J_j>A t_j\)，只测试按 \(c,g\) 选的首个成功者，\(Lt_j\ge L^{2/3}\)，故由 IM5、IA2 付 \(O_p(k^{-p/2}+\exp(-c_pL^{2/3}))\)。选见证不需要并上所有可能的盒族。

在保留的配对上，大盒内依 [IW4–9](Slot.md) 各用 \(D'_j=D_j/256\)，其全部梯度费用除 \(L\) 后之和至多
\[
 C_p\sum_j(J_j+\Theta_j^2+\rho E_j+\rho m_j/D_j^2)
                  \le C_p(A+1)\sum_j t_j.
\]
每只作用域在自身放大盒的半径 \(3n_j\) 内，留下一圈以上空隙。不同大盒的活动键、所遇的面和速度所读的内场键互不干扰。读入的控制固定，不影响按内场分块求 Jacobian。因 \(n_j^2D_j^2\le C_{C_0} L\)，所有 \(-\log J_{\pm1}\) 损失合计至多 \(C_{C_0}L\sum_j \Theta_j\le C_{C_0}L\sum_j t_j\)。取 IM1 的 \(c_1\) 足够小，合并所有直接首墙动作后仍有 IW8。再用同一套 \(\Omega\) 和同一总次概率按 IW9–10、SKT35 和 SKT4–5 完成 IM2。

这里要求的是整份表上的实测支持条件。盒数可由 \(c,g\) 决定，用有限几何清单中首个满足 IM1 的分解即可。未把一只弥散场无损地分成各具空环的转动。
