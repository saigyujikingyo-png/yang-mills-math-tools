# 不读空间表的尺度，以及不能单用长程峰值的原因

JX82–93。这里给 [JX8](BRIDGE.md) 桥流的另一个后果。用 [TT61](../physical-trace172/LAYER.md) 作一次分层比较，可以在同一个 \(m_A\) 上得到**只读总作用和端号条件概率**的必要条件。对极小损失反设它不要求测量空间协方差。本页最后证明，任何固定多项式的长时间外出本身会被快波动强制发生，故这种必要条件中真正需要保留的是 [JX10](BRIDGE.md) 的条件方差权。

## 1　改变读路径的辅助时长，保持实际次数

真实核始终取 \(m=m_A\)，写 \(\mathcal L=1-\Gamma_m\)。允许另取单份原扩散总时长 \(v\) 满足 \(v_0\le v\le m\)，其中 \(v_0\ge2\) 固定充分大以容纳短端。将 JX5–17 中的 \(m\) 全部换成 \(v\)，包括 \(\sqrt v\) 的归一化。JX5 的 \(S_D\) 记为 \(S_D(v)\)，JX10 的 \(\nu\) 记为 \(\nu_v\)，令
\[
 \mathcal I_A(v)=\int e^{A b^2}d\nu_v(b),\qquad
 \Xi(v)=1+\frac{v L^2}{m\beta^{3/2}}.
 \tag{JX82}
\]
可把 \(A\) 预选得更大，将 \(s\) 相应缩小。存在固定常数使
\[
 \boxed{\quad
   \frac{S_D(v)^2}{1+\mathcal I_A(v)}
        \ \le\ C\big[X^{-1}+\Xi(v)\mathcal L+e^{-cV/\beta^{25}}\big].
 \quad}
 \tag{JX83}
\]
[JX46](GATES.md) 的门控版本也成立，将左边换为 \(S_{D,R}(v)^2\)，常数可依赖 \(R,b\)。条件是网段均在规定范围。上游的相位估计使用点规不变的真片号，时长上端的处理见下文。

特别地，在 \(v=m=m_A\) 上，沿每个满足
\[
         (1+L^2\beta^{-3/2})(1-\Gamma_{m_A})\longrightarrow0
 \tag{JX84}
\]
的子列，若 [JX61](FREQUENCIES.md) 的任一端点条件成立，则**每个固定允许的 \(P,D_0\)** 都要求 \(\mathcal I_A(m_A)\to\infty\)。在此结论下 [JX64](FREQUENCIES.md) 给出任意 \(B>A\) 时逐格可选 \(b_L\to\infty\)，使
\[
                  e^{B b_L^2}\nu_{m_A}([b_L,\infty))\to\infty .
 \tag{JX85}
\]
若只知 \(\mathcal L\to0\)，则对每个 \(v\le m\) 且 \(v L^2\mathcal L/(m\beta^{3/2})\to0\) 的测量时长也有同样结论，端点条件换成 \(\liminf S_D(v)>0\)。无需假设它在任何一个这样的短时长确有正下端。对 \(v=m\) 且 \(\mathcal L\) 未达到 JX84 的情形仍用 JX30 的实测空间表。

## 2　投到已有标量变分式

用 [BT1–3](../physical-bath171/PIN.md) 的 \(N=1,\ {\cal B}=M\)、中心 \(l\sqrt M\) 和凸截断 \(\psi\)，在第一份输出场 \(U'\) 上写
\[
 w_l=\exp[-M\psi((y'-l)/\sqrt M)],\qquad
 Z_l\mu_l=w_l\rho,\quad H_l=D^*_{\mu_l}D,\quad
 R_v(x)=vx/(1+vx).
 \tag{JX86}
\]
此处 \(\mu_l\) 是分层律，区别于 JX45 的掩码。对每个固定 \(P\)，按 JX5 先把 BT1 的固定最大中心取到覆盖全部 \(l\)，再决定所有指数。这里用的是 \(\Omega\) 上 \(|r|\le C_P\sqrt M\)，不用更改 JX10 的条件方差。\(w_l^{-1}\le e^{\kappa(y'-l)^2}\)，用 \(\psi(0)=\psi'(0)=0,\ \psi''\le2\kappa\)。

取 JX34 里的 \(A_l,Q_l'=\sqrt v\,\delta A_l\)，令 \(a_*\ge\kappa\)。只用 JX39–40 的源和零阶范数，不使用 \(K_*\)。有
\[
 \sum_l E_\rho w_l^{-1}(|Q_l'|^2+|A_l|^2)\le C(1+\mathcal I_A(v)),
 \qquad
 \left|S_D(v)-\sum_l\langle h,Q_l'\rangle_\rho\right|
     \le C X^{-1/2}+Ce^{-cV}\sqrt{1+\mathcal I_A(v)} .
 \tag{JX87}
\]
对所有分层试验 \(g_l\) 写
\(\langle h,Q_l'\rangle=\langle h-g_l,Q_l'\rangle+\sqrt v\langle D g_l,A_l\rangle\)，用同一组权作一次 Cauchy。由完成平方，
\[
 \begin{split}
 \frac{S_D(v)^2}{1+\mathcal I_A(v)}
 &\le C(X^{-1}+e^{-cV})+
 C\inf_{(g_l)}\sum_l E_\rho w_l\big(|h-g_l|^2+v|Dg_l|^2\big)\\
 &= C(X^{-1}+e^{-cV})+C\sum_l Z_l
                  \langle h,R_v(H_l)h\rangle_{\mu_l}.
 \end{split}
 \tag{JX88}
\]
超出试验所用的层可补上非负项。有限格上各 \(w_l\) 严格正，逐层稠密即足。若为门控版则按 JX52、JX39 用常数替代 \(1+\mathcal I_A\)。

按 [RT108](../physical-return171/PATH.md)，将末和改为
\(\mathcal B_v=\sum_l Z_l\langle h,e^{-H_l}R_v(H_l)h\rangle_{\mu_l}\)
只多 \(Cp_h(1)\)。确实 \((1-e^{-x})R_v(x)\le2R_1(x)\)，在时长一的变分式取共同 \((1+H)^{-1}h\)，再用 \(\sum_l w_l\le C\)。由 TT61 的 \(k=m,\ t=v,\ N=1\) 和 SH6，
\[
    \mathcal B_v\le
    C\left[1+\frac{v+L^2(1+v\beta^{-3/2})}{m}\right]
                   (\mathcal L+Ce^{-cV/\beta^{25}}).
 \tag{JX89}
\]
若 \(m\ge\exp(C_0\sqrt\beta L^3)\)，\(C_0\) 取足够大，直接由 [RT84](../physical-return171/SMOOTH.md) 有 \(\mathcal L\ge1/2\)，JX83 平凡。否则 \(v\le m\) 在 TT51 允许的范围，无须由 \(\log m=o(V)\) 推出更细的时长上界。因 \(m\gg L^2\)、\(v\le m\)，JX88–89 给 JX83。没有将 \(H_l\) 的实际过程替代到任何一次读数。

## 3　条件方差和空间表都能用真实共同起点计算

这里的分支只用来计算同一真实律上的条件概率和乘积。对于 JX10，先取 \(U\sim\rho\)，以 \(U\) 为共同起点，向一边运行 \(v-t\)，读其窗和号 \(j\)。另一边先走 \(\sigma\)，从同一末点再独立延伸两次 \(t-\sigma\)，得末点 \(B_1,B_2\)。另从 \(U\) 独立走时长 \(t\) 得 \(B_3\)。由条件独立，
\[
 E\!\left[\langle H_{j,l}(B_1),H_{j,l}(B_2)-H_{j,l}(B_3)\rangle
                    \mid U,j\right]
  =\operatorname{Var}_U^\sigma(P_{t-\sigma}H_{j,l}).
 \tag{JX90}
\]
乘前一边同窗指示，再在 \(j\) 上平均即 JX10 的被积量。均匀取 \(t\) 后乘 \(|I|\)。单次有符号估计可负，无须声称各次为正。只需真硬号、端点总作用及其固定多项式，\(P=1\) 时无别的场函数。

对 JX21 令 \(t\) 均匀于 \(I\)，从 \(U\) 独立往两侧走 \(m-t,t\)，在后侧时间 \(a\) 取 \(U^+\)，再从 \(U\) 独立走 \(a\) 得 \(\widetilde U\)。记
\[
 Z_l^*=\frac{|I|}{2a\sqrt m}\mathcal H_l
              \big(T^U(U^+)-T^U(\widetilde U)\big).
 \tag{JX91}
\]
于是给定 \(U\) 的条件均值恰为 \(C_l^a(U)\)。用相同 \(U\)、其他随机量独立的两次读数，取
\(\langle K_*\Pi_\epsilon Z_{l,1}^*,K_*\Pi_\epsilon Z_{l,2}^*\rangle\)
的条件均值，精确给 JX29 的带内平方和。JX53 的版本在同一条轨迹两侧已经有可相减的读数。两个恒等式可避免对连续空间做回归，但没有保证在所用精度下的样本方差有界。它们不代表在 (29) 的某一步可以重抽这许多份。

## 4　反查长时外出是否有独立判别力

固定任何允许的 \(P\)，包括 JX67 每次给定 \(T\) 后选定的一只。取固定短时 \(s_1>0\)，由 [JC120–121](../physical-current174/BANDS.md) 对固定多项式的同一计算，给当前全场后 \(r(U_{s_1})\) 在有界二阶导数测试下接近均值 \(P_{s_1}r(U)\)、方差
\[
 \sigma_{P,s_1}^2=16^2\cdot \tfrac92
       \left\langle (1-e^{-4s_1\lambda})P(2\lambda)^2\right\rangle_{\rm B}>0
 \tag{JX92}
\]
的条件高斯。具体地，\(DP_t r\) 用固定热乘子与多项式的积，按 JC119–120 的带梯度谱逼近得其模方减极限的 \(L^1\) 范数趋零。JC121 的插值右边在每个起点是 \(C\) 乘该差的绝对值先做 \(P_{s_1-t}\) 再对 \(t\) 积分，故可取同一只非负误差 \(e_L(U)\)，\(E e_L=o(1)\)，同时控制任意平移的固定光滑窗口。对任意固定 \(a>0\) 用上盖 \([-a,a]\)、支撑 \([-a-1,a+1]\) 的光滑函数，则各实中心 \(c'\) 的条件外出概率都至少为 \(\delta_a-e_L(U)\)，其中 \(\delta_a=\Pr\{|\sigma_{P,s_1}G|>a+1\}>0\)。

因此对任意固定 \(a>0\)，**即使不对 \(\Gamma_m\) 作任何假设**也有
\[
    \Pr\left\{\frac1m\int_0^m
        \mathbf1_{\{|r(U_t)-r(U_0)|>a\}}dt\ge\delta_a/3\right\}
                                        \longrightarrow1 .
 \tag{JX93}
\]
在等距 \(s_1\) 网取每步指示减给定过去的预测，所得有界鞅差的均值二范为 \(O((m/s_1)^{-1/2})\)。中心 \(r(U_0)\) 过去可测，每个 \(e_L\) 的均值仍为 \(o(1)\)。对相位在 \([0,s_1]\) 上平均，忽略首末不足两段，Cauchy 或 Jensen 给同样结论。对给定任何正质量事件仍然成立。取 \(a=R+D_0\)，外出相对所有可用同窗中心同时发生。故 JX56、70 仅凭外出时间本身不能证明损失。JX83–85 的条件方差量和 JX30 的空间读数避免了这一逻辑问题，[独立高斯反例](CONTROLS.md) 给出二者与单看最大外出的实质差异。

