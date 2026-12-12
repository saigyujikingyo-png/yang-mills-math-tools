# 所有正单轴跳率和长时间的逐点相对误差

令 \(C=Z(G)\)，\(\mathcal Z=C^3\)，\(m=|\mathcal Z|\)。其余记号按 [MARKS](MARKS.md)、[RATES](RATES.md)。固定小 \(h\) 后，本页只用有限群上的正卷积。低谱的时间尺度始终取每个盒中真实的格步首值。对极稀有的单缝也保留相对误差。

## 1　精确的单轴生成元

令 \(\nu_i(t,\cdot)\) 为从单位出发、对每个非单位 \(x\in C\) 以速率 \(a_i(x)>0\) 独立乘上 \(x\) 的连续时间游走。即对各 \(x\) 独立取 \({\rm Poisson}(t a_i(x))\) 次幂再相乘。由 (F1) 的 Fourier 反演，
\[
 \sum_x\rho(x)\nu_i(t,x)
     =\exp[-t d_{\rho^{(i)}}],\qquad
 d_{\rho^{(i)}}=\sum_{x\ne1} a_i(x)(1-\operatorname{Re}\rho(x)).
                                                                    \tag{T1}
\]
此处取全部单轴速率，包括不在任何扇区首作用中单独出现的 \(x\)。相应地 \(\nu(t)=\bigotimes_i\nu_i(t)\) 也是一个正卷积半群。真实三轴首值有 [COUPLED (J1)](COUPLED.md) 的非零修正。

对任意实 \(t\ge P_0(L)/h\)，用真实自伴正半定 \(T\) 定义 \(D(t)=\operatorname{Tr}T^t\)，中心插入用 \(U_\xi\)。则
\[
 \begin{split}
  \frac1m\operatorname{Tr}(U_\xi T^t)
       &=\nu(t,\xi)+O(e^{-c/(Lh)}+e^{-c\kappa t}),\\
 \frac{D(2t)}{D(t)^2}
       &=\frac{\nu(2t,1)}{m\nu(t,1)^2}
                                   +O(e^{-c/(Lh)}+e^{-c\kappa t}).
 \end{split}                                                        \tag{T2}
\]
对整数 \(n\) 同一右端的首行还给 \(p_n(\xi)\)，因为分母校正为 \(1+O(e^{-c\kappa n})\)。全表是绝对误差，(J3) 表明在某些混合稀有缝上不能改成同阶相对误差。

证明。各扇区的非首值用 (M7) 的两步迹估计，因 \(\kappa t\ge h^{-1/3+o(1)}\)，任意实幂都可用。对非平凡角色，将其非平凡支撑逐次分开。每次用 (J1) 及 [TWIST (11)](../spatial-clock77/TWIST.md)，有
\[
 \frac{\Delta_{\chi,\sigma}}{d_{\chi\sigma}}
 \le\exp[-(\sqrt{S_\chi^2+S_\sigma^2}
                -\min(S_\chi,S_\sigma)-C\epsilon)/h]
 \le e^{-c/(Lh)}.
\]
最后因 \(\min(S_\chi,S_\sigma)\ge c/L\)。用 \(u\mapsto\exp(-e^u)\) 全轴 Lipschitz，指数读出误差对时间一致。由 (T1) 反演得到 (T2)。分母有 \(D(t)\ge1,\ \nu(t,1)\ge1/m\)。

## 2　单缝的相对误差及覆盖

设
\[
 P_{q,k}(u)=e^{-u}\sum_{j\ge0}\frac{u^{k+jq}}{(k+jq)!},
                  \qquad 0\le k<q.
\]
它是 Poisson 次数模 \(q\) 的概率。固定 \(q\) 时有
\[
       P_{q,k}(u)\asymp_q\min(1,u^k),\qquad
       \sup_{u>0}|u\,\partial_u\log P_{q,k}(u)|<\infty.              \tag{T3}
\]
在零端由首项，正紧区间由严格正性。在无穷端，取 \(q\) 次单位根的有限 Fourier 展开，常数项为 \(1/q\)，其余项及导数均指数衰减。

对每个 \(z\ne1\)，单取 \(x=z\) 的 Poisson 次数余一、其余各余零，得
\(\nu_i(t,z)\ge c\min(1,t a_i(z))\)，且 \(\nu_i(t,1)\ge1/|C|\)。由 (F2) 及 (M7)，对 \(n\ge n_0\) 有
\[
            p_n^{(i)}(z)=\nu_i(n,z)(1+O(e^{-c n\kappa})) .          \tag{T4}
\]
因 \(n_0\kappa\gg L^2/h\)，这里把除分母的损失吸收到常数 \(c\) 中。在 \(P_0(L)/h\le n\le n_0\) 用 [LIFT (L1)](LIFT.md) 及 (H9) 的同轴严格三角，对所有 \(z\ne1\)，
\(\nu_i(n,z)=n a_i(z)(1+O(e^{-c/(Lh)}))\)。具体地将正 Poisson 和按总次数分开，一次跳的因子 \(e^{-n\sum_x a_i(x)}=1+O(e^{-c/(Lh)})\)，两跳及以上的标签乘积为 \(z\) 时，每对至少另付 \(c/L\) 作用，幂 \(n^k\) 可被吸收。单位缝用总和为一。故整个短段的 (T4) 成立，误差改为 \(O_M(h^M)\) 对每个固定 \(M\)。

在 [LIFT](LIFT.md) 的覆盖与换价条件下，由 (L1)、(T3)–(T4) 进一步有
\[
 \boxed{\displaystyle
     \sup_{\substack{n\ge P_0(L)/h\\ n\ {\rm 整数},\,z\in C}}
      \left|\log\frac{\sum_{\pi x=z}\widehat p_n^{(i)}(x)}
                         {p_n^{(i)}(z)}\right|
                         =O_*(h^{2r-3}).}                          \tag{T5}
\]
确实，上层正卷积投影到下层后，非单位 \(y\) 的跳率是 \(\sum_{\pi x=y}\widehat a_i(x)\)，投到单位的跳完全消失。(L1) 逐项控制对数速率差。(T3) 统一控制任意时间下每个余数因子的对数差。有限个独立余数相乘，再把给定乘积的所有情形正相加，保留同阶相对界。最后用 (T4)。在 \(t\ge n_0\) 将 \(p_t^{(i)}\) 按 (M2) 的谱幂定义时，(T4) 使这些单轴读数确为正，(T5) 同样成立。这里没有比较指数长圆上完整的条件路径密度。

## 3　全部时间放大的极限

取一列 \(n=n(h)\ge P_0(L)/h\)，可过子列使每个 \(n a_i(z)\) 在 \([0,\infty]\) 中有极限 \(\lambda_{i,z}\)。令 \(H\le\mathcal Z\) 由所有 \(\lambda_{i,z}=\infty\) 的 \(\xi_i(z)\) 生成。对固定 \(s>0\)，(T1) 给
\[
    \lim_{h\to0}\nu(ns)=
     {\rm Haar}_H *
       \mathop{*}_{i,z:\lambda_{i,z}<\infty}
                 {\rm Law}\{\xi_i(z)^{\,{\rm Poisson}(s\lambda_{i,z})}\}.
                                                                    \tag{T6}
\]
在 \(H\) 上非平凡的 Fourier 系数都趋零，其余只用有限跳率。该式在 \(\mathcal Z/H\) 上是通常的连续时间正卷积半群。在全群上若 \(H\ne1\)，\(s\downarrow0\) 的极限已为 \({\rm Haar}_H\)。真实中心插入与两圆纯度的极限由 (T2) 代入得到。若 \(s<1\) 使 \(ns<P_0(L)/h\)，只需回看 (T2) 的谱证明，固定正倍数仍满足所需的 \(\kappa ns\) 下端。真正的热路径及正概率缝的条件化见 [PATH](PATH.md)。

各单轴时间尺度可由 [ORBITS](ORBITS.md)、[SPIN](SPIN.md) 读出。

* 二阶中心的非零跳率为 \(d/2\)。三阶中心两份互逆速率各为 \(d/3\)。这里 \(d\) 为任一非平凡单轴能量。
* \(A_{N-1}\) 的商中心为阶 \(b\mid N\) 的循环群，\(b>2\) 时取单位步长 \(\pm1\)，令 \(d_1\) 为其基本角色能量。两方向各有 \(a_i(1_{\rm step})=d_1/[2(1-\cos(2\pi/b))]\,(1+O(e^{-c/(Lh)}))\)，其余速率比它们指数小。这里 \(1_{\rm step}\) 是加法生成元。对稀有非本原位移，更早的两种贡献见 [WORDS](WORDS.md)。
* \(D_4\) 单连通时，各非单位跳率都是 \(d_v(1+O_*(h))/4\)。若 \(D_l,\ l>4\) 单连通，置 \(d_{\rm slow}=d_v,d_{\rm fast}=d_s\) 于偶秩，奇秩按 [SPIN §2](SPIN.md) 置 \(d_{\rm slow}=d_2,d_{\rm fast}=d_1\)。按 \(1/d_{\rm fast}\) 计时，只有 \(v\) 跳率趋 \(1/2\)。按 \(1/d_{\rm slow}\) 计时，\(\{1,v\}\) 已均匀，余商二阶切换率为 \(1/2\)，来自 \(s,c\) 各 \(1/4\)。这两条同主作用的旋量支在取商前分别计数。
* 其余非平凡中心商或剩余的简单类型只需上述二阶、三阶规则。平凡中心使 (T2) 只留真空。

