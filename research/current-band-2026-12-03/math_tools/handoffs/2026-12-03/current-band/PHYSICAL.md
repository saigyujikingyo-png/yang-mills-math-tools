# 物理时间差的带宽判据

固定格点上的 [BAND](BAND.md) 有一个单独的连续接口。它只要求逐个有限平移表的真实收敛，不把无限格的点态谱锥挪到有限周期。沿用主控 [seed10-explore §§1–2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/79b61fbb814b64a46afad04d87b2cf15d54be8c5/research/face-noise-2026-12-03/math_tools/handoffs/2026-12-03/corner-team/seed10-explore.md) 的物理正能锥、共同固定球、垂差、有限离散角平均及稠密正权直和。全表谱底记 Δ。只用单一源时须另核它的旋转和谱覆盖。此前的 [strip-gram](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5d26ac06be2b24cc0cc5adc150b5d07438e374f3/research/strip-gram-2026-12-03/math_tools/handoffs/2026-12-03/strip-gram/LIMIT.md) 使用原反射范数。这里用**两时距之差**并保留其本身作为分母。

## 1　需要的匹配

以固定物理单位计数，T 为两簇的总分离时间，$\lambda>0$ 固定，格上 $2ma\to\lambda$。$C_q(T,z)$ 表示旋转表在一轴横移 z 的配对，$D_q(T)=C_q(T,0)$。令
\[
 B_T(z)=C_q(T,z)-C_q(T+\lambda,z),\qquad W_T=B_T(0)>0 .
\]
要求逐个固定的 T、q、标签及有限个整数 j，先细化、再扩盒时，所用时间损失向量 Y 及其平移的 Gram 收敛至 $B_T((j-i)R_T)$。时间真空中这是 [BAND §3](BAND.md) 的逐层直和或整管差。若用原有限热圆，须另证补弧和旧投影使此匹配成立，不默认真空替换。试词可以随格距变，只需它在任意固定个数的等距平移下有共同的 Bessel 上端 b，即平移子空间的投影和不超过 $bI$。节距 $R_T$ 用同一格步取整，并为磁面邻域预留位置。

设 $\alpha_T$ 为以上两极限中试词取回平方除同一 $W_T$ 的上极限。可取已扣全部费用的更小正下端。若 $R_T/\sqrt T\to s>0$，则
\[
 \limsup_T\alpha_T\le b\sqrt{2\Delta/\pi}\,s.                      \tag{1}
\]
若 $R_T\ge R_0>0$ 且 $\epsilon=R_T/\sqrt T\to0$，则
\[
 \limsup_T \alpha_T/\epsilon\le b\sqrt{2\Delta/\pi}.               \tag{2}
\]
例如有界节距时若 $\alpha_T\sqrt T/R_T$ 沿无界子列至少趋近 c>0，则 $\Delta\ge\pi c^2/(2b^2)$。对全外部中心化的局域 D 可取 $b=1$，对旧域 g 的证书先按 [GRAM (1)](GRAM.md) 至少保留一半转成 D。仅按整片而非局部计费的额外列不默认符合 b。高斯墙以原 $D_m$ 归一时，可先投影整个逐层创新：$E[P^ju(X)\mid G]-P^{j+1}u(Y)$ 是给定 G 和 Y 后对 $P^ju(X)-P^{j+1}u(Y)$ 的投影。只读 X、Y 和噪声的试词未必对这个条件域可测。**不能据此将一般高斯墙证书直接转回原创新**。下文 (4) 单列处理。

## 2　两项都很小时如何避免除错

取 $q=\lceil T^3\rceil+5$，标签数任意渐增。这个排程只作为充分选择。固定 q 后有限布局的真实匹配先行。按同一个 q 和同一组权，写
\[
 D_q(T)=\int e^{-(T-2h)E}d\mu_q(E),\quad
 d\pi_T=W_T^{-1}(1-e^{-\lambda E})e^{-(T-2h)E}d\mu_q(E)
\]
其中 h 为固定放置高度。上游的每个 $\Delta+\delta$ 以下都有离 0 正距离的正开窗持有固定质量，故 $\pi_T$ 仍集中到 Δ，任意固定阶能量矩收敛。无隙时 $W_T/D_q(T)$ 可以趋零，不能按后者归一。

对 $z=O(\sqrt T)$，将 $\arctan(z/T)$ 就近取离散角。位移误差与相应径向时间误差都是 $O(T/q)$。由物理谱锥，横移导数及径向时间导数均由 $\int E e^{-(T-2h)E}d\mu_q$ 控制。相对 $W_T$ 只需 $E/(1-e^{-\lambda E})\le E+1/\lambda$，故误差仍为 $O(T/q)$。对第二项用同一 q 另取角，令 $d_t(z)=\sqrt{t^2+z^2}-t$，即得
\[
 \left|\frac{B_T(z)}{W_T}-E_{\pi_T} e^{-E d_T(z)}\right|
 \le O(T/q)+z^2/(2T^2).                                         \tag{3}
\]
因为 $0\le d_T-d_{T+\lambda}\le\lambda z^2/(2T^2)$，且 $E/(e^{\lambda E}-1)\le1/\lambda$。误差不需要统一正能下端。当 $z/\sqrt T\to y$，比值趋 $e^{-\Delta y^2/2}$。当 $z=R_T=o(\sqrt T)$ 且有正的固定下端，$(1-\operatorname{Re}B_T(R_T)/W_T)/\epsilon^2\to\Delta/2$。

## 3　平移谱的亲和度

对每个 T 取趋近最优试词的单位向量 w。用平移过的 w 和归一化 Y 的全部有限 Gram 作对角提取。所得正定矩阵序列给出圆上的二乘二正矩阵测度。w 对角谱由 Bessel 性至多为 b 倍概率 Haar，Y 对角谱记 $\nu_T$。交叉测度按共同支配测度逐点 Cauchy，得到
\[
 \sqrt{\alpha_T}\le\sqrt b\operatorname{Aff}(\nu_T,\mathrm{Haar}),
 \quad \operatorname{Aff}(\mu,\nu)=\int\sqrt{d\mu\,d\nu}.
\]
也可用任意有限分割先取各格质量乘积的平方根，再对分割取下确界。弱收敛时亲和度上半连续。

若 $\epsilon\to s>0$，由 (3) 的整数 Fourier 系数，极限为方差 $s^2\Delta$ 的折回正态律，Δ=0 时为点质量。对各折回项开根取和，在直线上积分，高斯与 $dx/(2\pi)$ 的亲和度平方为 $\sqrt{2\Delta/\pi}\,s$。得 (1)。

若 $\epsilon\to0$，将主值角除以 $\epsilon$，记所得概率为 $\tau_T$。由 $1-\cos p\ge2p^2/\pi^2$ 及 (3) 的一步式，二阶矩一致有界。对任意实 y 取 $j\epsilon\to y$，特征函数误差由一致一阶矩控制。故 $\tau_T\Rightarrow N(0,\Delta)$。又
\[
 \operatorname{Aff}(\nu_T,\mathrm{Haar})/\sqrt\epsilon
   =\operatorname{Aff}(\tau_T,dx/(2\pi)).
\]
右端在 $|x|>M$ 的贡献用 Cauchy 至多 $\sqrt{\int x^2d\tau_T/(\pi M)}$。在紧区间用上半连续性，再令 M 增长，得到 (2)。这里从来没有要求试词自身有连续极限。

## 4　高斯观测的单独账

若已匹配的是高斯墙逐层目标 $C P^ju(G)-P^{j+1}u(X)$，其格上权为时间损失另乘 $x/(1+x)$。若同样的物理正时距表也在**多走一个微步**时收敛到原值，则对每个固定 T，这一权可在原极限换为 $1/2$。因为
\[
 0\le\tfrac12-\tfrac{x}{1+x}\le(1-x)/2                          \tag{4}
\]
且加一步的同源 Gram 差已经控制右侧积分，交叉用 Cauchy。此时以 $W_T$ 为分母，(1)、(2) 的上端再乘 $1/2$。对命中重数至多 b 的噪声分量可沿用此 b。真实全部重抽另有高重数项，不能省略。以上各项都是充分条件或必要成本，仍缺原格族的实际正响应。
