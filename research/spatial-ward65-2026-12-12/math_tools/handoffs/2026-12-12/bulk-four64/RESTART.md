# 真实粗化输出与任意重新起步的 Wilson 轨道律

取 [DENSITY (492)](DENSITY.md) 的 \(n=n_r,\beta,r,T,K,P,W\) 及同一历史。记
\(\mathsf P=\operatorname{Law}([W])\)，\(\mathsf Q_\gamma\) 为保持相同群、同一忠实表示、在相同 \(n^4\) 周期上取裸 Wilson 耦合 \(\gamma\ge0\) 后的轨道律。对任一允许的步数序列有
\[
 \boxed{\qquad
     \inf_{\gamma\ge0}\|\mathsf P-\mathsf Q_\gamma\|_{\rm TV}\to1,
   \qquad
     \liminf\ \inf_{\gamma\ge0}\frac{D(\mathsf P\Vert\mathsf Q_\gamma)}
                                             {n^4}>0 .
 \qquad}                                                        \tag{500}
\]
总变差按事件概率差的上确界计，最大为一。相对熵以自然对数计。这里允许候选 \(\gamma\) 任意依赖截止。所有用于区分的统计量只读有限格上规范不变的小环结果。结论检验的是**整个轨道律**，不排除对有限个固定物理尺度的平滑观测作弱近似。

依 [CALENDAR (333)](../bulk-two62/CALENDAR.md) 和固定物理周期，
\[
     \beta\asymp\log n,\qquad
     \kappa=b_0\beta_{r-1}\sim b_0\beta\to\infty,\qquad
                     I(P;[W])=o(n^4) .
\]
最后一步精确为 \(W_e=n_e P_e\)，其中 \(n_e\) 给定 \(P\) 后按原单边惩罚核独立。在本页的证明中，先取任意的 \(\gamma\) 序列，再在其任意子列上提取以下三种情形之一。每种情形都构造轨道事件 \(A_n\)，有
\[
                \mathsf P(A_n)\to1,\qquad
                      \mathsf Q_\gamma(A_n)\le e^{-c n^4}.        \tag{501}
\]
常数允许依提取后固定的参数。由事件的二元相对熵下端
\(D(\mathsf P\Vert\mathsf Q_\gamma)\ge\mathsf P(A_n)\log(1/\mathsf Q_\gamma(A_n))-\log2\)，即得 (500)。若任一统一结论不成立，可先取对应反例序列，再作上述子列提取，得到矛盾。

## 1　只由可见环决定的预测

先作一个与 \(\gamma\) 无关的推导。用 \(N\ge c_* n^4\) 个原始读取支撑两两不交的最终小环，每个环给一个二维读数 \(Y_j\in[0,1]^2\)。令
\[
     \mathcal F_{j-1}=\sigma(Y_1,\ldots,Y_{j-1}),\qquad
       q_j=E_{\mathsf P}(Y_j\mid\mathcal F_{j-1}),\qquad
              d_j(P)=E(Y_j\mid P).
\]
各 \(q_j\) 取前缀上的 Borel 版本，在例外处取任意方盒内的值。\(d_j\) 使用真实加末噪声以前的预测，只在证明中使用。给定 \(P\)，各环使用的最后噪声独立，故给定 \(P,\mathcal F_{j-1}\) 的均值仍是 \(d_j(P)\)。由条件相对熵链和资料处理，
\[
    \boxed{\quad
       \sum_{j\le N}E|d_j(P)-q_j|^2
                \le C\sum_{j\le N} I(P;Y_j\mid\mathcal F_{j-1})
                \le C I(P;[W])=o(N).
    \quad}                                                        \tag{502}
\]
第一步也可逐坐标在其值上接一枚成功概率等于该值的硬币。条件 Bernoulli 相对熵至少为两个条件均值之差平方的两倍，因其对第一概率的二阶导数至少四。硬币只用于证明这一不等式。式 (502) 没有把不交环在未给定 \(P\) 时当作独立，也未把所有无条件单环信息相加。

设存在固定向量 \(z_*\in[0,1]^2\) 和 \(c_0>0\)，使所有条件输入下 \(|d_j(P)-z_*|\ge c_0\)。取 \(\Delta_j=q_j-z_*\)，原场上由 (502)、Markov 有
\[
   \frac1N\sum_j|\Delta_j|^2\ge c_0^2/2-o(1)
                          \quad\text{以趋一的概率成立}.
\]
以下实际使用的检验完全不读 \(P\)
\[
            S_N=\frac1N\sum_{j=1}^N \Delta_j\cdot(Y_j-z_*).
\]
在 \(\mathsf P\) 下每项的条件均值为 \(|\Delta_j|^2\)。减去条件均值得到有界鞅差，故 \(\mathsf P(S_N>c_0^2/4)\to1\)。在另一律下，可先给定外部 \(\mathcal E\)，若各 \(Y_j\) 条件独立，且除了概率至多 \(e^{-c n^4}\) 的环境外，至多 \(\delta N\) 个条件均值与 \(z_*\) 相差超过 \(\delta\)，则
\[
         \mathsf Q_\gamma(S_N>c_0^2/4)\le e^{-c' n^4}             \tag{503}
\]
对 \(\delta\) 充分小成立。确实在这份条件律下，\(\Delta_j\) 是由历史决定的同一个可测向量，模至多 \(\sqrt 2\)，所有项的条件均值之和至多 \(C\delta N\)。减去这些均值后，用有界鞅差的指数估计即可。具体若各差绝对值至多 \(4\) 且条件均值为零，则每次条件指数矩至多 \(\cosh(4h)\le e^{8h^2}\)，按正 \(h\) 优化给 \(e^{-c N}\)。外部环境只用来估计概率，未进入检验。

## 2　\(\gamma\to\infty\) 且 \(\gamma/\beta\to\alpha\in[0,\infty)\)

用 [BLOCK (499)](BLOCK.md) 的两种闭流。记 \(|C|\) 为环长。至少一个形状满足
\[
                 w=|C|\alpha/b_0\ne v_C .
\]
固定它，取 (496) 的盒及 \(Y_j=Z_\gamma(C_j)\)，\(z_*=z_C\)，\(s\) 的选取在下文的 \(c_0\) 确定后作。给定 \(P\)，每个环积的条件律是
\[
                       W_C\ \stackrel{\rm law}=\ M_C P_C ,
          \qquad M_C\ \stackrel{\rm law}=\ n_1\cdots n_{|C|},
\]
其中 \(P_C\) 是相应预测有序积，右边各 \(n_l\) 为同一惩罚核独立样本。确实将所有预测因子移到右侧，只用确定的共轭、取逆及未重复的边。单边惩罚密度在共轭和取逆下均不变。

当 \(\kappa\to\infty\)，\(\sqrt\kappa\log n_l\) 收敛于 \(\mathfrak g\) 中协方差为恒等的中心正态。可先删去单位元小图以外的指数小概率区域，图内用
\(\kappa s_G(e^{X/\sqrt\kappa})\to |X|^2/2\)
及 \(c|X|^2\) 下端、Haar 体积光滑性作支配收敛。于是 \(\sqrt\gamma(M_C-I)\) 在环境实矩阵空间中收敛于 Lie 子空间上的 \(N(0,w I_g)\)，在 \(w=0\) 时理解为零。因为环长固定，乘积的二阶尾随 \(\sqrt\gamma/\kappa\to0\)。

因此 \(d_j(P)\) 到以下紧曲线的距离一致趋零
\[
      \mathsf L_w=
       \left\{\left((1+2\tau w)^{-g/2}
                   e^{-\tau h/(1+2\tau w)}\right)_{\tau=1,2}
                              :0\le h\le\infty\right\}.            \tag{504}
\]
在 \(h=\infty\) 取零向量。为验证一致性，可对任意序列的 \(P_C\) 再取子列。若 \(\sqrt\gamma|P_C-I|\to\infty\)，由三角不等式和前述紧性，两坐标期望趋零。若有界，改取 \(\sqrt\gamma\log P_C\to v\)，则缩放后的环差收敛到 \(v+N(0,wI_g)\)。由 (496) 证明中的配方，极限取 \(h=|v|^2\)。两种情形覆盖所有序列。

\(z_C\notin\mathsf L_w\)。若 \(w>v_C\)，第一坐标已经严格偏小。若 \(w<v_C\)，要使第 \(\tau\) 项相等，必须有
\[
  h=\frac{g(1+2\tau w)}{2\tau}
                \log\left(1+\frac{2\tau(v_C-w)}{1+2\tau w}\right).
\]
右端为 \(g(v_C-w)\log(1+x)/x\)，其中 \(x=2\tau(v_C-w)/(1+2\tau w)\) 随 \(\tau\) 严格增，故右端严格减，两个 \(\tau\) 不可能一致。该推导包含 \(w=0\)。取 \(c_0=\frac12\operatorname{dist}(z_C,\mathsf L_w)>0\)，于是第 1 节的点态下端对充分细的格距成立。再选 \(\delta\) 小，用 (496)、(503) 得 (501)。盒长 \(s\) 固定以后 \(N\) 才在截止极限中增长，所以 (502) 真为 \(o(N)\)。

## 3　\(\gamma\) 有界

提取为 \(0\le\gamma\le C_1\)。取正密度不交单面，令 \(x(U)=|I-U|^2/4\in[0,1]\)，读
\(Y_j=(x(W_{C_j}),x(W_{C_j})^2)\)。
给定 \(P\) 时 \(M_C\to I\) 依概率，\(x\) 在紧群上一致连续，故 \(d_j(P)\) 一致趋近曲线 \(\{(h,h^2):0\le h\le1\}\)。由 (502) 及该曲线的 Lipschitz 描述，令
\(\sigma_j=q_{j,2}-q_{j,1}^2\)，则
\[
              \mathsf P\text{ 下 }\quad
            0\le E_{\mathsf P}\frac1N\sum_j\sigma_j\to0 .
\]
在 \(\mathsf Q_\gamma\) 下，给定所有其他边，单面上一根边相对 Haar 的密度至少为 \(e^{-12 C_1}\)，因为最多六个面且单面价格至多二。相应面有序积只多确定的左右乘法和可能的取逆。因此给定任何前缀后，对于任意可测预测 \(h_j=q_{j,1}\)，有
\[
   E_{\mathsf Q_\gamma}[(x(W_{C_j})-h_j)^2\mid\mathcal F_{j-1}]
       \ge e^{-12 C_1}\operatorname{Var}_{\rm Haar} x=:c_*>0 .
\]
前缀不读这根边，且群非平凡、表示忠实。于是取平均平方误差小于 \(c_*/2\) 为事件。其在 \(\mathsf P\) 下的概率由上面的均值和 Markov 趋一，在 \(\mathsf Q_\gamma\) 下由同一有界鞅差估计至多 \(e^{-c N}\)。这给 (501)。

## 4　\(\gamma/\beta\to\infty\)

在不交单面取有界标量读数 \(Y_j=e^{-\beta |I-W_{C_j}|^2}\)。按第 2 节用 \(\beta\) 自身缩放，给定 \(P\) 的期望一致至多
\((1+8/b_0)^{-g/2}+o(1)<1\)。
给定 \(P\) 后最后噪声不交，故对某个 \(c_2>0\)，事件
\[
                         \frac1N\sum_j(1-Y_j)\ge c_2
\]
在 \(\mathsf P\) 下概率趋一。它蕴含原总面作用
\(\mathscr S=\sum_p s_G(U_p)\ge c_2 N/(2\beta)\)。
由 [MOMENT (54)](../variance61/MOMENT.md)，在任意候选裸耦合 \(u\ge1\) 下，\(E_u\mathscr S\le C n^4/u\)。将配分对数导数从 \(\gamma/2\) 积分到 \(\gamma\)，有
\[
       E_{\mathsf Q_\gamma} e^{\gamma\mathscr S/2}
                  =Z(\gamma/2)/Z(\gamma)\le e^{C' n^4}.
\]
故该事件在候选律下概率至多
\(\exp(C'n^4-c_2\gamma N/(4\beta))\)，由 \(N\ge c_* n^4\) 得 (501)。此处没有对 \(\gamma\) 要求任何对数上端。

三种情形已覆盖任意非负耦合序列。上述证明给的是 \(D(\mathsf P\Vert\mathsf Q_\gamma)\) 的正密度及总变差结论，未证明反向相对熵也有相同密度下端。该限制与候选自由能的零点选择无关。
