# 明示体积和时长的正迹估计

本页把 [MARKOV (W4)](MARKOV.md) 用于增长的空间盒。记
\[
 m=\min_iL_i,\quad V=\prod_i L_i,\quad L=\max_i L_i,\quad
 W=V+L\log(2L),\quad \delta=h^{2/3},\quad
 \varepsilon_L=\min\{L^3\delta,\ W\delta+\sqrt\delta\}.
\]
给定固定 \(a_0>0\)。对 \(4\le L_i\)，\(h^{-2}\ge C_0 L^9\)，整数 \(2\le n\le h^{-a_0}\)，\(\tau=nh\)，有
\[
 \boxed{\quad
 -h\log Y_n(\zeta)
   \le \mathcal I_\zeta(\tau)+
                  C\left(h V\log(2n/h)+\tau\varepsilon_L\right).
 \quad}                                                            \tag{W17}
\]
常数只依固定群、表示和 \(a_0\)，\(C_0\) 充分大。保持一份指定分支，记该分支最小作用为 \(\mathcal I_{A,\zeta}\)。在该极小路 \(\Gamma\) 的管内，仍有
\[
 -h\log\mathscr Y_n(\Gamma,b_\delta)
   \le\mathcal I_{A,\zeta}(\tau)
               +C\big(hV\log(2n/h)+\tau\varepsilon_L\big).          \tag{W18}
\]
这里与 [LOWER (W2)](LOWER.md) 同样使用完整 Gauss 积分和实际首值。只给正迹下端。若 \(\tau\le CL,\ L\le h^{-a},\ a<1/6\)，(W17) 的加性误差一致为 \(o(m/L)\)。事实上乘 \(L/m\) 后用 \(V\le m L^2\)，误差至多
\(C(h L^3\log(2n/h)+h^{2/3} L^4 + h^{1/3}L^2)\)。

## 1　公共末规变与短时间

固定极大环面，取每个简单根反射一次，令 \(w=s_\ell\cdots s_1\)。若 \(w x=x\)，将逐次反射的 \(\ell\) 个增量相加得零。这些增量分别沿各简单余根，线性无关的方向迫使每个增量为零。故 \(x\) 被所有 \(s_i\) 固定，只能为零。于是 \(1-w\) 可逆。

对每条缝在同一环面取 \(\exp a_i=\zeta_i\)，解 \((1-w)x_i=a_i\)。三份绕圈 \((\exp x_i)_i\) 经同时共轭和 \(\zeta\) 平移后不变，故常边表 \(\Gamma_{v,i}=\exp(x_i/L_i)\) 按 [SPEED (1484)](../small-shape81/SPEED.md) 满足末规变条件。它可在时间上一直静止。由 [POTENTIAL (1506)](../small-shape81/POTENTIAL.md) 得
\[
                     \mathcal I_\zeta(\tau)\le C V\tau/m^4 .       \tag{W19}
\]
这对任意三条中心缝同时成立，三轴不需要各自选择不同 Weyl 元。对任意保持分支，[SHORT (1521)–(1522)](../small-shape81/SHORT.md) 用外幂平均得到相同的不动点构造，故 (W19) 对 \(\mathcal I_{A,\zeta}\) 同样成立。对取得全局最小值的分支使用 (W18) 即给 (W17)。

## 2　真正的首值上端

[GAP (1035)](../small-flat71/GAP.md) 已给
\(\log(\lambda_0 e^{F_0})\le C L^3\delta\)。还有
\[
                \log(\lambda_0 e^{F_0})\le C(W\delta+\sqrt\delta).
                                                                    \tag{W20}
\]
在 [TRANSFER (1004)](../small-flat71/TRANSFER.md) 的逐边直径 \(\delta\) 平方和一分片中，若一个图内有最大面弦长 \(q(U)\le\delta\) 的点，用该点作中心，由 [SPECTRAL (1018)](../small-flat71/SPECTRAL.md) 和全部实际表上 \(\operatorname{Tr}\omega(\Delta_U)-F_0\ge0\) 取逐图上端。若无此点，磁价处处至少 \(\delta^2/2\)，故由电卷积收缩，图内范数至多 \(e^{-1/(2\delta)}\le e^{-F_0}\)。末步由 \(F_0\le CV\) 及 \(\delta V\le C_0^{-1/3}\)。最后按 [TRANSFER (1005)](../small-flat71/TRANSFER.md) 合并非负 Rayleigh 商。若本来就小于 \(e^{-F_0}/2\)，已足够。否则相对损失至多 \(C V h^2/\delta^2=C V\delta\)，令 \(C_0\) 足够大即可吸收并取对数，得到 (W20)。

## 3　周期化后消去变差的端点项

取指定保持分支的实际极小路为 [SPEED (1479)](../small-shape81/SPEED.md) 的形式。记动能为 \(K\)，\(H(t)\) 仍用 [MARKOV §3](MARKOV.md) 的全边及全部实面矩阵空间上的自伴扩张。由 [MINIMUM (1511)–(1512)](../small-shape81/MINIMUM.md) 的扭转延长以及 (1484)，存在固定实正交 \(O\) 使
\[
             H(t+\tau)=O H(t)O^*,\qquad
        \int_0^\tau\|\ddot H(t)\|_2\,dt
                      \le C\left(\sqrt V\,\tau/m^3+K/\sqrt V\right).
                                                                    \tag{W21}
\]
第一式中 \(O\) 在正边上为起点的伴随变换，在面上为面起点的矩阵共轭。中心缝对面群积无影响。第二式中令 \(v_i=|\dot x_i|/L_i\) 为第 \(i\) 向逐边速度。每个方向上它与站点无关。由有界重叠的面乘积微分，
\[
 \|\ddot H\|_2\le C\left(|\ddot x|_a+\sqrt V\sum_i v_i^2\right),
       \qquad |\ddot x|_a\le C\sqrt V/m^3,\quad
                 \sum_i v_i^2=|\dot\Gamma|^2/V .
\]
其中 \(|\cdot|_a\) 为三份环面对数的带权欧氏范数。积分即得 (W21)。

对 (W11) 的中项，将内部的 \(j=1,\ldots,n-2\) 补到 \(j=0,\ldots,n-1\)，所补的两项非负。令 \(u_j=H_{j+1}-H_j,\ \Theta_j=\arctan(H_j/\delta)\)。由 (W21) 的共同共轭，分部时两端精确对接，
\[
 \begin{split}
 \sum_{j=0}^{n-1}\operatorname{Tr}(u_j(\Theta_{j+1}-\Theta_j))
    &=\sum_{j=0}^{n-1}\operatorname{Tr}((u_{j-1}-u_j)\Theta_j)\\
    &\le C\sqrt N\, h\int_0^\tau\|\ddot H(t)\|_2\,dt .
 \end{split}
\]
末步是把相邻区间的积分差再写成 \(\ddot H\) 的积分，对每个固定平移，范数在完整一周上的积分相同。因此用 \(h^2/\delta^2=\delta\)，(W10) 在这里成为
\[
       \mathcal V\le C h V\log(2n)+
                              C\delta(V\tau/m^3+K).                 \tag{W22}
\]
这一步避免在短时间对 \(\dot H(0)\) 单独收费。

## 4　其余各项的体积

管半径 \(b_\delta=C h^{2/3}\sqrt{N+1+|\log h|}\) 在当前范围内为 \(o(1)\)。因 \(n\le h^{-a_0}\)，增大常数即可仍有 \(\mathbb P(\mathcal H^c)\le h^{12}\)。(W9) 的条件化对 \(h\mathbb E_*L_2\) 额外付 \(O(h^{12}(\tau V+\mathcal V))\)，独立 \(z\) 的平方和相应付 \(O(h^6\tau V)\)。

置 \(\Delta G_j=G_j-G_{j-1}\)，\(\Delta w_j=w_j-w_{j-1}\)。为保留一次体积，在 (W13) 的电交叉项先对每根边用 Cauchy，最后对所有 \((j,e)\) 用 Cauchy。逐边有 \(\sup_{j,e}\mathbb E_*|w_{j,e}|^2\le C/\delta\)，故交叉项按速率计至多
\[
 \begin{split}
 C h\delta^{-1/2}\!
 \left(\sum_{j,e}|\Delta G_{j,e}|^2\right)^{1/2}
 \left(\sum_{j,e}\mathbb E_*|\Delta w_{j,e}|^2\right)^{1/2}
   &\le C\delta\sqrt{(K+h^3V)(\tau V+\mathcal V)}\\
   &\le C\delta(K+\tau V+\mathcal V).
 \end{split}
\]
用到 \(R\le C h^2\sqrt V\) 以及 \(h\sum_j\mathbb E_*|\Delta w_j|^2\le C(\tau V+\mathcal V)\)。端点的 \(R^2/h+R\sqrt{K/h}\) 至多 \(C(hK+h^2V)\)。频率的 Riemann 误差至多 \(Ch\sqrt{N\tau K}\)。四次磁余项及内部 Haar 和电归一误差总计至多 \(C\tau V(h^2/\delta^2+h^2/\delta)\)。正则频率与端部球的总费用至多 \(C(\tau V\delta+hV\log(2n/h))\)。因此由 (W12)–(W13)、(W20) 和 (W22) 得 (W18)，其中用 (W19) 的分支版本和 \(\varepsilon_L\ge V\delta\) 把 \(\delta K\le \delta\mathcal I_{A,\zeta}\) 吸收到 \(C\tau\varepsilon_L\)。
