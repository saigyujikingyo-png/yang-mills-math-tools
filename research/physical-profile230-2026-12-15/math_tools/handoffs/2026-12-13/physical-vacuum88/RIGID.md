# 达到门槛时哪些读数由此确定

取某个 \(6<N\le10\)。假定一列 \(R\to\infty\) 满足 [TANGENT](TANGENT.md)、[LOGPLANE](LOGPLANE.md)、[SPECIES](SPECIES.md)、[PHOTON](PHOTON.md) 或 [POLAR](POLAR.md) 中的一项标量份数下界，份数为固定有限 \(r>0\)。具体所需的是每个有界 \(F_N\) 子列上的静止剪切缩放测度局部弱极限都满足
\[
         d\sigma_*\ge r\,d\sigma^0,\qquad
              d\sigma^0(s)=\frac{s^2 ds}{1920\pi^2}.
\]
若 \(\limsup_R F_N(R)\le r f_N+\varepsilon,\ \varepsilon\ge0\)，则所有个别低窗和许多平滑读数的误差有共同预算。这里不需要预先给整个半轴的低端上界。以下讨论的是相内正谱。

## 一　超出门槛的部分为正

写 \(w_N(s)=(1+\sqrt s)^{-N}\)，并在加一点紧化 \([0,\infty]\) 上取
\(\tau_R=w_N\sigma_R\) 的任一弱极限。则
\[
                  \tau_*=r w_N\sigma^0+\zeta,\qquad
                  \zeta\ge0,\qquad \zeta([0,\infty])\le\varepsilon .
 \tag{Z1}
\]
事实上每一紧质量窗上可除以 \(w_N\)，故有限端是所述正测度比较。无穷点的残留本来非负。对常数一积分立即得到末式。所以对非负核 \(g\)，若 \(g/w_N\) 连续延到紧化的整个区间，则
\[
  r\int g\,d\sigma^0
       \le\liminf_R\int g\,d\sigma_R
       \le\limsup_R\int g\,d\sigma_R
       \le r\int g\,d\sigma^0+\varepsilon\|g/w_N\|_\infty .
 \tag{Z2}
\]
当 \(\varepsilon=0\) 时，整个列上的有限权测度弱收敛，且无权逃到无穷端。这里的收敛不包括总变差收敛。

例如对 \(M\ge N,\ u>0\)，有
\[
 r f_M\le\liminf_R F_M(uR)\le\limsup_R F_M(uR)
         \le r f_M+\varepsilon u^6\max(1,u^{-N}).
\]
这是因为 \(g(s)=u^6 w_M(u^2s)\)。即使 \(M>10\)，只要在 \(N\le10\) 上控制余量，也得到同一自由核的估计。对 \(0\le a<b<\infty\)，有
\[
 \frac{r(b^3-a^3)}{5760\pi^2}\le
  \liminf_R \sigma_R((a,b))\le
  \limsup_R \sigma_R([a,b])\le
       \frac{r(b^3-a^3)}{5760\pi^2}+\varepsilon(1+\sqrt b)^N .
\]
用开窗下半连续与闭窗上半连续即可，原子不会使两端的估计失效。若 \(\varepsilon=0\)，对固定有界区间内的所有端点还有一致收敛。先用有限网格控制递增的累积函数，再由极限连续性缩小网格。

[EUCLIDEAN](EUCLIDEAN.md) 的 \(V(uR)\) 可用 \(g(s)=u^6 e^{-u\sqrt s}\)。\(B(uR)\) 中的纯自旋二部分
\[
             4(uR)^8\int\Delta(uR;s)\,d\sigma(s)
\]
则用 \(g(s)=4u^8\Delta(u;s)\)。这些核在零端连续，在无穷端有指数衰减。取 \(\varepsilon=0\) 即得各自 \(r\) 份标量的精确值。这里未一起约束单线 \(W\) 中额外的迹谱贡献。

在 (S3) 的构造内，\(\varepsilon=0\) 还使真双旋度的缩放向量完全位于所计入的二粒子子空间之和。确实每个投影有完整的自由核，且 \(\sigma_*=r\sigma^0\) 在零端也无原子。任一固定 Schwartz 涂抹的总范数平方恰为各正交投影范数平方之和，剩余向量为零。此为一次应力作用于真空的结论。仅由这个向量等式推不出整个缩放理论的高点极限。

## 二　空间积分剪切的零端要另查

对 \(U(uR)\) 的核是
\(u^5 e^{-u\sqrt s}/(2\sqrt s)\)。
它在零端无界。若在全部充分大半径有 \(F_N(R)\le C\)，则
\(\sigma((0,S])\le C' S^3\)
在小 \(S\) 成立，因此零端一致可积。此时 \(\varepsilon=0\) 确实给
\(U(uR)\to r/(80\pi^2)\)，
所有 \(M>6\) 的 \(F_M(uR)\) 也有自由值。后者在高端再用 (B5)。

若仅在给定列有等号，上述额外结论在正谱层面不成立。取 \(R_1=2,\ R_{j+1}=R_j^8\)，并取
\[
             d\sigma=d\sigma^0+
                   \sum_{j\ge1}R_j^{-13/2}\,\delta_{R_j^{-3}}.
 \tag{Z3}
\]
新增项的 \(s^{-2}\) 矩之和为 \(\sum R_j^{-1/2}<\infty\)。在第 \(j\) 个半径上，该项对 \(F_8\) 的贡献至多为 \(R_j^{-1/2}\)，更晚项的和也趋零。更早项的和至多
\(R_j^{-2}\sum_{k<j}R_k^{11/2}\to0\)。
故 \(F_8(R_j)\to f_8\)。但对 \(U(R_j)\) 同一项贡献
\(\tfrac12 e^{-R_j^{-1/2}}\to1/2\)，
因此 \(\liminf U(R_j)\ge 1/(80\pi^2)+1/2\)。这仅检验由 (Z1) 作纯测度推论时的限制，未声称 (Z3) 有完整的原 Ward 高点实现。
