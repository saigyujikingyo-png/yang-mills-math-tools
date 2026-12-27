# 多份的总零频率与逐份非零频率

ED151–160。将 [ED100–102](LINES.md) 的两被测份推广到 [ED122–127](MANY.md) 的增长被测份。此页另需 [TT51–61](../physical-trace172/LAYER.md) 的点规不变性和时长 \(L^2\ll m\le e^{C_0\sqrt\beta L^3}\)，\(\beta=O(\log L)\)，\(d_*=\beta^{-3/2}\)。在这些假设下，ED119–150 的全部结论可把副本档和余量换成
\[
 \boxed{\quad L^2 d_*\lesssim N=n-1\le V,\qquad
 \ell_N=1-\Gamma_m^{(n)}+p_h(1)+\epsilon,\quad
                     \epsilon=e^{-cV/\beta^{25}} .\quad}
 \tag{ED151}
\]
主版本 \(N\gtrsim L^2\) 的证明无需本页。这里不能把所有相位直接取成相同的相位后全份 Cauchy，那会在大部分频率多付被测份数。也不能从一开始把零频率的秩一项拆成各份。

## 1　待估计的两张表

取 \(k=J+1\le s,\ k+s=n,\ B=sM_0,\ M_0=V/256\)，\(D\) 表 \(k\) 份被测全梯度。\(F=(f_0,\ldots,f_J)=DY_\Sigma\)，局部矩阵 \(M=\operatorname{diag}(D f_i)\)。层势 Hessian
\(M_l=\alpha_l M+\kappa_l FF^\top\)，\(\alpha_l=1+\psi'((Y_\Sigma-c_l)/B)\)，\(\kappa_l=\psi''((Y_\Sigma-c_l)/B)/B\) 同 TT51。以 \(f=b(U_0)\) 作读数，按层取
\[
 u=\sqrt m\,D e^{-H_l}(1+mH_l)^{-1} f,\quad H=D u,\quad
 P_*=\sum_l Z_l\langle f,e^{-H_l}R_m(H_l)f\rangle_{\mu_l}+\epsilon.
\]
范数按 \(\sum_l Z_l E_{\mu_l}\) 合计，含全部被测指标。记 \(P_\theta\) 为各份相同的粗胞相位，\(\Pi_i\) 为第 \(i\) 份的行投影。设
\[
 a_{i\theta}=M_0^{-1/2} F^\top\Pi_i P_\theta u,\qquad
 a_\circ=(kM_0)^{-1/2} F^\top u,\qquad Z=\|a_\circ\|,\quad
 X=\sum_{\theta\ne0}\omega_\theta^{-1}\sum_i\|a_{i\theta}\|^2 .
 \tag{ED152}
\]
和 ED126 一样，\(u\) 在未读份的四格平移下等变，层权不变。对 \(\theta\ne0\)，交叉项的平均为零。故实际空间量就是 \(X\)，并且本节将证明
\[
 \mathcal G_{\rm lay}
    =\sum_{\theta\ne0}\omega_\theta^{-1}
                         \|\sum_i a_{i\theta}\|^2=X,\qquad
                 L^2 Z^2+X\le C L^2(d_*+m^{-1})P_* .
 \tag{ED153}
\]
总零频率用 **额外** 的 \(k^{-1/2}\) 归一，它并未乘在 \(X\) 上。

## 2　局部槽和混合块

BT6 的扩展已经在 ED124 检查。TT52 的谱界对全梯度直接成立。TT53 的异常截断取 \(k\) 个 [TT19](../physical-trace172/ROTATE.md) 乘积，概率并集只多 \(k\le V\)，全导数固定多项式。逐层 \(\|u\|_\infty\le C\sqrt m\) 的曲率下端一致，故所有异常项仍可吸收到 \(\epsilon\)。令 \(p\) 为 TT54 的块对角局部化乘子，坏边数至多 \(C kV/\beta^5\)。在支撑上
\[
                  \sqrt{\kappa_l}|(I-p)F|
                       \le C\sqrt{k/s}\,\beta^{-2}.
 \tag{ED154}
\]
TT55 的局部矩阵项 \(\kappa_l M(F^\top u)\) 取全范数付
\(C\sqrt{kV}\sqrt{kM_0}Z/B\le C(k/s)Z\)。其余涉及 \(\kappa_l,\kappa_l'\) 项仍至多 \(C\sqrt{P_*/B}\)，因 \(|F|\le C\sqrt B\) 且 \(\|M\|_{\rm op}\le C\)。[TT4–8](../physical-trace172/WINDOW.md) 的两个槽均用直和，混合块对另一份的点规导数为零。TT8 只对同份的近邻行列使用，即局部三槽源和 \(\kappa_l M(F^\top u)\) 非零处。固定一个列，半径 \(d\) 的这类行至多 \(C(1+d)^4\)，不乘 \(k\)。对剩下的张量用两个槽的整体能量，交叉局部化按 TT54 先合并再完成平方。因此 TT56 的第二式成为
\[
 \beta^{-1/2}\mathcal E\le
 C[(d_*+m^{-1})P_*+\beta^{-1/2}(k/s)^2 Z^2].
 \tag{ED155}
\]
这里 \(\mathcal E\) 为 TT8 两槽能量按全部盒及两份行列标号求和，不是 ED97 的标量速度。

把 \(H_{ij}\) 两个槽属于不同副本的块 **全部归入远区**，即使两行的格坐标相同。其余远区仍为同份且起点距至少 \(d=\lfloor\sqrt L\rfloor\)。证明
\[
 \|H_{\rm far}\|^2\le C(m^{-1}+L^{-1}+\beta L^{-2})P_* .
 \tag{ED156}
\]
在 [WF23](../physical-forms162/README.md) 的加权版使用细格相位
\(\chi_{\alpha,x}=\varepsilon_\alpha e^{{\rm i}\xi\cdot x}\)，每个副本独立取公平 \(\varepsilon_\alpha=\pm1\)，\(\xi\) 取 TT57 的频率盒。原 \(u\) 是精确梯度，所以调相后外微分的平方仍给 \(|\chi_i-\chi_j|^2|H_{ij}|^2/2\)。不同副本的相位差平方均值是二，同份远区由 TT57 的有限几何和给正下端。局部矩阵每个非零块上的随机符号相同，代价至多 \(C/d^2\) 乘 \(\|u\|^2\)。未调相的秩一项取负可舍。调相后的项先按独立符号消交叉，再把频率盒扩到全频作 Parseval，
\[
 \frac C{B\,\#\{\xi\}}\sum_\alpha\sum_{\xi\ {\rm 全频}}
             \|F^\top\Pi_\alpha P'_\xi u\|^2
 \le \frac{C V\beta}{B\,\#\{\xi\}}\|u\|^2
                       \le C\beta L^{-2}P_* .
 \tag{ED157}
\]
每份每格点只有固定个行，\(P'_\xi\) 是细相位，\(\#\{\xi\}\) 在分母始终是原盒大小，至少 \(cL^2\)。用 TT52 即得 ED156。

## 3　导数及最终吸收

取 \(w_0=L^2,\ w_\theta=\omega_\theta^{-1}\) 于非零频，\(z=F\) 或 TT9 的 \(b_{\rm rot}=\operatorname{diag}(R_\alpha)F\)。逐份应用 [RT141](../physical-return171/PHASE.md)、TT25 后有
\[
 \sum_{i,\theta} w_\theta\left[
 M_0^{-1}\|H^\top\Pi_i P_\theta z\|^2+
                 \|D(\Xi\overline{a_{i\theta}})\|^2\right]
             \le C(\beta^2 L+L^2/m)P_* .
 \tag{ED158}
\]
确实近块对固定导数槽只在同份，锚点半径平方至多 \(L\)。零频的 Cauchy 计数为 \(C L^2 d^4/M_0\le C\)。远块按每份行、每个全导数槽分别用 TT25，平方后合计付 \(CL^2\|H_{\rm far}\|^2\)，\((1-\Xi)H\) 只用 TT53。微分 \(F\) 只给局部 \(M\Pi_i\) 的项，逐份平方和只付 \(\|u\|^2\) 的固定倍。对总零模的导数或 \(H^\top z/\sqrt{kM_0}\)，用 \(k^{-1/2}\sum_i\) 的 Cauchy 即有同一上端。

先在 TT11、59 取 \(P=I,\ \phi=\Xi\overline{a_\circ}\)，整式乘 \(L^2/\sqrt{kM_0}\)。点规和相位交换项为零，秩一余项非正，因 \(F^\top b_{\rm rot}\ge0\)。局部行配对先作各份零频 Fourier，再按 \(k^{-1/2}\) 作 Cauchy，TT25、TT16–17 的逐份大盒系数都一致。特别好行的带和只用同份的 \(H\)，其平方费用由 ED155 给出。记 \(D_*=(d_*+m^{-1})P_*\)。于是同 TT60 得
\[
 Z^2\le C[D_*+Z\{\sqrt{D_*}+\beta^{-1/4}(k/s)Z\}],
                         \qquad Z^2\le C' D_* .
 \tag{ED159}
\]
这一步不要求每份各自的 \(F_\alpha^\top u_\alpha\) 与总和同号。

再对 \(\theta\ne0\) 用 \(P=\Pi_iP_\theta,\ \phi=\Xi\overline{a_{i\theta}}\)，乘 \(w_\theta/\sqrt{M_0}\)，合计 \(i,\theta\)。TT11 对 \(P\) 线性，且 \(\Pi_i\) 与未调相局部块全部对易。故所有局部项沿用 TT24–26 的逐份证明，再按各份平方和作 Cauchy。跨份导数由 ED158 支付。TT59 的新平方费用，令 \(z_{i,x}=\sum_{e\in(i,x)} F_e (b_{\rm rot})_e\)，按 TT25 每份 \(\Xi^2\sum_\theta w_\theta|\widehat z_i|^2\le C L^2 V\)，故
\[
 \sum_{i,\theta\ne0}w_\theta
       \|\kappa_l\Xi(F^\top u)\widehat z_i(\theta)\|^2
   \le C B^{-2} k L^2 V(kM_0)Z^2
   \le C L^2(k/s)^2 Z^2 .
 \tag{ED160}
\]
这里 \(\widehat z_i\) 的酉归一已含 \(M_0^{-1/2}\)，内层边方向及颜色求和。用 ED159 吸收，整体得 \(X\le C L^2 D_*+C L\sqrt{X D_*}\)，即 ED153。

最后在 ED124 的逐对论证中取 \(t=m\)。RT31 的第二行不估成 \(CL^2\mathcal N_l\)，把 \(w_l\tau_l\) 作为所有粗点共有的系数先提出，按 TT61 留 \(\mathcal G_{\rm lay}/s\)。其余各行和负读数的处理不变。ED153 即把 ED124 的 \(1+L^2/s\) 换成 \(1+(L^2/s)(d_*+m^{-1})\)，指数误差换成 \(\epsilon\)。这在 ED151 的范围是常数，故 ED127 及其后证明均适用。原来不使用 TT 输入的版本独立保留。
