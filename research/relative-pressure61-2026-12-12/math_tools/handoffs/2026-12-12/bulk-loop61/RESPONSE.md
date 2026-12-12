# 任意真实回拉与小闭路的高斯响应

令 \(B_k\) 为 [SOURCE §3](SOURCE.md) 的任意固定层有界规范不变读数，\(\|B_k\|_\infty\le M\)，\(B_N\) 是同一原场上的真实回拉，\(D_N(U_N)=\operatorname{Var}(B_{N-1}(U_{N-1})\mid U_N)\)。这里允许 \(B_{N-1}\) 读远离本地小环的任意多粗键。采用 [LOOP](LOOP.md) 的 \(X_i,Z_i\) 和 \(R\)，取 \(5<q<11/2\)，\(L,J,H\) 为 [SOURCE (216)](SOURCE.md) 的最细一步参数。可将任意牵涉的有限个原层读数按同一历史分别回拉。

## 1　一步响应和同一噪声

令
\[
          P_i=\sum_b |c_{ib}|m_{ib}\sqrt{\log(2+m_{ib})}.
\]
在 \(\tau\) 的支撑上，\(Z_i\) 仅动中心半宽 \(3R+2\) 的细边。其所有受影响补丁及相邻连接道都在扩大盒内，因 \(H=o(R)\)。扩大盒有共同小规上端 \(a=C_*\ell^3/\sqrt\beta\)，故 \(J^4 L a=o(1)\)。由 [FRAME §4](FRAME.md)，\(B_N\) 在这些输入坐标上光滑，即使 \(B_{N-1}\) 只有可测性。要求作分部积分的是乘截断后的量，扩大盒之外无需原场光滑。由 [PULLBACK (231)–(232)](PULLBACK.md)，有
\[
 \begin{split}
 \beta^{-1/2} Z_i B_N
     &=E\left[(B_{N-1}-B_N)
          \sum_b\langle \beta^{-1/2} S_b,(M_{\rm pred} Z_i)_b\rangle
                                             \ \middle|\ U_N\right],\\
       \beta^{-1/2}|Z_i B_N|
                &\le C_G\sqrt{b_0}\,L^{-1} P_i\sqrt{D_N(U_N)} .
 \end{split}                                                       \tag{243}
\]
这里 \(M_{\rm pred}\) 是 (221) 的微分，\(S_b\) 是**同一步条件噪声**的得分。它没有重新抽取一份独立于 \(B_{N-1}\) 的噪声。截断支撑以外将等式两侧均定义为零。只要 \(B_{N-1}\) 规范不变，这一估计就不使用任何下一层导数。若这些导数在局部光滑分支内可得，还可以直接将 [PULLBACK (234)](PULLBACK.md) 代入第一式，保留所有粗键正则和失正则项。

于是 [LOOP (211)](LOOP.md) 对 \(B=B_N\) 适用。特别地，令 \(s_i>0\) 为该页有限表的归一化，\(s_i,s_i^{-1}\) 至多 \(\beta\) 的固定幂，并取
\[
   v_i/s_i^2=O(1),\qquad
   \delta_*=\max_i(\varepsilon_\beta D_i/s_i+\sqrt a\, M_i/s_i),\qquad
                    \rho_*=\max_i P_i/(L s_i).
\]
\(D_i,M_i\) 在此表示闭流的长度费用，\(D_N(U_N)\) 才是条件方差。若 \(\delta_*\le1\)，则每个固定多项式 \(f\) 和固定 \(1\le m<\infty\) 有
\[
 \begin{split}
 &\left\| E[B_N f((X_i/s_i)_i)\mid\mathcal E]
    - E[B_N\mid\mathcal E]\,E_{\mathcal N} f\right\|_m\\
 &\hspace{12mm}\le C_{f,m}
      \left[M\delta_*+\sqrt{b_0}\,\rho_*\,\|\sqrt{D_N}\|_{2m}\right]
                                            +M O(\beta^{-\infty}).
 \end{split}                                                       \tag{244}
\]
\(\mathcal N\) 为协方差 \((\Sigma_{ij}/(s_is_j))\) 的高斯。按单项式次数归纳，用 (211) 的主项逐对收缩；每次导数项用 (243)、条件 Jensen 和 Hölder，其他余项用 (209)、(212)。这一步不将 \(B_N\) 当成小环的独立因子。若取无条件数值误差，导数项可直接付 \(\rho_*(ED_N)^{1/2}\)，由 Cauchy 即可。

## 2　尺度及限制

对每根无向边最多一次的原闭路取 \(s_i=\sqrt{v_i}\)，有 \(s_i\ge\sqrt{m_i}/4\)。因此若 \(m_i\le\beta^{1/3-\epsilon}\) 且 \(m_i\log(2+m_i)=o(L^2)\)，(244) 的归一化误差对所有共同有界的真实回拉一致趋零；在此尺度也可按 [LOOP (213)](LOOP.md) 换回原环。特别包含 \(m_i=O(J L)\)，因为 \(J\le C\sqrt{\log L}\) 及 (216)。共有锚点的多个环保留它们的协方差。

对 [LAST](LAST.md) 的平移平均闭流，若按其自然标准差 \(1/J\) 归一，单用 \(P_i/(Ls_i)\) 则没有同样的趋零上端。该情形在固定粗图上可直接用 (242)，一般粗图则保留 (243) 的真实响应。对固定物理层的代理，不可把“每条确定的原小环上响应小”解释为整个增长支架上的总方差已经小。沿层累计须保留 (233) 的条件方差和 (237) 的失正则项。
