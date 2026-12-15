# 从有限盒到同一裸参数的普通热压

沿用 [Q1](RECTANGLE.md)。记 \(p_\infty\) 为固定裸格的全热力学压强，\(p_\infty(t)\) 为只固定时间 \(t\) 而令三个空间周期独立向无穷的压强。这里 \(t\ge\tau>0\) 先取原格对齐。两个极限都在**同一** \(\beta_N=A.\beta(N,p,N)\) 与 \(d_N\) 下定义，不要求重新调参。令
\[
      e_{R,N}(t)=t[p_\infty(t)-p_\infty],
      \qquad
      \sigma_{R,N}(t)=2t[p_\infty(t)-p_\infty(2t)].
\]
左边保留原物理盒 \(R\) 的下标，仅因它出现在裸参数中。右边的空间已经无限大。以下暂略这些下标。

## 1　误差和限序

对任意原格对齐的空间周期 \(L_i\ge\tau\) 记 \(V=\prod_{i=1}^3 L_i,\ E=\sum_i L_i^{-1}\)。有
\[
 \begin{split}
   0&\le p(t,\mathbf L)-p_\infty(t)\le C_\tau E,\\
   0&\le V^{-1} a^{-1}\log\|T_{\mathbf L}\|-p_\infty\le C_\tau E,\\
   \left|V^{-1}S_{\mathbf L}(t)-e(t)\right|
                   &\le C_\tau t E,\qquad
   \left|V^{-1}S_{2,\mathbf L}(t)-\sigma(t)\right|
                   \le 2 C_\tau t E.                              \tag{Q13}
 \end{split}
\]
首行把 (Q12) 限于三个空间方向。第二行令时间趋于无穷，或直接对 (Q1) 取时间极限。后两项分别取两个非负、同上端的误差之差。第一、二行的量可以各自含很大的逐格费用，第三行只有热贡献。特别
\[
   0\le e(t)\le C_\tau,\qquad
       e(t)\le \sigma(t)=2e(t)-e(2t)\le2e(t).
\]
\(e(t),\sigma(t)\) 分别为真实真空归一热对数迹和二阶热熵的无限空间密度，随 \(t\) 不增。固定裸格上由望远镜
\[
                  e(t)=\sum_{h\ge0}2^{-h-1}\sigma(2^h t).          \tag{Q14}
\]
截在 \(h<m\) 只漏 \(2^{-m} e(2^m t)\le C_\tau 2^{-m}\)。对每个固定裸格仍可有依赖该格的额外衰减，本页不假设它对所有格距一致。

## 2　同一提取中全部支撑相

若十月实际提取中任一支撑相在 \((0,g)\) 有非零谱，按 [CONE (7)](../physical-cone83/CONE.md)，在原提取所有充分大 \(R\)，每个这样的 \(R\) 上所有充分细格，有
\[
 c_g e^{-g t}\le R^{-3} J_R(t)\le R^{-3}S_R(t)
                \le e_{R,N}(t)+3 C_\tau t/R
                  \qquad(\tau\le t\le R/2).                       \tag{Q15}
\]
第一项只由真低窗见证给出。后两项不需要热迹收敛到某个预设相的谱。取固定正整数 \(t\)，它对每个 \(N\) 都是整步，定义
\[
             e_*(t)=\liminf_R\liminf_N e_{R,N}(t)
\]
且下极限分别限于原大盒和原细格提取。则每个支撑相有
\[
    \Delta_\xi\ge
      \limsup_{t\in\mathbb N,\ t\to\infty} \frac1t\log\frac1{e_*(t)}.
                                                                    \tag{Q16}
\]
取 \(e_*(t)=0\) 时为正无穷。也可用 \(\sigma_*(t)\)，因为两者至多差固定因子二。若同格 \(t_R\sim C\log R\) 的热压有 \(e_{R,N}(t_R)\le R^{-\delta+o(1)}\)，沿原提取一条无界体积子列、每盒有任意细所选格即可，由 (Q15) 有 \(\Delta_\xi\ge\min(\delta,1)/C\)。这一版的上限 1 来自空间误差 \(t/R\)。若先固定 \(t\) 再取两层限，(Q16) 无此损失。

## 3　尚缺的红外估计

(Q13)–(Q16) 是把有限盒上端换成普通无限空间热压的充分接口。没有证明 \(e_*(t)\) 随 \(t\) 指数下降。只用有界、非负、递减、凸与 (Q14) 无法强迫该结论。例如 \(e(t)=t^{-3}\) 在 \(t\ge1\) 满足这些性质，\(\sigma(t)=(2-2^{-3})e(t)\)。这个标量对照只针对最后的推理，不是所选 Wilson 轨迹的实现。
