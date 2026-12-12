# 基本面读数的整段时间极限

沿用 [PLAQUETTE (22)–(26)](PLAQUETTE.md) 和 [SERIES (1)](SERIES.md)。下面消去等时快方差的影响。时间仍用真实真空归一转移 \(L_\beta=T_\beta/\lambda_{0,1}\)，每次是一格。取
\[
   m=\lceil L(1+\log\beta)^2\rceil,\quad
   g_W=(Q_W-\langle v_0,Q_Wv_0\rangle)v_0,\quad
   b_W^2=2d\,\operatorname{tr}(WAWA).
\]
则对每个固定紧连通单 Lie 群和给定表示，有
\[
 \boxed{\quad\sup_{n\ge 2m}
 \left|\frac{V^2}{\kappa^2}
   \langle f(O_W),L_\beta^n f(O_W)\rangle
    -\frac{\langle g_W,e^{-n\kappa(H-E_0)}g_W\rangle}{b_W^2}
 \right|\ \longrightarrow\ 0 .\quad}                               \tag{27}
\]
这对所有单位 \(W\) 一致，亦适用于单面归一实迹，以 \(W=e_i e_i^{\mathsf T}\) 为准。\(A\) 在 (22) 中按每个真实盒取值。式 (27) 是绝对误差结论，未在任意大 \(n\) 上用极限首项估算相对误差。

## 1　抑制一个快向量到高于信号的精度

用中性空间的 \(\mathcal I=\mathcal I_{\beta,1}\) 及 [REDUCE (8)–(9)](REDUCE.md) 的首个生成元，置
\[
 \mathcal U=\mathcal I (1+u^2 S_2),\qquad
 C=\mathcal T_2+[B,S_2]+E_0 B .
\]
则 \(C\) 保持 \(P\) 和 \(Q_f\) 两个空间。对测试族 \(v\)，
\[
 L_\beta \mathcal U v=
       \mathcal U(B+\kappa C)v+O(\operatorname{poly}(L)u^3)          \tag{28}
\]
在原范数成立。相对真空分母由 (12) 给出。对固定次数的一组输入，余项在该多项式系数的范数单位球上一致，可以按输入范数乘回。具体取有限个固定慢函数的线性无关基，快部用固定最高次数下的标准 Hermite 基。基数和各测试估计至多多项式，故这一线性估计直接由 (5) 得到。

若 \(Pv=0\)，在 \(\mathcal X_L\) 中取
\[
 y_k=B^k v,\qquad z_k=\sum_{j=0}^{k-1}B^{k-1-j} C B^j v,\qquad z_0=0 .
\]
\(B\) 保持 Hermite 次数，\(C\) 只用一次，故两族只需固定慢函数表及一次扩大的最高快次数。对 \(r=1-c/L\in(0,1)\)，其范数分别至多 \(\operatorname{poly}(L)r^k\) 和 \(\operatorname{poly}(L)k r^{k-1}\)。将 (28) 用在 \(y_k+\kappa z_k\) 上，比较 \(\mathcal U(y_{k+1}+\kappa z_{k+1})\)，另付一项 \(\kappa^2\mathcal U C z_k\)。原真转移是收缩，逐步误差在所有 \(k\ge0\) 的和至多 \(\operatorname{poly}(L)u^3\)，因为两串几何和分别为 \(O(L)\) 与 \(O(L^2)\)。从而
\[
 \sup_{k\ge m}\|L_\beta^k\mathcal U v\|=O(\operatorname{poly}(L)u^3)
                                   =o(\kappa/V).                   \tag{29}
\]
这一步不用预先确定哪些真实激发来自快模，也无需以 \(O(u^3)\) 的单步误差乘上一个无界总时长。

## 2　从裸面到慢向量

设 \(W^0=\tau^{-2}O_W-d\operatorname{tr}(WA)\)。在 (24) 展开后依次记 \(W^0=M_0+uM_1+u^2 M_2+\cdots\)。这里 \(M_i\) 为本页临时乘子。对 \(\Omega\) 用 (12) 的高阶标架，\(v_0\) 为零阶，二阶为 \(w_0+S_2v_0\)，\(w_0\) 是纯慢的。将 \(W^0\Omega\) 在 \(\mathcal U\) 的坐标下展开到 \(u^2\)，三项依次为
\[
    M_0v_0,\qquad M_1v_0,\qquad
    M_2v_0+M_0 w_0+[M_0,S_2]v_0 .
\]
即右侧向量和乘回 \(\mathcal U\) 后与 \(W^0\Omega\) 的原范数误差为 \(O(\operatorname{poly}(L)u^3)\)。证明与 (24) 的真谱标架误差相同。前两项的 \(P\) 投影分别由快均值及奇偶性为零。第三项中 \(P M_0 w_0=0\)，对易子投影的两项均为 \(x\) 的不变线性函数乘 \(v_0\)，亦为零。\(P M_2v_0=Q_Wv_0/V\)。取真空均值时还会有 \(O(\operatorname{poly}(L)u^3)\) 的误差，因为 \(\mathcal U^*\mathcal U=I+O(\operatorname{poly}(L)u^4)\) 在这些测试向量的矩阵元上成立。

现在减去该真空均值并用 (23) 的标准差除。 (29) 给
\[
   \left\|\frac{V}{\kappa}L_\beta^m f(O_W)
               - b_W^{-1} L_\beta^m\mathcal I g_W\right\|=o(1).
\]
\(\mathcal U\) 对剩下的慢项换作 \(\mathcal I\) 误差为 \(o(1)\)。最后因 \(m\kappa\to0\) 及 (5)，
\(\|L_\beta^m\mathcal I g_W-\mathcal I g_W\|\le
  m\operatorname{poly}(L)\kappa=o(1)\)。单面实迹方向整体符号为负，相关的两端相同，该符号消去。

## 3　任意长剩余传播

以 \(g_W\) 的有限组 \(H\) 本征向量投影逼近 \(g_W\)，对单位 \(W\) 一致，因为初始空间有限维。映射 \(\mathcal I\) 是收缩，且在每个固定的有限谱簇内，(12) 的真谱标架与 \(\mathcal I\) 作用到该簇的差为 \(o(1)\)。对固定 \(E>E_0\)，
\[
  \sup_{j\ge0}|e^{-j(\kappa(E-E_0)+o(\kappa))}-e^{-j\kappa(E-E_0)}|
      \longrightarrow0
\]
直接由正指数和中值定理。故在任意剩余时长上先用有限秩逼近，再由两边收缩去掉尾部。对 \(n-2m\) 应用上述结论，最后用 \(m\kappa\to0\) 将慢时间改回 \(n\kappa\)，即得 (27)。例如 \(n=2m\) 时，左侧未缩放的自相关已降到 \(\kappa^2/V^2\) 量级，系数为 \(\|g_W\|^2/b_W^2+o(1)\)。这一时间窗保留整个慢波形，不能据此把 \(m a\) 换为固定物理宽度。
