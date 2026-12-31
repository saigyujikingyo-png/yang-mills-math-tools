# PV292　把 PI64 的均值上界改成逐样本的正部上界

这里直接用 [PI58–61](Array.md) 的原峰输入和同一缺带模板。不加小首根列或任何新的压强假设。只需要单份和两份的给号近似。\(U_*\) 是任一固定位置的相同确定盒读数，\(\mu=\mu_T,\ p=\mu(G\ne\bot)\)，\(P_+=\mu(\cdot\mid G\ne\bot)\)。沿用 PI62 的平衡更新及保留条件。以下也适用于各阵列可测函数闭线性张成上的压缩。固定 \(0<\xi<\gamma\)，定义
\[
 r_\xi=\operatorname{rank}\mathbf1_{(\gamma-\xi,1]}(K_{\rm sym}),\qquad
 d_\xi=\min\{1,L^{-1}\log(1+r_\xi)\}.
\]
无穷秩时取 \(d_\xi=1\)。

## 1　只在峰圆上检查的结论

对 [#282](../physical-slab282/README.md) 和 PI64 的三刀、同一 \(U_*\) 及 \(V\)，记 \(D_T=i_{\mu_T}(z_0^\circ:z_{T/2}^\circ)\)。则
\[
 \boxed{\quad E_{\mu_T}(A_T-S_{\rm br}-d_\xi[D_T]_0^L)_+=o(L).\quad}    \tag{PV9}
\]
这里没有把同一份场上的 \(D_T\) 改成它的均值。任意固定 \(t>0\) 下，若 \(\Pr\{A_T-S_{\rm br}\ge t L\}\) 有正下端，则 \(r_\xi\ge X^{t-o(1)}\)。PI64 用这批样本的均值，若只有很小的正比例样本达到 \(tL\)，上式仍保留指数 \(t\)。

对外部完整补臂 \(O\) 或其任一子记录 \(V\)，还有
\[
 E_\mu\left(i_\mu(U_*:V)-d_\xi[D_T]_0^L\right)_+=o(L).                 \tag{PV10}
\]
只需 PI21 的几何，\(V\) 可完整保留时间键。对应单位圆上 \(Z\) 取任一正距全片或其环，另有
\[
 E_{\mu_1}\left(i_{\mu_1}(U:Z)-d_\xi L\right)_+=o(L).                 \tag{PV11}
\]
这限制了**整份信息密度分布的上尾**。下述门槛是实得单盒信息，允许在同一真号下仍有波动。

## 2　按单盒后验频率选取谱测试

各阵列 \(s\) 有 \(k_s\to\infty\) 次真实时间平移。更一般地，阵列数可逐层任意有限增长，只要有共同几何余量且 \(\min_s k_s\to\infty\)。概率权 \(w_s\) 及阵列仍预先给定，实际更新后才决定保住哪几组，总保住权至少 \(\gamma\) 的概率为 \(1-o(1)\)。以下所有小误差按单阵列一致，再用 \(w_s\) 作平均。

取任一固定 \(0<\alpha_0<1\)。对 \(\alpha\in[\alpha_0,1]\) 用同一位置的真表定义
\[
 R_i(u)=\frac{\mu(G=i\mid U_*=u)}{\mu(G=i)}\quad (i\ne\bot),\qquad
 f(u)=\mathbf1_{\{\max_iR_i(u)\ge X^\alpha\}} .
\]
所有位置的 \(u\) 先按平移拉回，用这一张函数表。记
\[
 a_i=E_+\big([i_{P_+}(G:U_*)]_0^L/L\mid G=i\big),\qquad
 b_i=E_+(f(U_*)\mid G=i),\qquad
 q_i=P_+(R_i(U_*)\ge X^\alpha\mid G=i).
\]
则 \(b_i\ge q_i\)，且 \(a_i\ge(\alpha-\log(1/p)/L)q_i\)。确实
\[
 \log R_G(U_*)=i_{P_+}(G:U_*)+\log\frac{\mu(G\ne\bot\mid U_*)}{p}
                   \le i_{P_+}(G:U_*)+\log(1/p).
\]
设 \(A_s=[C_{T,s}^{(k_s)}/(k_sL)]_0^1\) 是 PI61 的阵列函数，令
\[
 B_s=k_s^{-1}\sum_{r\le k_s} f(U_{sr}),\quad
 g_s=\sqrt{\min\{2A_s/\alpha_0,B_s\}},\qquad
 g=\mathbf1_{G\ne\bot}\sqrt{\min\{2a_G/\alpha_0,b_G\}}.
\]
空号时 \(g=0\)。由 PI58 单臂的连号比较及两臂给号后近似独立，
\[
 E_+|B_s-b_G|^2\le k_s^{-1}+o(1).
\]
两臂只需实际阵列中相隔固定正距，不需要能同时放进单位圆。即使阈值有原子，TV 比较用的是同一个 \(f\)，故也适用于逐层变动的 \(\alpha\)。结合 PI61，\(\sup_s E_\mu|g_s^2-g^2|=o(1)\)，且
\(E_\mu g^2\ge p\sum_iP_+(G=i)q_i\)。空号时只用 \(A_s\) 的上端，未要求 \(B_s\) 识别两支。

若 \(B_s>0\)，依预定次序报一对 \(a=(r,i)\) 使 \(R_i(U_{sr})\ge X^\alpha\)，否则弃权。对每个报告原子，\(\Pr_\mu(a)\le X^{-\alpha}\)，因为峰圆上 \(U_{sr}\) 的未筛选边缘严格相同且 \(E_\mu R_i(U_*)=1\)。弃权时 \(g_s=0\)。令
\[
 v_{s,a}=g_s\mathbf1_{\{\text{报告}=a\}},\qquad
 R=\sum_s w_s\sum_{a}v_{s,a}\otimes v_{s,a}.
\]
互斥性、双边缘和保留规则给
\[
 \|R\|\le X^{-\alpha},\quad {\rm Tr}\,R=E g^2+o(1),\quad
 {\rm Tr}(R K_{\rm sym})\ge\gamma E g^2-o(1).
\]
末式逐样本在保住的阵列上得到 \(w_sg_s(x)^2\)，其余阵列的乘积非负。把 \(g_s(x)^2\) 换成 \(g(x)^2\) 的总均值损失至多 \(\sum_s w_s E|g_s^2-g^2|=o(1)\)。因此按 PI54 的谱投影步骤
\[
 \boxed{\quad
 \xi\,\mu\{G\ne\bot,\ R_G(U_*)\ge X^\alpha\}
                       \le X^{-\alpha}r_\xi+o(1).
 \quad}                                                           \tag{PV12}
\]
若需压缩版本，测试向量本身均在各阵列函数的联合闭张成中。此证明亦使 PI62 的定阵列数限制可以放宽。谱隙式直接用
\[
 \gamma E|Y(x)-Y(y)|
 \le\sum_s w_s E(|Y(x)-A_s(x)|+|Y(y)-A_s(y)|)+o(1)
\]
代替有限求并，然后仍以 \(A_1\) 测 Rayleigh 商。

## 3　移回可见记录

固定 \(0<\eta<1/3\)。若 \(d_\xi+\eta\le1\)，在 PV12 取 \(\alpha=d_\xi+\eta,\ \alpha_0=\eta\)，右端至多 \(X^{-\eta}+o(1)\)。上节后验恒等式中最后一个对数项在 \(P_+\) 下的绝对均值为 \(O(1)\)，因 \(d(P_+)_{U_*}/d\mu_{U_*}\le1/p\)。于是 \(P_+\) 下 \([i_{P_+}(G:U_*)]_0^L/L>d_\xi+2\eta\) 的概率趋零。若 \(d_\xi+\eta>1\)，该事件本来就为空。先取列限再令 \(\eta\downarrow0\) 即得截断正部上端。

据 PI61 证明，非空支下 \(i_{P_+}(G:U_*)\) 的截断与本位置 \([i_{\mu_1}(U_*:Z)]_0^L\) 平均绝对差为 \(o(L)\)。按 PI21 前的单位窗比较及 AR17，可转到未截断的单位圆互信息密度，得 PV11。接 PI21 和 PI13 对径片判别，得 PV10 的整补臂式。改为 \(V\) 只付条件信息密度负部的均值至多一。最后按 [AR15](../physical-relay290/Halving.md)，\(E_\mu(A_T-S_{\rm br}-S_{{\rm box},T})_+=o(L)\)，且 [SL2](../physical-slab282/Setup.md) 逐点给 \(S_{{\rm box},T}\le[i_\mu(U_*:V)]_0^L\)。这就证明 PV9。

误差不控制消失概率的上尾。这里对称化更新的根仍属辅助动力学。PV9 未证明存在有给定秩上端的 Wilson 更新，也没有给三刀缺额的独立下端。
