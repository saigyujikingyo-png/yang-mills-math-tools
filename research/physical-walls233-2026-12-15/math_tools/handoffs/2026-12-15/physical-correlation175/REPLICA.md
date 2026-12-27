# 交区条件下的双副本留存

2026-12-17，EW66–70。沿 [EW14–26](MASK.md)、[EW27–30](WINDOWS.md)、[原整色 (29)](../physical-stride168/INPUT.md) 和 [EC53–56](../physical-echo174/APPLICATION.md)。硬掩码的乘积没有交出 EC52 所要的 Dirichlet 上端。此处直接从逐号错率取共同谱窗。

## 1　同一批号上的所有组合

对 EW29 的任意一份报告族，记 \(Z_\ell=XL^2\ell\)，
\[
 \begin{split}
 \bar u&=\sum_{j\in J_*} T_j u_j(C_j),\qquad
 d_0=X^{-1}+X\bar u,\\
 d_C&= X^{-1}+\min\{X\mathcal R,\sqrt{\mathcal I_C}
                  +X\mathcal I_C/\log(2+X^2\mathcal I_C)\}.
 \end{split}\tag{EW66}
\]
\(r\) 取足够大的固定常数。则 \(d_0\le K d_C\)，并且 \(d_0\le K\)，分别由 EW17 的加权证明及 \(u_j\le q_j\) 得到。

任意预定 \(0<\delta,\omega<1/10\)，可先在 EW6 取删号质量小于 \(\omega/2\)，再取 \(r\) 大、\(c\) 小，使得在 \(s=c Z_\ell/d_0\) 时有一组 \(J\subseteq J_*\) 满足
\[
 p(J^c)\le\omega,\qquad
 \mathsf A^*(1-e^{-sH_0})\mathsf A\preceq 2\delta I,\qquad
 \mathsf A z=\sum_{j\in J}z_j I_j/\sqrt{p_j}.
 \tag{EW67}
\]
确实 EW16 给 \(\sum_{j\in J_*}p_j p_j(s)\le K/r+Kc\)。取小于 \(\omega\delta/2\)，再去掉 \(p_j(s)>\delta\) 的号即可。对任意系数在舍去号上补零，令 \(g(j)=z_j/\sqrt{p_j}\)。型值为
\(\tfrac12 E|g(A(U_s))-g(A(U_0))|^2\)。
在两号不同时，平方至多为两端平方和的两倍。由可逆性和保留行错率上端即得 EW67。这里删号仍按原坐标，没有换成线性组合后再择子空间。

令 \(\mathsf H=\mathbf1_{[0,1/s]}(H_0)\mathsf A\)，有
\[
 \|\mathsf H-\mathsf A\|_{\rm op}^2\le 2\delta/(1-e^{-1}),\quad
 \|\mathsf H\|_{\rm op}\le1,\qquad
 \mathsf H^*G_{\rm hb}\mathsf H\preceq (K/s)I .
 \tag{EW68}
\]
前两式由谱定理，末式用 \(1/s\) 已落在 [OD51](../physical-order166/README.md) 的低带及 \(\mathsf H^*H_0\mathsf H\preceq I/s\)。\(G_{\rm hb}\) 是各单根原热浴亏损之和。此处只保证任意小的固定误差。没有声称 EC53 的 \(1/X\) 误差也能和 EW66 的改进并得。

## 2　整色逐对保和重抽

两份起点独立同律。用先后回文角向扫描、中间逐对保和重抽的整色正收缩 \(T\)。置
\(B=(\mathsf A\otimes\mathsf A)|_{\wedge^2}\)，
\(B^\circ=(\mathsf H\otimes\mathsf H)|_{\wedge^2}\)。此页的 \(B\) 专指反对称列算子。由 EW68、[D2](../physical-dirac168/REPLICA.md) 有
\(\|B-B^\circ\|_{\rm op}^2\le K\delta,\quad
(B^\circ)^*(1-T)B^\circ\preceq (K/s)I\)。
取固定 \(D\) 充分大。先在 \(B^\circ\) 上舍去 \(1-T>D/s\) 的部分，再用三角转回 \(B\)，并按 [SC4](../physical-scales159/README.md) 扣除固定空间。原 \(Bz\) 逐点至多 \(KX\|z\|\)，固定部分平方至多 \(KX^2e^{-c'L^4}\|z\|^2\)。故
\[
 \begin{split}
 B^*\mathbf1_{[1-D/s,1)}(T)B
 &\succeq [1-K\delta-K/D-KX^2 e^{-c'L^4}]I,\\
 \boxed{\quad
 \Gamma_m\ge c''\exp(-K'md_0/Z_\ell)
       \ge c''\exp(-K''md_C/Z_\ell)
 \quad}&\qquad (m=0,1,2,\ldots).
 \end{split}\tag{EW69}
\]
第一式中 \(K\) 来自 EW68 的投影误差及 D2、OD51、SC4，可先选 \(\delta\) 小、\(D\) 大，再固定 \(r,c\)。\(\Gamma_m\) 用全体 \(\binom M2\) 个单位反对称列
\((I_j\otimes I_k-I_k\otimes I_j)/\sqrt{2p_jp_k}\)
的平均留存。只保留 \(J\) 中的列就有固定正比例。每个颜色共用 \(J\)，不要求它们的投影对易。下端对扣固定项的平均亦成立。

因此 \(\Gamma_m\le K_0 X^{-\kappa}\)，\(\kappa>0\) 固定，迫使
\(m\ge c_\kappa XL^2\ell^2/d_C\)。
例如某份报告满足 \(\mathcal I_C=O(1/X)\)，则幂次小量至少需要 \(c_\kappa XL^2\ell^3\)。这里的 \(\Gamma_m\) 始终是保留原序减去互换末序的量。

## 3　由一次已知损失反查每份报告

若单份原错率 \(p(m)\ge1/4\)，令 \(a=Z_\ell/m\)。若双份 \(\Gamma_m\le K_0 X^{-\kappa}\)，令 \(a=Z_\ell\ell/m\)。由 EW16 的加权证明或 EW69，在两种情况下均有 \(d_0\ge c a\)。令 \(z=(c'a-K'/X)_+\)，取 \(c'\) 充分小、\(K'\) 充分大。则在同一张格上每一份满足 EW29 的报告族都必须有
\[
 \boxed{\qquad
        X\mathcal R\ge z,\qquad
        \mathcal I_C\ge \frac{z}{2X}\log(1+c''Xz).
 \qquad}\tag{EW70}
\]
第一式用 EW17，第二式在 EW25 前以 \(T_j\) 加权二元化。掩码内双失败的条件边缘积总概率至多 \(K/X^2\)，真概率至少多 \(z/X\)。因为屏蔽和选择好号只读 \(B,C_B\)，这是条件互信息的数据处理。两种上端在原律上均未证得，故本页是给定读数的必要条件。
