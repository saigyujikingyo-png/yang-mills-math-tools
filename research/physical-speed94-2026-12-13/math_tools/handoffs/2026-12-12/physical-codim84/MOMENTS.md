# 原方体逐物理体积的信息尾

本页只用 [C5](THEOREM.md) 和[第 83 轮热谱比较 (3)](../physical-cone83/ENTROPY.md)。不借用短圆延拓。固定一对空弧均至少 \(\delta>0\)、带宽至多 \(w_0\) 的带，记原场读数为 \(A,B\)。在联合律下令
\[
       i(A:B)=\log\frac{dP_{AB}}{dP_A dP_B},\qquad
       T_\lambda(A:B)=E(i(A:B)-\lambda)_+ .
\]
常数允许依赖 \(\delta,w_0\)。对充分大 \(u\)，一致于 \(R,N\)，有
\[
          R^{-3} T_{uR^3}(A:B)\le C e^{-c(\log u)^2}.             \tag{F1}
\]
这里考虑物理宽度有界的通常情形。

按[前轮的上尾积分](../physical-cone83/TAIL.md)，对 \(j\to j-1\) 的细读数 \(A_j,B_j\) 和两侧扩大后的粗读数 \(A_{j-1},B_{j-1}\)，有
\[
 T_\lambda(A_j:B_j)\le T_\lambda(A_{j-1}:B_{j-1})
                         +C R^3 e^{-c b_j^2}.
\]
确实，先把每端加上相应粗读数，凸性给上端。联合信息密度扣掉粗信息密度余下两项对数密度比，平均值分别是 (C5) 及换端的条件信息。若均值为 \(D\)，正部均值至多 \(D+\sqrt{D/2}\)，仍可由上式余项支付。阈值无需改动。

取满足 \(d_m\le u^{1/6}\) 的最大层，\(u\) 足够大使 \(m\ge m_0\)。按原时钟，\(b_m\asymp\log u\)。若 \(N\ge m\)，在 \(m\) 层停止。扩大后带宽仍有界，按 (P8) 有
\[
  i(A_m:B_m)\le C b_m R^3 d_m^4
               \le C R^3 u^{2/3}\log u\le uR^3 .
\]
若 \(N<m\) 用同一界直接控制顶层。余项沿 \(j>m\) 求和即得 (F1)。

取 \(A=Z_0,\ B=Z_{R/4}\)，用 (F1) 的一半阈值上控信息尾概率，再用热谱比较式 (3) 的 \(q=4\) 情形。对原圆热算子 \(\rho_R\) 的非零谱权 \(\lambda_\alpha\) 按本身取样，有
\[
 \Pr_{\lambda}(-\log\lambda_\alpha>uR^3)\le C e^{-c(\log u)^2},
 \qquad
 \operatorname{Tr}\rho_R(-\log\rho_R)^k\le C_k R^{3k}
                       \qquad(k\ge1).                             \tag{F2}
\]
同一转移的累积量恒等式亦给
\(|R^k S^{(k)}(R)|\le C_k R^{3k}\)（整数 \(k\ge1\)）。
(F1) 直接控制经典两带信息密度。(F2) 作为原方体的独立核查，强度弱于另用[同轮短圆热谱](../physical-axis84/README.md)所给的幂和上端。
