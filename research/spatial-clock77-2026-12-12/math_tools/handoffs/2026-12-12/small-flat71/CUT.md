# 一个井的压缩与每个中心角色的完整谱窗

采用 [AGMON (1037)](AGMON.md) 和 [CENTRE](CENTRE.md) 的记号。给定很小的固定 \(d_0>0\)，若有多个中心，取 \(4d_0\) 小于最小非平凡中心弦长。给定 \(0<\rho<d_0\)，取可测规范不变域 \(\Omega_z\) 满足
\[
    \{d_z<\rho\}\subset\Omega_z\subset\{d_z<d_0\},\qquad
                         \Omega_z=z\cdot\Omega_1,\quad z\in\mathcal Z .
\]
不要求域的边界正则。令 \(J_z=1_{\Omega_z}\)，\(Q=\sum_z J_z\)。单井算子是物理压缩 \(J_1 T_\beta J_1\)。这里压缩只限制一步的两个端点，未在步内另加吸收或归一。记其特征值为 \(\mu_j,\ j\ge1\)，从大到小含重数，不足时补零。设 \(\lambda_{\chi,j}\) 是完整物理转移在角色 \(\chi\) 中的同序列，\(\lambda_j^{\rm all}\) 是完整物理序列。取
\[
     \beta\ge C L^{12}\rho^{-3},\qquad
       h=\lambda_{\rm osc}(1-c_0\rho/L),\qquad
       \sigma=\sqrt\beta\,\rho^{3/2}/(L^{3/2}\sqrt V) .
\]
有统一小常数 \(c_0>0\) 和 \(c>0\) 使
\[
 \begin{split}
   -C\lambda_0 e^{-c\beta/L^2}
     &\le\lambda_{\chi,j}-\mu_j\qquad\text{对全部 }j,\chi,\\
   \lambda_{\chi,j}-\mu_j
     &\le C\lambda_0 e^{-c\sigma}
                          \quad\text{若 }\lambda_{\chi,j}\ge h .
 \end{split}                                                        \tag{1046}
\]
两行把 \(\lambda_{\chi,j}\) 换为 \(\lambda_j^{\rm all}\)、\(\mu_j\) 换为 \(\mu_{\lceil j/|\mathcal Z|\rceil}\) 也成立。若 \(\mu_j\ge h+C\lambda_0 e^{-c\beta/L^2}\)，适当选第一行的常数即可对全部角色用第二行。在 [AGMON (1040)](AGMON.md) 的增长区域，第二行右端可取 \(C\lambda_{\rm osc}e^{-c'\beta^{29/400}}\)。

## 1　完整谱投影的井外范数

令 \(\Pi=\mathbf1_{[h,\infty)}(T_\beta)\)。由 (1037) 取 \(E=c_0\rho/(L^4r)\)，\(r=\beta^{-1/3}\)。先取 \(c_0\) 使 \(C_*c_0<1/4\)，再增大假设中的 \(C\) 使 \(C_* L^4 r<\rho/4\)。于是 \(z_*<\rho/2\)，有
\[
                    \|(I-Q)\Pi\|^2\le 2 e^{-c\sigma}.               \tag{1047}
\]
该估计适用于任意线性组合，证明用的是压缩权的最大本征向量。又 \(\sigma\ge\sqrt C L^{9/2}/\sqrt V\)，故可确保上端小于 \(1/4\)。这个论证没有在谱窗内挑选唯一基底，也不需要先知道其秩。

## 2　角色分解与极小极大

令 \(T_{\rm diag}=\sum_z J_z T_\beta J_z\)。不同井空间的测地分离由弦长至少 \(c/L\) 保证。按 [CENTRE §1](CENTRE.md) 的半参数比较，\(J_z\) 与 \(P\) 对易，所以
\[
            \|Q T_\beta Q-T_{\rm diag}\|
                        \le C\lambda_0 e^{-c\beta/L^2}.             \tag{1048}
\]
单井物理空间到 \(Q\) 内 \(\chi\) 空间的等距满射为
\[
             u\longmapsto |\mathcal Z|^{-1/2}
                         \sum_z\overline{\chi(z)}{\cal U}_z u.
\]
因井互不相交，限制回 \(\Omega_1\) 即可求逆。该映射交织单井压缩与 \(T_{\rm diag}\) 的角色限制。由 (1048) 及压缩的极小极大原理得 (1046) 第一行。全谱中 \(T_{\rm diag}\) 的每项重复 \(|\mathcal Z|\) 次。

若 \(\lambda_{\chi,j}\ge h\)，在对应的前 \(j\) 维本征空间内取任意单位向量 \(f\)，\(R=I-Q,\ \epsilon=\|R\Pi\|\)。则 \(\|Rf\|\le\epsilon\)，且 \(\|RT_\beta f\|\le\epsilon\lambda_0\)。所以
\[
  \langle Qf,T_\beta Qf\rangle
    \ge \langle f,T_\beta f\rangle
                         -2|\langle Rf,RT_\beta f\rangle|
    \ge \lambda_{\chi,j}-2\epsilon^2\lambda_0 .
\]
这里保留了尾范数的平方。\(Q\) 不降维且保持角色，\(\|Qf\|\le1\)。用 (1047)、(1048) 及极小极大即得第二行。全物理谱证明相同。这个结论把精确低谱计算约化到一个井内，井内磁作用、高频及商密度均需继续按原场分析。
