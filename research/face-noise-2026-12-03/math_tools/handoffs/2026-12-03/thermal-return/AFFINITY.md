# 与第 265 阶段相接的三圆亲和度

令 t、N 为同一空间上的两个偶格步，\(t<N,\ b=(N-t)/2\)。沿用[四词证明](GRAM.md)中 r、A、\(\nu\)、\({\cal F},{\cal K}\)。取真空外能差的固定紧带 \(0<\epsilon<E\)。定义
\[
 H=\frac{Z_{(N+t)/2}}{\sqrt{Z_N Z_t}},\qquad D=1-H^2 .
\]
H 等于两种概率律 \(K_{N/2}(x,y)^2/Z_N,\ K_{t/2}(x,y)^2/Z_t\) 的 Hellinger 亲和度。这里 \(K_j\) 是原 Wilson 时间转移的正核，两张端片每次都相对。共用裸耦合和同一空间，故两端磁权和 Haar 参考完全一致。另有 \(H=\sum_i\sqrt{\gamma_N(i)\gamma_t(i)}\)。H 是开平方后求和的约定。它和[三圆曲率](CHORD.md) X 在短圆、长圆的取法不同。

**有限格公式。** 对任何粗动量标签组 \(\mathcal A\)，记 \(w=\gamma_N(\mathcal A^c)\)。则
\[
 \boxed{\displaystyle
 \nu\{\epsilon\le\omega\le E\}\le
 \sqrt{{\cal F}w}+
 \frac{\sqrt D}{1-e^{-ab\epsilon}}\!
 \left[\sqrt{\cal F}+e^{at E/2}\sqrt{|\mathcal A|{\cal K}}\right].}   \tag{18}
\]
取 \(u_i=\sqrt{\gamma_t(i)/\gamma_N(i)}\)，\(\phi_i=1-Hu_i\)。有 \(\sum_i\gamma_N(i)|\phi_i|^2=D\)，且
\(\phi_i-e^{-ab\omega}\phi_j=1-e^{-ab\omega}\)。对所留热端，每项用三角不等式。第一项按外端行作 Cauchy–Schwarz，得 \(\sqrt{{\cal F}D}\)。第二项用
\[
 \nu(i,j)e^{-ab\omega}=
 \sqrt{\gamma_N(j)}\, e^{at\omega/2}
      \lambda_i^{N/2-2r}|A_{ji}|^2/\sqrt{Z_N}.
\]
先在带内上控指数，再放开非负求和。对每个 j，右侧最后的矩阵权在所留 i 上的和正好是 \((\sum_{c\in\mathcal A}R_c)_{jj}\)。这是因为能量基同时对角化平移，平移平均不改变模平方。对 j 用 Cauchy–Schwarz，矩阵对角的平方和至多为 Hilbert–Schmidt 范数平方，后者至多为 \(|\mathcal A|\mathcal K\)。被删热端用 (6)。只在最后一步按字符数计费，未按能级计费。

**联合指数。** 令 \(Q=P/s,\ at\sim C\log Q,\ \delta=1-Z_N(se_1)/Z_N\)。若
\[
          D=o(1),\qquad D(Q^{-2}+\delta)^{3/2}
                                    \le Q^{-\eta+o(1)},\quad\eta>0,     \tag{19}
\]
则指定相的局域谱隙至少为 \(\eta/C\)。按[单移位](SHIFT.md)的标签截断，w 趋零，\(|\mathcal A|\mathcal K=O((Q^{-2}+\delta)^{3/2}\log^3 Q)\)。故 (18) 在 \(E<\eta/C\) 趋零。固定原分离两侧另取两个分离读数，给 \(\nu\) 一致指数尾界，双边 Laplace 变换在零附近唯一确定弱极限。支撑相与稠密性如 (3)。若 D 仅趋零而没有幂速率，\(\delta=O(Q^{-2})\) 也已给 \(3/C\)。若 \(D\le Q^{-b+o(1)}, b>0\)，\(\delta\le Q^{-\alpha+o(1)}\)，则得到
\((b+\min(3,3\alpha/2))/C\)。直接用 (18) 时，若 D 不趋零，不能只保留第二项的幂。式 (14) 则在 D 可能不趋零时仍能独立工作。

**与第五圆的关系。** [发散线式 (2)](../corner-team/seed3-explore.md)用同一 N、t，\(d=(N-t)/4\) 为整数格步，根比上限 \(\rho=4/3\)，残差平方记 \(D_2\)。以该稿的 \(\Phi\) 代替 \(\phi\)，用其逐点不等式并沿用以上对角压缩，有
\[
 \nu\{\epsilon\le\omega\le E\}\le
 \sqrt{{\cal F}w}
 +\frac{2\sqrt{D_2}}{(1-\rho e^{-ad\epsilon})^2}
   \left[\sqrt{\cal F}+\rho^2 e^{at E/2}\sqrt{|\mathcal A|\mathcal K}\right].
\]
须 \(\rho e^{-ad\epsilon}<1\)。因此 (19) 也适用于 \(D_2\)。还可取原 OPE 可见的固定谱带，先选充分小的正物理步长，再取扩盒与细化的原顺序。固定原格下不对正能差带假定负能跃迁已消失。

**实测安排。** 这是空间亲和度方法的另一种几何。第 265 阶段原双副本交换的是同长圆的配对，本页比较两种时长的相对端片。不能代入旧前缀数字。可在两端分布的公平混合上记 \(p,q\) 为相对同一参考的密度，\(g=(p-q)/(p+q)\)，\(A=E_{\rm mix}g^2\)。则
\(H=E_{\rm mix}\sqrt{1-g^2}\)，\(A\le D\le 2A-A^2\)。
按空间块逐次揭示两张端片，\(g_j=E[g\mid\mathcal F_j]\)，初始为空，末端揭示全体。有
\[
       A=\sum_j E(g_j-g_{j-1})^2 .
\]
若有各项可靠上端，可用总和支付 (19)。固定有限预测器的拟合方差一般只给下端。需上控剩余未揭示信息或用确切的配分行
\[
 1-D= Z_{(N+t)/2}^2/(Z_NZ_t).
\]
同一预算里还需记录原长圆一次固定物理平移的亏量。未证明真实长短端片的 A 趋零，也没有把普通裸剪切的局域方差当作 A。
