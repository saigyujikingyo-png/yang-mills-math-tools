# 矩形盒逐支的真空扣除与方向差

取 [ORDER (1193)](ORDER.md) 中 \(\rho_n\ne0\)，写 \(r=n-1\)。保留 [BLOCK (1203)](BLOCK.md) 的有序差记号。先读整簇矩阵，再给形状一致的判据。与 [同轮 RECTANGLE (R3)–(R6)](../small-coulomb75/RECTANGLE.md) 交叉的步骤在此独立列出。

## 1　逐对压缩

定义
\[
 c=1-\frac1V\sum_{p\ne0}\ell g,\qquad
 m_i=\frac1V\sum_{p\ne0}\ell_i g,\qquad
 \delta_i=c-m_i,\qquad m_{\min}=\min L_i .
\]
于是 \(e_i=c+m_i,\ u_k=m_i+m_j\)，这里 \(i,j,k\) 互异。并且
\[
     0<m_i<c,\qquad \sum_i\delta_i=4c-1>0,\qquad
     L_i<L_j\Longrightarrow m_i<m_j .
                                                                    \tag{1204}
\]
事实上加一条连续均匀的时间动量，以 \(D=\ell_0+\ell\) 记四维符号。各 \(m_i=\mathbb E(\ell_i/D)\)，\(c=\mathbb E(\ell_0/D)\)。用 \(D^{-1}\) 的 Laplace 表示，每个读数成为
\(\int_0^\infty(\prod_\nu h_{L_\nu})(-h_{L_i}'/h_{L_i})\,dt\)，时间取无限周期的一维热核。由 [AXIS (E36)](../small-coulomb73/AXIS.md)，括号中负对数导数随有限周期严格增大。先与更大的一个有限周期比较，再令周期趋向无穷，Riemann 和收敛给 (1204)。

对每个无序对记
\[
 \begin{split}
 d_{ij}&=e_i^r+e_j^r-u_k^r,\qquad
 \bar d=\tfrac13\sum_{i<j}d_{ij},\\
 \lambda_i&=\tfrac12(d_{ij}+d_{ik}-d_{jk}),\\
 B_E&=\sum_{i<j}d_{ij}[Q_{ij}]_E=\sum_i\lambda_i[K_i]_E,\qquad
 [\mathcal A_b]_E=-h b^{-r}\rho_n B_E.
 \end{split}                                                       \tag{1205}
\]
理由是 [PAIR (1159)](../small-shape74/PAIR.md) 中逐轴伸缩给
\([K_i]_E=\sum_{j\ne i}[Q_{ij}]_E\)，从而
\(\sum_{i<j}[Q_{ij}]_E= E I_E/3\)。全部等式都允许简并。

由 (1204)，\(u_k<\min(e_i,e_j)\)，所以
\[
    d_{ij}>\max(e_i,e_j)^r>2^{-r},\qquad
    2\lambda_i=2e_i^r-u_j^r-u_k^r+u_i^r>0 .
                                                                    \tag{1206}
\]
这里 \(\max(e_i,e_j)\ge c+(m_i+m_j)/2=(1+c-m_k)/2>1/2\)。置
\(d_-=\min d_{ij},\ d_+=\max d_{ij}\)，则
\[
 \tfrac{d_- E}3 I_E\preceq B_E\preceq\tfrac{d_+ E}3 I_E,\qquad
       \operatorname{tr}_E B_E=\tfrac{\bar d E}3 .
                                                                    \tag{1207}
\]
小写 \(\operatorname{tr}_E\) 为归一迹。后一式因慢 \(H\) 有三轴置换对称，真空简单时即给 \(B_{E_0}=\bar d E_0/3\)。

对每条升序隙令
\(Z_{E,j}=-(G_{1,E,j}-G_{0,E,j})/(h b^{-r}\rho_n)\)。
(1203) 和极小极大原理给
\[
 \begin{split}
 \frac{d_- E-\bar d E_0}{3}-o(1)
    &\le Z_{E,j}\le \frac{d_+ E-\bar d E_0}{3}+o(1),\\
 \frac1{\operatorname{rank}P_E}\sum_j Z_{E,j}
    &=\frac{\bar d(E-E_0)}3+o(1).
 \end{split}                                                       \tag{1208}
\]
此处 \(o(1)\) 可取 \(\operatorname{poly}_{E,n}(L) h\)。对于 \(E>E_0\)，均值一律严格正，且在 \(d_- E>\bar d E_0\) 有一致余量时每条均严格正。对于两簇 \(E>F\)，两均值作差仍严格正，任意两条的相应下端可用 \((d_- E-d_+ F)/3\)。未减真空、仅去公共 \(C_b\) 时每一条主移位都有同一严格符号。若慢簇为旋转标量表示的直和，三份 \([Q_{ij}]_E\) 在压缩后相等，也可直接用均值式读每一条。

## 2　方向差比公共形状修正多消一阶

对 \(r=1\)，全部 \(d_{ij}=2c\)。对 \(r\ge2\)，令 \(x=2c\)，由两次微积分基本定理，
\[
 \boxed{\quad d_{ij}=x^r-r(r-1)\delta_i\delta_j
     \int_0^1\int_0^1 (x-t\delta_i-s\delta_j)^{r-2}\,dt\,ds .\quad}
                                                                    \tag{1209}
\]
特别地 \(L_i<L_j\) 时 \(d_{ik}<d_{jk}\) 对每个 \(r\ge2\) 成立，因为被减去的是严格随矩形边长 \(\delta_i,\delta_j\) 增大的正核积分，实际积分域为 \([0,\delta_i]\times[0,\delta_j]\)。并且
\[
   0\le 1-\frac{d_{ij}}{(2c)^r}
       \le r(r-1)\frac{(4c-1)^2}{16c^2}
       = O\big(r(r-1)m_{\min}^{-8}\big).
                                                                    \tag{1210}
\]
最后一步用 [WINDING](../small-shape74/WINDING.md) 的 \(c-1/4=O(m_{\min}^{-4})\)，不要求长宽比有界。有限盒中 \(r=2\) 时损失恰为 \(2\delta_i\delta_j\)。结合 (1207)，同时得到
\[
 Z_{E,j}=(2c)^r
    \left(\frac{E-E_0}3+O_E(r(r-1)m_{\min}^{-8})\right)
                               +O_{E,n}(\operatorname{poly}(L)h).
                                                                    \tag{1211}
\]
故任一固定 \(n\) 和任一给定的 \(E>E_0\)，只要最短边充分大，逐条都严格同号。对所有正慢簇同时判断矩阵时，可用 \(E_1>E_0\) 和
\(r(r-1)(4c-1)^2/(16c^2)<1-E_0/E_1\) 这一条充分条件。此处矩阵序可对任意簇使用，原格余项仍逐个固定簇。立方盒或 \(r=1\) 在任意尺寸已经是严格标量。对固定盒形的四次动作差，本式也独立复核 [PAIR (1160)](../small-shape74/PAIR.md) 的表示部分。

## 3　独立于形状与阶数的有限例外

[HIGH (1212)–(1216)](HIGH.md) 给一般紧简单群的显式下端 \(q_*(E)\to\infty\)，使得
\[
        Z_{E,j}\ \ge\
        \left(q_*(E)-\frac{2E_0}{9}\right)
                          \sum_i\lambda_i-o(1).
\]
这是因为 \([K_i]_{E_0}=2E_0/9\)，且所有 \(\lambda_i>0\)。由
\(\sum_i\lambda_i=\tfrac32\bar d>\tfrac32\,2^{-r}\)，对每个满足 \(q_*(E)>2E_0/9\) 的固定能级皆有严格余量，与盒形无关。因此只剩一个独立于 \(n,L_i\) 的有限低簇名单，见 [HIGH](HIGH.md) 的矩阵判据。对 \(\mathfrak{su}(2)\) 该名单已由 [DIRECTION (D1)–(D2)](../small-coulomb75/DIRECTION.md) 的专门证书完全覆盖。

本页没有将一般简单群所有有限低簇的矩阵正性作为已证输入。调和插入不满足这里的二次伸缩化简，也没有据此给它们定号。
