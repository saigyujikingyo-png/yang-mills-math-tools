# 补空间的外域估计

用 [WEIGHT](WEIGHT.md) 和 [WALL](WALL.md) 的 \(i,k,r_0,h_0,\eta,\delta,\sigma,\phi_i\)。另记 \(E=\kappa E_0,\ E_{\rm blk}=\kappa E_H,\ \Lambda=e^{-F_0}\)。原未投影电磁核 \(B_h\) 由 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 给出。保留 [第 77 轮 CURVATURE](../small-coulomb77/CURVATURE.md) 的 \(R_X,C_X,f,D_X=C_X^*C_X,W\)。下文 \(D\) 不带下标时表示两簇内部的角径，\(D_X\) 为面微分平方，两者不同。

在所有中心井外工作，用 [ROOTS (1019)](../small-flat71/ROOTS.md) 的 \(d_\epsilon(X)\)。设 \({\cal B}\) 包含全部
\(\bigcup_\epsilon\{d_\epsilon(X)\le b_0\}\)，其中 \(b_0\ge r_0/P(L)\)。其余部分任意。用 \({\cal O}\) 表 \({\cal B}\) 的补集。实际首返时可取 \(b_0=C L^A r_0\)，并取 \({\cal B}\) 恰为这些井。

## 1　外域条件与结论

在原点读三条根圈 \(H_i,H_j,H_l\)，以 \(H_i\) 的闭室坐标定义 \(\rho,D\) 如 (W4)。\(k=1\) 时，如果 \(\rho\ge h_0/4,\ D\le5\eta\)，令 \(P_+\) 表 \(H_i\) 的前 \(N-1\) 个角的谱投影，在
\(\operatorname{im}P_+\) 上取
\[
    B_j=P_+ H_j P_+|_{\operatorname{im}P_+},\qquad
    U_j=B_j(B_j^*B_j)^{-1/2},
    \qquad D_j=\max_{\mu,\nu\in\operatorname{spec} U_j}
                           |\arg(\mu\bar\nu)|  .                  \tag{O1}
\]
\(l\) 向相同。只在 \(\|R_X\|\le\delta\) 时用 (O1)，可逆性见下文。\(D_j\) 不依赖主簇中的整体圆相位。若 \(N=2\) 则它为零。

对 \(k=1\)，外域 \({\cal E}\) 是 \({\cal O}\cap\{\|R_X\|\le\delta\}\) 中满足下列任一条件的场。
* \(\rho\le h_0/2\)。
* \(D\ge2\eta\)。
* \(\rho\ge h_0/4,\ D\le5\eta\)，并且 \(D_j\) 或 \(D_l\) 至少为 \(2\eta\)。

当 \(E_H=0\) 时，不论 \(k\)，可取 \({\cal E}={\cal O}\cap\{\|R_X\|\le\delta\}\)。
两种方向的核
\[
 K_\pm(X,Y)=B_h(X,Y)e^{\pm(\phi_i(X)-\phi_i(Y))/h}
\]
均满足
\[
       \boxed{\qquad
       \|1_{\cal E}K_\pm1_{\cal E}\|
                 \le\Lambda \exp(-E-c h^{7/10}).\qquad}           \tag{O2}
\]
当 \(k=1\) 且 \(\rho\ge h_0/4\)，若是因某个 \(D,D_j,D_l\) 至少 \(2\eta\) 而使用外域，则以下行上端还多出至少 \(c\eta/P(L)\) 的亏损，特别大于 \(h^{3/5}\)。轴角本身很小时只用 (O2)。

## 2　带符号的正权检验

先只保留
\[
        \|R_X\|,\ \|R_Y\|,\ \operatorname{dist}(X,Y)\le\delta .
\]
所删核对两种方向的全场范数都至多
\(\exp(P(L)-c h^{-1/50})\)。证明与 [CURVATURE (C1)](../small-coulomb77/CURVATURE.md) 一致，因 \(\phi_i\) 全局 \(P(L)\)-Lipschitz。对保留的核记 \(K_{\pm,0}\)。在 \(\rho\ge r_0/2\)，由 (W11) 和 (C3) 的证明，
\[
 \log\frac{\int K_{\pm,0}(X,Y)W(Y)\,dY}{W(X)}
       \le \tfrac12\|\nabla\phi_i(X)\|^2
              -\tfrac12\operatorname{Tr}\omega(f(D_X))
                                    +P(L)h^{97/100}/\rho.          \tag{O3}
\]
具体地，(C3) 中仅用绝对差的那一步可保留真实符号。由 (W11)，每一行倾斜的主因子是 \(\exp(\mp\zeta\cdot\xi/h)\)，其中 \(Y=e^\xi X\)。完成振子积分后，额外 Gaussian 因子为
\(\exp(\langle\zeta,B^{-1}\zeta\rangle/2
    \pm\langle\zeta,B^{-1}(B-I)v\rangle/h)\)，这里 \(B,v\) 如 (C7) 后的同一行分解。按 (C6) 吸收带符号线性项，余项至多 \(C\|C_X\zeta\|^2/\sigma\)。所以 (W11) 带来的费用至多
\[
 P(L)\left(\frac{h^{-1/100}\delta^2}{h\sqrt\rho}+
                        \frac{h^{-2/100}\delta^2}{\sigma\rho}\right)
                  \le P(L) h^{97/100}/\rho .
\]
没有使用 \(e^t\le2\cosh t\) 放大主系数。若 \(\rho<r_0/2\)，所有平行圈及其一步扰动都在圆角径 \(<3r_0/4\) 的局部常值区，故该行可去掉全部倾斜，(O3) 中的最后误差可用 \(P(L)h^{97/100}\) 代替。

在 [LOW (H1)–(H7)](../small-coulomb77/LOW.md) 中，把允许计入的最小角降到
\[
                               v_*=h^{12/25}.
\]
该证明对角阈值只要求 \(\sigma=o(v_*^2/P(L))\)，由 \(49/50>24/25\) 成立。因此对任一轴任取有序角的子表 \(J\) 限于 \(\theta_a\ge v_*\) 均可用
\[
  \tfrac12\operatorname{Tr}\omega(f(D_X))
       \ge F_0+\sum_{a\in J}\Phi(\theta_a)
                    -P(L)\left(h^{73/100}+\sum_{a\in J}
                                          \sigma/\theta_a\right).  \tag{O4}
\]
这里 \(\Phi\) 随所选的轴取，不把不同轴的整表相加。

## 3　主轴小角及两簇不分离时

若 \(\rho<r_0/2\)，在井外至少有一条轴的根圈模角径达到 \(r_0/P(L)\)。确实 [ROOTS (1020)](../small-flat71/ROOTS.md) 把所有井的最小 \(d_\epsilon\) 上控为同轴伴随绕圈偏离单位的最大量及 \(L^3\delta\) 乘常数。平行圈的偏离量又至多比根圈多 \(P(L)\delta\)。故所求角径下端成立，且大于 \(v_*\)。只取这一条角用 (O4)，得到至少 \(r_0/P(L)\) 的损失，因 \(P(L)\sigma/v_*=P(L)h^{1/2}\) 较小。由 (O3) 的无倾斜情形即可出 (O2) 的行界。

下面设 \(\rho\ge r_0/2\)。若 \(D\ge\rho/40\)，在主轴的 (O4) 中保留所有 \(\ge v_*\) 的根，未计项的 \(\Phi_i\) 总额至多 \(P(L)v_*\)。与 (W11) 结合得行对数上端
\[
  -F_0-cD/m+
      P(L)\left(h^{2/3}+v_*+h^{73/100}+\sigma/v_*+h^{97/100}/\rho\right).
\]
括号乘 \(P(L)\) 为 \(o(D/m)\)，因 \(D\ge r_0/80\)。这同时处理了奇壁处的平滑带及非目标中间中心附近能读出主轴角度的部分。

## 4　两簇分离时

设 \(\rho\ge r_0/2,\ D<\rho/40\)。取主轴的 \(Q\) 个跨簇角，均至少 \(0.95\rho\)。由 (W12)、(O3) 与 (O4)，得
\[
  \log\frac{\int K_{\pm,0}(X,Y)W(Y)\,dY}{W(X)}
       \le -F_0-2\sum_{a\in B_+,b\in B_-}p(d_{ab})
                +P(L)\left(h^{73/100}+h^{97/100}/\rho\right).      \tag{O5}
\]
若 \(E_H=0\) 或 \(\rho\le h_0/2\)，各根中的主项恰为 \(E/Q\)，且 (W2) 的两项裕量吸收全部误差后仍留下 \(c h^{7/10}\)。这已得所需行界。

若 \(D\ge 2\eta\)，在 (O4) 再保留主轴一条达到此角径的内部根，得额外 \(c\eta/P(L)\) 亏损。该亏损大于 \(P(L) h^{2/3}\)，足以支付 (W2) 的任何 \(E_{\rm blk}\) 减免。在 \(\rho\ge h_0/4\) 且 \(D\ge\rho/40\) 的前一节情形，同样至少得到这一级亏损。

## 5　横向主簇角的额外频率

只剩 \(k=1\)，\(\rho\ge h_0/4,\ D\le5\eta,\ D_j\ge 2\eta\) 的情形，另一横轴同理。此时 \(D\ll\rho\)，孤立本征值到主簇的弦距至少 \(c h_0\)。用两轴矩形逐次交换得
\(\|H_iH_j-H_jH_i\|\le P(L)\delta\)。在 \(H_i\) 的本征基中逐元比较，得
\[
 \|(I-P_+)H_jP_+\|+\|P_+H_j(I-P_+)\|
                                  \le P(L)\delta/h_0.
\]
所以 (O1) 的压缩可逆。两块分别取极分解的酉部分，在同一正交标架得到一份分块酉 \(\widetilde H_j\)，满足
\(\|H_j-\widetilde H_j\|\le P(L)\delta/h_0\)。不必再取标量相位，因共轭作用看不见它。

沿用 [LOW (H6)](../small-coulomb77/LOW.md) 的角函数记号，对 \(U\) 酉矩阵令
\(Q_i(U)\) 是本征角 \(\alpha\) 上取 \(2-2\cos(\alpha/L_i)\) 的 Hermitian 矩阵，其中 \(|\alpha|\le\pi\)。在复化的颜色空间上取
\[
   Z_*=Q_i(\operatorname{Ad} H_i)+Q_j(\operatorname{Ad}H_j).
\]
将 \(H_j\) 换成 \(\widetilde H_j\) 只改算子范数 \(P(L)\delta/h_0=o(\eta^2/L^2)\)。替换后的矩阵保留主簇、孤块和交叉块的分解。主轴第一项在交叉块的 \(Q\) 个方向均至少 \(c h_0^2/L^2\)。横轴第二项在主簇的无迹矩阵中还有至少一方向达到 \(c\eta^2/L^2\)，因为存在角差 \(D_j\) 的本征矩阵。其余两项均非负。故 \(Z_*\) 从大数起至少 \(Q+1\) 个本征值达到 \(c\eta^2/L^2\)。

令 \(\Delta_X\) 的本征值从小到大为 \(\lambda_s\)，\(d=N^2-1\)。在 (H6) 的逐点一维差下端中同时保留 \(i,j\) 两个方向。沿同一条坐标路把顶点速度搬回原点，各自的 \(Q\) 与根处算子相差 \(P(L)\delta\)。在前 \(d-Q\) 个 \(\Delta_X\) 本征向量的张成中取根值正交于 \(Z_*\) 的前 \(d-Q-1\) 个本征方向。仍由沿路 Cauchy，若 \(\nu\) 为 \(Z_*\) 的第 \(d-Q\) 个本征值，则
\[
             \lambda_{d-Q}\ge \nu(1-P(L)\lambda_{d-Q})-P(L)\delta
                                \ge\frac{\eta^2}{P(L)}
                                     -P(L)\lambda_{d-Q}.
\]
因此 \(\lambda_{d-Q}\ge\eta^2/P(L)\)。

关键是 (O5) 在 (H7) 的长热部分只支付了最后 \(Q\) 个低谱槽
\(d-Q+1,\ldots,d\)，因为主轴的所有内部根均小于任一跨根。新的 \(\lambda_{d-Q}\) 可独立计入。用 \(T=h^{-1/2}\) 及
\(\nu_{\rm heat}(dt)\ge c t^{-3/2}dt\) 对 \(t\ge1\)，有
\[
 R_T((\lambda_{d-Q}-2\sigma)_+)
       \ge c\min(\sqrt{\lambda_{d-Q}},T^{-1/2})
       \ge \eta/P(L).                                              \tag{O6}
\]
热测度下端只须在 (H3) 前的积分中保留 \(|u|\le t^{-1/2}\)。在长热部分从 \(\max(T,2/\lambda_{d-Q})\) 起积分即得上式。这一频率尚未在主轴的短热预算或跨根长热中重复使用。因 \(h^{2/5}/P(L)\gg P(L)h^{2/3}\)，足以抵消全部减免。

综上，在 \({\cal E}\) 的每一行，两种符号对同一 \(W\) 都得到
\(-F_0-E-c h^{7/10}\) 的对数上端。\(K_{+,0}^*=K_{-,0}\)，故 Schur 检验给有向算子范数上端。加上绝对小尾即得 (O2)。
