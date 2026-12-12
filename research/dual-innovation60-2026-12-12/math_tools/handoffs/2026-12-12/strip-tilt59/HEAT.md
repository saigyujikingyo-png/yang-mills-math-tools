# 任意终端场的连续费用

[顺序读数 (19)](ADAPTIVE.md) 给同一电缝上所有中间噪声的平均。现在把它还原为终端完整读数的上端。结果可用真实后验协方差表达。这里的热方程在电缝的**实矩阵环境空间**中，时间是高斯噪声方差。不要与 [群热核上的后验](../heat-variance59/README.md) 混用。

## 1　固定标签的逆问题

在一条缝固定 \(Y=y\)，略去 \(j,y\)。令 \(s_0=\beta^{-1}\)，
\[
  Z_s=S+B_s,\quad s\ge s_0,\qquad
  \nu_s=\mathcal L(Z_s\mid y),\qquad m_s(z)=E[D\mid Z_s=z,y].
\]
\(B\) 是标准 Brownian 运动，独立于给定的原场。向量 \(S=X+X',D=X-X'\) 在固定有限格上有界。记号 \(E_s\) 表示按 \(\nu_s\) 积分。对任一光滑向量场 \(V=V_{s_0}\)，取延拓 \(V_s\)，令
\[
 \mathcal A=\partial_s+\Delta/2,\qquad
      \mathcal C(V_\cdot)=\int_{s_0}^\infty s^2 E_s|\mathcal A V_s|^2\,ds .
\]
先取光滑、有紧时间支撑且空间导数至所用阶至多多项式增长的延拓。由给定 \(S,D\) 后的普通热方程和 Fubini，
\[
 E[D\cdot V(Z_{s_0})\mid y]=-\int_{s_0}^\infty E_s[m_s\cdot\mathcal A V_s]\,ds .
\]
对多条缝各取一场，允许依赖标签，得到
\[
 \boxed{\quad
 \left|\sum_j E[D_j\cdot V_j(Z_{j,*},Y)]\right|^2
              \le2 I(Y;\Omega)\sum_j E_y\mathcal C(V_{j,\cdot}) .
       \quad}                                                       \tag{21}
\]
这里 \(Z_{j,*}=X_j+X'_j+\xi_j/\sqrt\beta\)。只需在 (19) 以 \(s=1/(\beta t)\) 换元，按 \(ds/s^2\) 作 Cauchy。多个方向的费用按同一延拓线性组合后再取平方，交叉项完整保留。

逆问题有一个精确的算子解释。用 \(\mathcal R_s V=E[V(Z_{s_0})\mid Z_s,y]\)，其伴随为从 \(s_0\) 到 \(s\) 的普通高斯卷积。写
\[
     \mathcal Q_y=\int_{s_0}^\infty\mathcal R_s^*\mathcal R_s\,{ds\over s^2}.
\]
\(\mathcal Q_y\) 是有界非负算子且核为零。后者由 \(\mathcal R_s\) 在 \(s\downarrow s_0\) 时保范的极限得到，先做有界连续函数，再用压缩逼近。由 \(m_s=\mathcal R_s m_{s_0}\)，(19) 的逐标签左侧是
\(\tfrac12\sum_j\langle m_{s_0},\mathcal Q_y m_{s_0}\rangle\)。故 (21) 的每条费用可直接取
\[
 \|\mathcal Q_y^{-1/2}V\|^2=
    \sup_u \{2\Re\langle u,V\rangle-\langle u,\mathcal Q_y u\rangle\}
                  \ \le\ \mathcal C(V_\cdot).                        \tag{22}
\]
右端比较由同样的分部积分对任意 \(D=u(Z_{s_0})\) 成立。这个等式是对 (19) 的精确二次对偶，不声称真实最优标签能达到 (19) 的右端。

## 2　后验协方差是额外的费用

令 \(\mathscr L_s=\Delta+\nabla\log\nu_s\cdot\nabla,\ W_s=sV_s\)，其中 \(\nu_s\) 同时表示正密度。记 \(\Sigma_s(z)=\operatorname{Cov}(S\mid Z_s=z,y)\)。有恒等式
\[
\begin{split}
 \mathcal C(V_\cdot)
    ={}&s_0 E_{s_0}|V|^2+s_0^2 E_{s_0}|\nabla V|^2\\
      &+\int_{s_0}^\infty E_s|(\mathcal A-\mathscr L_s)W_s|^2\,ds\\
      &+\int_{s_0}^\infty E_s\operatorname{tr}
                   [\nabla V_s\,\Sigma_s\,(\nabla V_s)^*]\,ds .       \tag{23}
\end{split}
\]
取 Jacobian 每行为一个分量的梯度。所有项是非负平方。

为核算常数，置 \(F_s=E_s|W_s|^2,\ I_s=E_s|\nabla W_s|^2\)。因为 \(\partial_s\nu_s=\Delta\nu_s/2\)，
\[
    F_s'=2E_s W_s\cdot\mathcal A W_s+I_s,\qquad
    I_s'=2E_s\nabla W_s:\nabla\mathcal A W_s+E_s|\nabla^2W_s|^2 .
\]
故 \(s^2 E_s|\mathcal A V_s|^2=E_s|\mathcal A W_s|^2-(F_s/s)'+I_s/s\)。再把第一项与
\(E_s|(\mathcal A-\mathscr L_s)W_s|^2\) 相减并分部积分，差为
\(-I_s'+E_s|\nabla^2 W_s|^2-E_s|\mathscr L_s W_s|^2\)。最后两项的差由加权 Bochner 公式为
\[
 E_s\operatorname{tr}
      [\nabla W_s\,(\nabla^2\log\nu_s)\,(\nabla W_s)^*].
\]
对高斯混合直接求导给 \(\nabla^2\log\nu_s=-I/s+\Sigma_s/s^2\)，第一项与 \(I_s/s\) 准确抵消。积分得 (23)。

特别可用完全明确的延拓
\[
                    W_s=s_0\mathcal R_s V .                         \tag{24}
\]
分子和分母同时按热核演化，商法则给 \((\mathcal A-\mathscr L_s)W_s=0\)。截到有限 \(s\) 时保留 \(-F_s/s-I_s\) 的末端。若 \(V\) 及其一阶导数至多多项式增长，则 \(F_s\le F_{s_0}\)。给定 \(S,Z_s\) 后，\(Z_{s_0}\) 是均值
\((s_0/s)Z_s+(1-s_0/s)S\)、方差 \(s_0(1-s_0/s)I\) 的高斯。由此
\[
 \nabla \mathcal R_s V
      ={s_0\over s}\mathcal R_s\nabla V+
                  {1\over s}\operatorname{Cov}(V(Z_{s_0}),S\mid Z_s,y).
\]
固定格上 \(S\) 有界，故 \(I_s=O(s^{-2})\)。两项末端均趋零，协方差积分亦有限，(21) 所需的 \(\|V_s\|_2\to0\) 成立。有限能量情形可用闭包或直接截取具体场逐项核对。对 (24)，额外费用完全由第四项给出，**不需要逐点倒推高斯热方程**。

## 3　一次函数核查和不能删去的项

若 \(S\) 已确定，则给定该标签后 \(\Sigma_s=0\)。在标准化噪声的第 \(k\) 个 Hermite 层，\(\mathcal R_s^*\mathcal R_s\) 的本征值为 \((s_0/s)^k\)。所以 (22) 的真正费用正好是 \((k+1)s_0\) 乘该层的平方范数，和 (23) 的前两项一致。

为检验非平凡先验，取一个标量模型 \(S\sim N(0,c)\)，观察 \(V(z)=z\)，\(c>0\)。虽不满足紧群有界性，各式均可直接积分。此时 \(\mathcal Q_y\) 在该方向的本征值为
\[
          \lambda=(c+s_0)\left({1\over c s_0}
                           -{\log(1+c/s_0)\over c^2}\right) .
\]
所以每单位 \(V\) 平方范数的代价是 \(1/\lambda\)。例如 \(c=s_0=1\)，其值约为 \(1.62945\)，严格大于只取 (23) 前两项所得 \(1.5\)。用 (24) 得 \(W_s=2z/(1+s)\)，(23) 第四项在除以 \(E|V|^2\) 后为
\(2\int_1^\infty [s(1+s)^3]^{-1}ds=2\log2-5/4\)。总上端为 \(1/4+2\log2\)，约 \(1.63629\)。这同时说明 (24) 未必是最小延拓，并且不能把随机 \(S\) 的额外项直接省略。
