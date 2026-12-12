# 从全协变频率恢复各个有角度的最低频率

承接 [CURVATURE](CURVATURE.md) 中的 \(R_X,C_X,D=C_X^*C_X,f,\delta,\sigma,r_0\)。假设 \(\|R_X\|\le\delta\)。固定轴 \(i\)，\(m=L_i\)。取通过原点的轴向整圈 \(H=H_{i,0}(X)\)。记 \(\theta_1\le\cdots\le\theta_d\in[0,\pi]\) 为 \(\operatorname{Ad}H\) 的全部复本征角的绝对值，带重数，取最小绝对值代表。\(d=\dim G\) 固定。用 [AXIS (1)](../spatial-flux76/AXIS.md) 的单个色角势 \(\Phi_i\)。对任何
\(J\subset\{j:\theta_j\ge r_0/2\}\)，都有
\[
 \boxed{\quad
 \tfrac12\operatorname{Tr}\omega(f(D))
   \ge F_0+\sum_{j\in J}\Phi_i(\theta_j)
          -P(L)\left(h^{73/100}+\sum_{j\in J}\frac{\sigma}{\theta_j}\right).
 \quad}                                                           \tag{H1}
\]
不要求其余角也有下端。这里及后文 \(F_0=d\operatorname{Tr}\omega(\Delta_{\rm sc})\)，\(\Delta_{\rm sc}\) 是普通空间格标量 Laplace。角为零的额外慢量没有收取正的零点能。

## 1　离散 Hodge 比较中的谱计数

令 \(A\) 为顶点规速度映到边的微分，\(\Delta=A^*A\) 是原协变顶点 Laplace。\(C_XA\) 是每张面在规变下的一次共轭导数，故
\[
  \|C_X A\|_{\rm op}\le C\delta,\qquad
  D+AA^*\simeq\Delta^{\oplus3}+O_{\rm op}(C\delta).
\]
第二式的 \(\simeq\) 只表示换一次边的正交标架，见 [第 71 轮 SPECTRAL (1011)](../small-flat71/SPECTRAL.md)。由于实环境面弦的微分与左平凡化微分等距，仍是同一 \(C_X^* C_X\)。

考察列算子 \(B=(C_X,A^*)^{\mathsf t}\)。\(B^*B\) 和 \(BB^*\) 的非零本征值相同。后者与 \(C_X C_X^*\oplus\Delta\) 的算子范数差为 \(O(\delta)\)，前者与 \(\Delta^{\oplus3}\) 的差如上。各谱表用零补齐，极小极大原理逐位比较，得到
\[
 \operatorname{spec}(D)\sqcup\operatorname{spec}(\Delta)
 \quad\text{与}\quad
 \operatorname{spec}(\Delta)^{\sqcup3}\sqcup\{0\}^{dV}
\]
的非降排序后各位差至多 \(C\delta\)。若环境面维数大于边维数，两表共同的多余零值已消去。

两表删除共同的一份 \(\operatorname{spec}(\Delta)\) 后，排序表逐位绝对差的和不变。因为该和等于两张表在每个实阈值以上的计数之差的绝对值积分，删除共同项不改变计数差。故每一位差仍至多 \(P(L)\delta\)。利用 \(f(t)\ge(t-\sigma)_+\)，且 \(P(L)\delta=o(\sigma)\)，得
\[
        \tfrac12\operatorname{Tr}\omega(f(D))
                  \ge\operatorname{Tr}\omega((\Delta-2\sigma I)_+) . \tag{H2}
\]
此处正部只用于已经排序的**标量**本征值。保留完整的第二份协变谱尤其重要。若在本征值约为 \(\sigma\) 时单独扣一份未移位谱，可能虚损 \(O(\sqrt{\sigma})\)。

## 2　短热积分和高频

写 \(\omega=\omega_T+R_T\)，其中
\[
 \omega_T(v)=\int_0^T (1-e^{-tv})\,\nu(dt),\quad
 \nu(dt)=\int_{-\pi}^{\pi} e^{-t(2-2\cos u)}\frac{du}{2\pi}\frac{dt}{t},
 \quad T=h^{-1/2}.
\]
\(R_T\) 为余下的正积分，记 \(c_T=\int_T^\infty\nu(dt)\)。由
\(\nu(dt)\le C\min(1,t^{-1/2})\,dt/t\)，有
\[
 \begin{split}
 &\|\omega_T'\|_\infty\le C\sqrt T,\qquad
    0\le c_T-R_T(v)\le C T^{-1/2}e^{-Tv},\\
 &0\le R_T'(v)\le C v^{-1/2}e^{-Tv/2}\quad(v>0).
 \end{split}                                                       \tag{H3}
\]
对 \(\omega_T\)，移位 \(2\sigma\) 损失至多 \(P(L)\sigma\sqrt T=P(L) h^{73/100}\)。[AXIS (2)](../spatial-flux76/AXIS.md) 的单轴热迹比较在每个 \(t>0\) 成立。记 \(\Phi_{i,T}\) 为把 \(\omega\) 换成 \(\omega_T\) 后的同一色角势，则
\[
 \operatorname{Tr}\omega_T(\Delta)-d\operatorname{Tr}\omega_T(\Delta_{\rm sc})
         \ge \sum_{j=1}^d\Phi_{i,T}(\theta_j)-P(L)\delta.
                                                                    \tag{H4}
\]
具体先得到同轴各圈的平均。各圈经共轭后与基准圈相差至多 \(P(L)\delta\)，由逐步交换原面可见。正规矩阵的本征值可按平方距离匹配，故绝对角也可按此界匹配。直接证明是两套酉本征基的重叠模平方为双随机表，所加权的本征值弦差平方和为 Hilbert–Schmidt 距离平方，分解成置换后至少一个置换不超过它。又 \(\Phi_{i,T}\) 的 Lipschitz 常数至多 \(P(L)\)，因为 \(0\le\omega_T'\le\omega'\) 且 \(\omega(\ell(p))\) 在动量上有统一 Lipschitz 界。最后 \(\Phi_{i,T}\ge0\)，因扭转标量热核的闭路回返迹至多是普通迹。故 (H4) 可只保留 \(j\in J\)。

记 \(\lambda_1\le\cdots\le\lambda_{dV}\) 为 \(\Delta\) 的本征值。由 [SPECTRAL (1014)](../small-flat71/SPECTRAL.md)，\(\lambda_{d+1}\ge c/L^2\)。因此 (H2) 右侧长热部分的 \(j>d\) 项之和至少为
\[
      d(V-1)c_T-P(L)e^{-cT/L^2}
            \ge d\operatorname{Tr}R_T(\Delta_{\rm sc})-P(L)e^{-cT/L^2}.
\]
与此相似，对单角置 \(\mu(\theta)=2-2\cos(\theta/m)\)。除普通空间动量零项以外，扭转后所有标量本征值仍至少为 \(c/L^2\)，包括 \(\theta=\pi\) 时的并列。因此
\[
 \Phi_i(\theta)=\Phi_{i,T}(\theta)+R_T(\mu(\theta))
                                      +O(P(L)e^{-cT/L^2}).          \tag{H5}
\]
所以还需逐个恢复 \(J\) 中的低频 \(R_T(\mu(\theta_j))\)。

## 3　原场最低 \(d\) 个频率的逐个下端

对每个 \(1\le j\le d\)，写 \(\mu_j=\mu(\theta_j)\)。则
\[
                  \lambda_j\ge \mu_j(1-P(L)\lambda_j)-P(L)\delta .  \tag{H6}
\]
证明。对 \(O\) 为酉矩阵，定义 \(Q(O)\) 在角为 \(\alpha\in[-\pi,\pi]\) 的本征空间取 \(\mu(|\alpha|)\)。其在 \(O\) 上的 Hilbert–Schmidt Lipschitz 常数一致有界，因为单位圆上这个标量函数有统一 Lipschitz 常数，可直接用上节两本征基的重叠公式逐项比较。沿一条轴先作规变把所有搬运合并到缝。每个特征角的一维扭转差平方下端为 \(\mu\)，沿轴再平行搬回得原表上的二次型界
\[
 \langle f,\Delta f\rangle
  \ge\sum_x\langle f(x),Q(\operatorname{Ad}H_i(x))f(x)\rangle.
\]
这里 \(H_i(x)\) 是从 \(x\) 起绕轴一圈的原群积。对每个顶点用一条长度至多 \(3L\) 的坐标路把 \(f(x)\) 搬回根，记其值为 \(u_x\)。相同路搬回的 \(Q\) 与 \(Q(\operatorname{Ad}H)\) 的算子范数差至多 \(P(L)\delta\)。

在前 \(j\) 个复化正交本征向量的张成中，选取单位向量 \(f\) 使根值 \(u_0\) 正交于 \(Q(\operatorname{Ad}H)\) 的前 \(j-1\) 根本征向量，允许任意并列次序。这只要求 \(j-1\) 个线性条件，即便 \(u_0=0\) 也无妨。令 \(\Pi\) 是这 \(j-1\) 维上的投影。逐条路 Cauchy 给
\[
       \sum_x\|\Pi u_x\|^2\le \sum_x\|u_x-u_0\|^2
               \le P(L)\langle f,\Delta f\rangle\le P(L)\lambda_j .
\]
在补空间 \(Q(\operatorname{Ad}H)\succeq \mu_j I\)，且
\(\sum_x\|u_x\|^2=1\)。代回即得 (H6)。整个证明未按小本征值之差取逆。

当 \(j\in J\) 时，\(\mu_j\ge c r_0^2/L^2\)，故
\(\lambda_j-2\sigma\ge\mu_j/P(L)>0\)。
若 \(\lambda_j-2\sigma<\mu_j\)，则由 (H6) 差额至多 \(P(L)(\mu_j^2+\sigma)\)。用 (H3) 积分，
\[
 \begin{split}
 R_T((\lambda_j-2\sigma)_+)
 &\ge R_T(\mu_j)-
    P(L)(\mu_j^{3/2}+\sigma/\sqrt{\mu_j})e^{-T\mu_j/P(L)}\\
 &\ge R_T(\mu_j)-P(L)(T^{-3/2}+\sigma/\theta_j).
 \end{split}                                                       \tag{H7}
\]
若无差额，该下端直接成立。余下 \(j\le d\) 的长热项可全部舍去。因 \(T^{-3/2}=h^{3/4}\)，由 (H2)–(H7) 即得 (H1)。
