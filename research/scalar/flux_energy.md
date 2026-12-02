# 缺面产生的一个激发，在两组磁面背景上的能量矩阵元

在阶段三十三的偶周期盒和双组曲面 \(S\) 中取一个缺面 \(q\)，其四边在 \(S\) 上形成简单非分离圈。令 \(B=P_q=\operatorname{Tr}U_q/2\)，\(\Psi=\prod_{p\in S}h(U_p)\) 为双组试探态。\(\Psi\) 与 \(B\Psi\) 属于不同的中心通量字符，因此正交。以下用**真实双组哈密顿量** \(H_S\) 分别计算这两个态的 Rayleigh 商 \(E_\Psi,E_q\)，它们的参照能量都是同一试探态的期望。[双组波函数及其能量](surface_energy.md) · [缺面中心通量的分类](surface_classes.md)

设 \(V=L^3,\ F=3V/2,\ w=h^2,\ a_d=d^{-1}\int w\chi_d,\ t_d=d^{-V/2}a_d^F\)，令
\[
 Z=\sum_{d\ge1}t_d,\qquad M_1=Z^{-1}\sum_{d\ge1}(d^2-1)t_d .
\]
则有
\[
 \boxed{\quad \tau(E_q-E_\Psi)
 =6-\frac{4(Z-1)+(3V/4)M_1}{2Z-1}.\quad}
\]
对任意强面耦合都以相同的误差界趋于 6。在 \(L=4\) 的盒中，用下文的体积余项已得到 \(5.99999995<\tau(E_q-E_\Psi)\le6\)。无磁耦合处为自由电 Hamiltonian 四条边的基本表示能量。有限强面耦合下，该差的物理意义是打开一个额外中心通量方向的试探能量代价；这里没有识别双组模型的确切基态。[单个动态基本环的电能](../columns/hamiltonian.md)

切开非分离圈后，holonomy 的分布对 Haar 的密度是 \(Z^{-1}\sum_dt_d|\chi_d|^2\)。取 \(b_d=\int P^2|\chi_d|^2\)。由 \(4P^2=1+\chi_3\) 与 \(SU(2)\) 融合，\(b_1=1/4\)，其余 \(b_d=1/2\)，标签在此为表示维数。因此 \(D=\langle B^2\rangle_\Psi=(2-Z^{-1})/4\)，\(J=Z^{-1}\sum_d(d^2-1)t_d b_d=M_1/2\)。[闭曲面角色公式及其来源](plaquette_surface.md)

对相邻入选面 \(p,r\) 的公共边 \(e\)，写 \(X_e=\nabla_e\log h(U_p)\cdot\nabla_e\log h(U_r)\)。在 Haar 积分下，以
\(2\nabla w_p\cdot\nabla w_r=\Delta_e(w_pw_r)-(\Delta_e w_p)w_r-w_p\Delta_e w_r\)
移去导数。第一项把 Laplacian 移至 \(B^2\)，当 \(e\) 是 \(q\) 的边时 \(\Delta_e B^2=2-8B^2\)，在其他边为零。后两项在曲面求和内各将单面角色乘上 \(-(d^2-1)\)。于是
\[
 \langle B^2 X_e\rangle_\Psi
   ={\bf1}_{e\in\partial q}\frac{2-8D}{8}+\frac{J}{4},
 \qquad \langle X_e\rangle_\Psi=M_1/4 .
\]

乘积律给 \((H_S-Fe_\square)\Psi=-\tau^{-1}\Psi\sum_e X_e\)。对 \(B\Psi\) 作一次电能分部积分，可将 Rayleigh 商之差写成
\[
 \tau(E_q-E_\Psi)
 =\frac{1}{2D}\sum_e\langle|\nabla_e B|^2\rangle_\Psi
    -\sum_e\left(\frac{\langle B^2X_e\rangle_\Psi}{D}
                   -\langle X_e\rangle_\Psi\right).
\]
四条边各有 \(|\nabla_eB|^2=1-B^2\)。求和得到
\(1/D+2-(3V/4)M_1(1/(2D)-1)\)，代入 \(D\) 即为结论。写 \(p=V/2\)，由于 \(F\) 偶且 \(|a_d|\le1\)，可用 \(Z-1\le2^{-p}(1+2/(p-1))\) 与 \(M_1\le2^{-(p-2)}(1+2/(p-3))\) 给严格余项。[整数和有理数检验](../test_physical.py)

将两个态归一化，记 \(\widehat\Psi=\Psi/\|\Psi\|\)、\(\Phi_q=B\widehat\Psi/\sqrt D\)。若 \(q\) 的中心字符只由这一个缺面实现，并用系数 \(\lambda\) 打开全部缺面的普通 Wilson 磁势，则
\[
 \langle\Phi_q,(H_S-\lambda\sum_{r\notin S}P_r)\widehat\Psi\rangle
       =-\lambda\sqrt D .
\]
在这些单重字符的子空间中，不同 \(q\) 的 \(\Phi_q\) 正交，\(H_S\) 在其间的非对角元为零。已有 \(V/2\) 个这种方向，一起给出至少 \(|\lambda|\sqrt{VD/2}\) 的离开振幅。这样得到了一组必须加入分块的态，以及其对角相对能量和第一步的转移矩阵元。下一次拼接还会产生更多通量，不同时间和格距下都要控制这些新方向。
