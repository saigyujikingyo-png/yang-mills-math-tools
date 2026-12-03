# 第 265 阶段的空间揭示与参考片

## 两个方向相反的原格输入

仍用[真实两片的条件亲和度](../../../../scalar/mixed_paired_spatial_affinity.md)，空间边长始终为 N，允许改变偶数时间周期 m。令 \(J_m(x,y)=T^{m/2}(x,y)^2/Z_m\)，\(\rho_m\) 为其一片边缘，\(f_x=\sqrt{J_m(x,\cdot)/\rho_m(x)}\)，所有密度相对于原格 Haar 积。则
\[
 \|f_x\|=1,\quad A_m(x,x')=\langle f_x,f_{x'}\rangle,\qquad
 \int |f_x\rangle\langle f_x|\,d\rho_m(x)=T^m/Z_m.
\]
使用时间对称的传递核，原正密度保证这里取的是正平方根。保留全部空间边和规范投影。

**短圆要下估同组亲和度。** 任选只读 x 的分组 \(\alpha\)（至多 r 组），按组条件独立重取 \(x'\)。则
\[
 \tau_r(m)\le\eta_{\rm cell}
   =1-\sum_\alpha \rho_m(\alpha)\,\mathbb E_{\alpha,\alpha} A_m(x,x')
   =\mathbb E\|f_x-\mathbb E[f_x|\alpha]\|^2 .                         \tag{7}
\]
证明是将所有组均值张成的至多 r 维空间代入最佳平方逼近。随机分组也可以，先依 x 抽标签，再按真实后验重抽。两片的各空间块按同一顺序揭示，前缀为 y，前缀密度为 \(a_y,b_y\)，下一块的条件亲和度为 \(1-h_i\)。逐层望远给
\[
 \eta_{\rm cell}=\sum_i\mathbb E_{\alpha,x,x'}\int\sqrt{a_y b_y}\,h_i\,dy.
\]
这些项全非负。将几何平均改算术平均给上界。x 与 \(x'\) 必须按同一组的后验配对。只在同一次配置中固定其余空间块会改变条件律。

**长圆要上估独立两片的亲和度平方。** 在 N 圆任选片上标签 \(\alpha,\beta\)，令两端标签的联合概率为 \(D_{\alpha\beta}\)，写 \(C_{\alpha\beta}=\sqrt{D_{\alpha\beta}}\)（逐项）。则
\[
             u_N=\mathbb E_{x,x'\ {\rm iid}}\ A_N(x,x')^2
                   \le\operatorname{Tr}[(C C^*)^2].                 \tag{8}
\]
先对第二片按标签作 Cauchy，亲和度只会上升。再展开平方，第一片逐组对每个标签对 \(\beta,\beta'\) 作 Cauchy。两次操作都给上端。标签与短圆可不同。只在独立片上估算时不能删掉标签不同的情形。两臂完全独立时 (8) 的右端为 1，均匀且精确同标签时为标签总数的倒数。

**只在短圆读数的备选条件。** 若在同一短圆上，对正函数 w 已证
\(\int A_m(x,y) w(y)d\rho_m(y)\le b w(x)\) 几乎处处，则 Schur 检验给 \(p_1(m)\le b\)。由降温分母的同一个下界，\(r u_N\le r p_1(N)\le[rb/(1-\eta)]^{N/m}\)。以 r 个等权互斥的完全持久标签作校准，取 w=1，\(b=1/r,\eta=0\)，两式都取等。该替代要求控制最坏方向，(8) 只用热平均。

## 允许带符号的空间逼近

固定一组参考片 \(x_1,\ldots,x_r\)，记 \(G_{ij}=A_m(x_i,x_j),\ g_i=A_m(x_i,x)\)。对任何可测系数 \(c(x)\) 有
\[
 \tau_r(m)\le\mathbb E(1-g^\top G^\dagger g)
 \le \mathbb E(1-2c^\top g+c^\top Gc).                              \tag{9}
\]
这是同一个有限维空间的投影，\(g\in\operatorname{ran}G\)。每个参考片可以换成一个固定组均值，G 与 g 应相应对独立样本积分。可以按待预测 x 选择系数。若按 x 另换整组参考片，必须将所有可能用到的方向计入总维数。取 \(a=(1,-c_1,\ldots,-c_r)\) 及 \(x_0=x\)，被积量等于
\[
  (\sum a_i)^2-2\sum_{i<j}a_i a_j [1-A_m(x_i,x_j)] .
\]
各对可用 (7) 的前缀恒等式。异号与同号对需要相反的误差方向。即使系数和为零，逐层贡献也可能为负。例如四个两比特点质量按 00,01,10,11 排列，系数为 \(1,1,-1,-1\)，只读首位时平方范数为 8，读两位后为 4。严格正概率的微扰仍严格下降。

## 无需预选参考片的正积分

用 \(e_r\) 表示 \(p(m)\) 的第 r 个初等对称多项式，\(e_0=1\)。在 r 张独立片下 \(\mathbb E\det G=r!e_r\)，由外幂展开或连续 Cauchy–Binet 得到。以 \(\det G\) 加权取参考片，再取独立的 x。Schur 补使 (9) 的最优平均误差为
\[
  A_r=(r+1)e_{r+1}/e_r,\qquad
  \tau_r(m)\le A_r\le \frac{r+1}{r+1-j}\,\tau_j(m)\quad(0\le j\le r). \tag{10}
\]
若 \(e_r=0\) 则秩小于 r，直接停。上端因每个 \(r+1\) 元集合至少含 \(r+1-j\) 个编号大于 j 的元素，逐个抽出该因子后放大为 \(e_r\)。特别地 \(A_{2j}\le2\tau_j(m)\)。原正积分可直接用[反对称换接](../../../../scalar/thermal_phase_multiplicity.md)的 (2)。不能只给 \(e_{r+1}\) 的绝对误差而不管分母。

这个抽样比较沿用 [Guruswami–Sinop 的列选择](https://arxiv.org/abs/1104.1732)和 [Belhadji–Bardenet–Chainais 的连续体积抽样](https://arxiv.org/abs/2002.09677)。这里的应用是把空间条件亲和度作为核，令短圆余量与另一周期的上端进入[同一个热跃迁估计](TRANSFER.md)。所有算子取正迹类，式 (10) 也可用有限谱截断、非负级数单调收敛证明。
