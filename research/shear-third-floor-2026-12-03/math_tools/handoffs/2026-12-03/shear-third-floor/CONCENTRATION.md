# 全部方向的合格列同时失明，真实整墙方差仍趋于一

固定有限 \(L_{\rm box}^3\) 各向同性 SU(2) Wilson 真空，\(4\mid L_{\rm box}\)，任意有限正 \(\beta\)。令 \(h_e\) 为中央片边 \(e\) 的四个磁钉之和，去掉 \(\beta\)，在同一端点标架下相加。取 \(0<\delta<1/2\)，光滑非负函数 \(b\) 在 \([0,1/4]\) 上为一，\([1,\infty)\) 上为零。置
\[
 A_\delta=\{\max_e |h_e|<\delta\},\quad
 f_\delta=C_\delta M\prod_e b(|h_e|^2/\delta^2),\qquad
 M=\sum_x(\operatorname{Tr} U_{xz}(x)-\operatorname{Tr}U_{yz}(x))/2 ,
\]
\(C_\delta\) 使二范数为一。每个钉按平行输运定义，\(|h_e|\) 对规范和中心变换不变，乘积在平移和立方群下不变。因此是零动量、中心中性、对角剪切双重态中的真实中心化波。

**开集存在。** 在同一 Cartan 圆中取 \(i^2=-1\)，令
\(U_x=1,\ U_y=i^x,\ U_z=i^{x+y}\)。
周期相容，三个正向基本面的元都是 \(i\)。每根边的每一对反向相邻面给相反的钉，故全部 \(h_e=0\)。虽然这一个构型上 \(M=0\)，\(M\) 在连通的空间构型流形上实解析而不恒为零。例如只改单位背景的一根 \(x\) 边为 \(-1\)，改变两张 \(xz\) 面而不改 \(yz\)。故任一上述开邻域中有 \(M\ne0\) 的开子集。有限格真空密度连续严格正，归一可行。

**整墙与合格列。** 取任一非空的不共磁面的同色列集合，任意轴或平移。其每根 \(e\) 的 \(h_e\) 都只读整墙。合格列的中央钉必须 \(|h_e|\ge3.994\)。因此只要这一色有一根合格列，给定该墙之后 \(f_\delta\) 对所有释放取值恒为零。若没有合格列，则合格掩码不改变任何值。于是 [aligned-columns](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/554216b826201f660bbb4d6b5962684f9b9d12d9/research/propagated-inner-arms-2026-12-03/scalar/shear_aligned_columns.md) 的合格 \(B_\infty\) 和 \(B_1\) 对此波均严格为零，所有色平均也为零。该结论与其条件 .91 保留率相容。

另一方面，对任意空间边 \(e\)，取共面平行邻边 \(k\)。在给定除 \(e\) 外的所有原链接后，\(h_k\) 中恰好一个钉随 \(U_e\) 变化，形式为 \(A U_e^{\pm1}B\) 加固定向量。若 \(|h_k|<\delta\) 可行，整个允许集落在弦半径 \(2\delta\) 的三球面帽内。其 Haar 质量至多 \((2/\pi)\int_0^{\pi\delta}u^2du<7\delta^3\)。单边热浴的密度不超过 \(e^{12\beta}\)，故在该条件下
\[
 \Pr(A_\delta\mid\text{除 }e\text{ 外所有原场})\le
p_\delta=\min(1,7e^{12\beta}\delta^3,224(1+6\beta)^{3/2}\delta^3).
\]
最后一项直接用任意热浴场长 \(t\le6\beta\) 的密度上端。绕极点半径 \(1/\sqrt{1+t}\) 的帽内振幅至多 \(1/2\)，Haar 质量至少 \(1/(16(1+t)^{3/2})\)，故上端小于 \(32(1+t)^{3/2}\)。这个较好的多项式代价也可用于单个 \(\{|h_k|<\delta\}\)，只须在与 \(k\) 共面的另一根边上作上述切口。
条件 Cauchy 给 \(E|E(f_\delta\mid\text{除 }e\text{ 外所有原场})|^2\le p_\delta\)。因任何含 \(e\) 的整墙都给得更少，
\[
 E\operatorname{Var}(f_\delta\mid\mathcal W)\ge1-p_\delta ,
 \qquad B_e^\pi(f_\delta)\ge1-p_\delta .
\]
同一上端也适用于给定其余边与两端的条件均值能量。对任何非空匹配，\(W\to1,\ U,L\to|\mathcal M|\)。由 \(\sum_{j<|\mathcal M|}w_j\le|\mathcal M|W-U\)，最高阶后验质量也趋于一。这给 [ORDER 式 (6)](ORDER.md) 之外的构造，所有放置同时生效。

**真前缀逆权。** 对 [wall-martingale](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9b0052cc618513679a12a839a00c0118b873b92c/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_martingale.md) 的任意 \(m\) 个单元、任意固定次序，取有限 \(r\ge1,\ p=2r/(r+1)\)。两副本使用同一前缀，差为两个已积掉后缀的条件均值之差。由条件期望压缩，
\[
 \mathcal J_p(f_\delta)\le4m\|f_\delta\|_p^2
 \le4m\,\pi(A_\delta)^{1/r}\le4m p_\delta^{1/r}.
\]
所以固定 \(m,d,r,\beta\) 后，\(d\mathcal J_p\) 可趋零，尽管整墙方差趋一，\(\mathcal J_2\to2\)。若 \(m,d,r,\beta\) 沿序列变化且每一步有限，可在每格后选更小的 \(\delta\)。这里检验的是对**所有**中心态的统一性，源随格改变。

**真平滑像与尺度。** 先固定格、\(\delta\)、\(d\)，按 [ORDER 第 4 节](ORDER.md) 用 \(f=P^dz\) 在同一对称子空间逼近 \(f_\delta\)。所有条件投影及有限个 \(L^p\) 差在二范数下连续，故可任意逼近上述结论。对逼近波不主张合格量仍严格为零。这个例子付出了真实的高能代价。单边小帽比较同时给
\(\|P f_\delta\|^2\le p_\delta\)，因为给定任一邻片的信息更少。若 \(\|f-f_\delta\|\le\varepsilon<1\)，自伴性给
\[
 1-\varepsilon\le|\langle z,P^d f_\delta\rangle|
       \le\|z\|\sqrt{p_\delta}.
\]
因此这样的假阴性不挑战有共同平滑保留率的慢谱假设，尤其没有构造固定 Ward 源的无隙尾。

## 对慢波可直接使用的排除条件

上述证明还给反方向。若事件 \(A\) 在给定任一邻片后有 \(\Pr(A\mid X_1)\le p\) 几乎处处，则
\(\|1_A P^d z\|^2\le p\|P^{d-1}z\|^2\le p\|z\|^2\)，由 \(1_A P\) 的伴随 \(P1_A\) 及条件 Cauchy 得到。对特定中央坏事件甚至只需以 \(|P^{d-1}z(X_1)|^2\) 加权的真实条件概率上端。若 \(B_j\) 是墙可测的坏事件，且 \(T_j\) 为第 \(j\) 个条件增量，则
\[
 \sum_j E1_{B_j}|T_j f|^2\le
 \sum_j E1_{B_j}|f|^2\le
 E\!\left[ |P^{d-1}z(X_1)|^2\sum_j\Pr(B_j\mid X_1)\right]              \tag{C}
\]
第二步要求 \(B_j\) 在给定 \(X_0\) 后与所取未来臂条件独立，或在扩充空间中用独立的真空臂计算 \(P^dz\)。第一步因 \(1_{B_j}\) 与两层条件投影对易。若许多 \(B_j\) 重叠，可对它们的并集先用所有增量的正交性减掉重复计数。对齐判据读未来多片时须另接独立臂。实际所有失败列的并集远大于本例的稀小帽，(C) 的有用上端仍待证。
