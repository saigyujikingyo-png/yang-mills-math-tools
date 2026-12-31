# 整张图的点规平均与无导数的输出律

这里把 [T1](Three.md) 用在整张图上，每个顶点只出现一次。一个顶点可以关联任意多条边。结论同时允许看完原场后确定图、读数和偏移。图的选择须在同一张同步比较的基片上固定，也可以随机但须按同一选择来取边差。

## 1　控制真正的非平凡部分

沿 [U1](Uniform.md) 的原 Wilson 圆与量词。令 \(G=SU(2)^b\)，其因子对应**不同**偏移 \(d_i\)。任意连续酉表示 \(\rho\) 作用于可分 Hilbert 空间。对给定原场、\(\rho\) 和向量列 \(f_x\)，写 \(P=\int_G\rho(g)\,dg\)，\(P_{\mathbf j}\) 为等型投影。令
\[
 v_{\mathbf j}=\fint_x\|P_{\mathbf j} f_x\|^2,\quad
 V=\sum_{\mathbf j\ne0}v_{\mathbf j},\qquad
 D_f=\frac1{|\Lambda|}\sum_{xy}\|f_x-\rho(U_{xy}^{\mathbf d})f_y\|^2,
 \quad H=B+L^{2/D}.
\]
\(\fint\) 表示归一和，\(\mathbf j\) 可有零分量，\(U_{xy}^{\mathbf d}\) 为各平移位置的真实键组成的表。记 \(J=\sum_i j_i(j_i+1)\)，\(\ell_J=\log(2+J)\)。在同一 U1 好场上，
\[
 \sum_{\mathbf j\ne0}\ell_J^{-\gamma} v_{\mathbf j}
 \le C_P H D_f,\qquad \gamma=2\log 2/\log \xi.                    \tag{O1}
\]
确实紧群等型分解后，每块只留非零槽，按 T1 与 U12–14，重数空间用正交基逐项相加。\(P\) 恰为平凡等型投影。若不预设分解，取任意向量的轨道，对其秩一外积作群平均，所得正紧算子同表示对易，非零特征子空间有限维，其核与整条轨道正交。取稠密列即可分解成有限维块。有限维情形由逐因子分解和 \(SU(2)\) 的自旋分类得到。

例。图的每条边 \(e:i\to j\) 携带一只参数 \(z_e\in SU(2)\)。顶点作用是
\(z_e\mapsto g_i z_e g_j^{-1}\)，底取积 Haar，表示为逆作用的拉回。若每个 \(z_e\) 只允许共轭，可用自环及任意固定的角度球。O1 消掉的恰是非点规不变部分。平凡等型保留闭路实迹、共同端点的相对量及所有其他点规不变量。比如在两个同向平行边上
\(f(z)=\Re(z_1 z_2^{-1})\) 有 \(D_f=0\)，但积 Haar 均值零、方差 \(1/4\)。误把两个同名端点当作不同点而独立旋转，将直接与此例矛盾。森林上目标无此残余，因为从各分量根向外递推便能把全部 \(z_e\) 化为一。

## 2　只给角谱力矩

用 \(h=C_P H D_f,\ A=\sum_{\mathbf j\ne0}Jv_{\mathbf j},\ R_s=\sum_{\mathbf j\ne0}\ell_J^s v_{\mathbf j}\)。则 \(s>0\) 时
\[
 V\le h^{s/(s+\gamma)}R_s^{\gamma/(s+\gamma)},\qquad
 V\le C h\log^\gamma(2+A/h).                                      \tag{O2}
\]
若 \(h=0\)，直接有 \(V=0\)。第一式是 Hölder。第二式在 \(V\le h\) 时平凡，否则把 \(v_{\mathbf j}/V\) 作概率，\(\ell_J^{-\gamma}\) 为凸函数，故 \(V\le h\log^\gamma(2+A/V)\)。也可以直接把好场内的 \(v_{\mathbf j}\) 先对场取均值，\(h,A,R_s\) 用原均值的上端，按上述证明处理。坏场质量另计。

## 3　试验律可不光滑

设 \(G\) 在带不变概率 \(\sigma\) 的标准 Borel 参数空间上可测地作用。给一整批输出的联合概率律 \(\mu_{x,z}\)，不同位置共用输出空间。记
\[
 \bar\mu_{x,z}=\int_G\mu_{x,g^{-1}z}\,dg,\quad
 M=\mathbb E\fint_x\int H^2(\mu_{x,z},\bar\mu_{x,z})d\sigma,\quad
 D_{\rm syn}=\frac1{|\Lambda|}\mathbb E\sum_{xy}\int
 H^2(\mu_{x,z},\mu_{y,(U_{xy}^{\mathbf d})^{-1}z})d\sigma .
\]
沿 WB5，\(H^2\) 为开根差的平方积分，最大值二。所有期望先对指定读数的噪声积分成概率核，再按原场付费。不允许各坐标分开找最优联合律。

只要共同支配已知，取 \(f_x=\sqrt{p_{x,z}}\)。在每个群轨道上按同一 Haar 平均用 WB6，即有 \(V\le M\le2V\)（对 \(V\) 也取原场均值）。对连续输出更稳妥的做法是提升到 \((z,h)\sim\sigma\otimes dg\)，取
\(\mu_{x,h^{-1}z}\)，群只作用在 \(h\) 上。固定 \(z\)，支配底可取各 \(x\) 的轨道平均之和，前提是对几乎处处 \(h\) 各律绝对连续于该底。下一段先平滑就自动满足这个前提。

## 4　只付可观测的随机转动

无需可微性、密度或共同支配假设。给 \(\lambda\ge0\)，令 \(k_\lambda\) 是 \(G\) 上积密度，每槽正比于 \(e^{\lambda\Re g_i}\)。定义
\[
 \mu^\lambda_{x,z}=\int\mu_{x,g^{-1}z} k_\lambda(g)\,dg,\qquad
 W_\lambda=\mathbb E\fint_x\int H^2(\mu_{x,z},\mu^\lambda_{x,z})d\sigma .
\]
若可选图的顶点数至多 \(b_*\)，令 \(h=C_P H D_{\rm syn}\)，则
\[
 \boxed{\quad
 \sqrt M\le\sqrt{W_\lambda}
  +C\sqrt{h}\,\log^{\gamma/2}(2+b_*\lambda/h)
  +O_P(k^{-P/2}) .\quad}                                           \tag{O3}
\]
\(h=0\) 时中项取零。\(W_\lambda\) 可上代先求两输出的平方差再平均，包括用两倍 TV。原 \(M\) 大时，O3 给出对**同一批读数**在指定旋转分辨率下变化量的下界。

确实在提升坐标中，原 \(z'=h_0^{-1}z\)，沿边 \(z'\mapsto U^{-1}z'\) 对应 \(h_0\mapsto h_0 U\)。平滑后输入 \(h_0g\) 对应另一点的 \(h_0gU\)，它与 \(h_0Ug'\) 同分布，因 \(g'=U^{-1}gU\) 保持中心密度。由 Hellinger 联合凸性及 Haar 不变性，平滑同步差只降，轨道平均不变。且固定 \(z\) 时，平滑律由密度 \(k_\lambda(h_0^{-1}r)\) 经过同一输出核得到。因此已受上节的支配底支配。作为 \(h_0\) 的函数，开根梯度平方不超过输入密度开根梯度平方。这由分解 \(dr\,\mu_{x,r^{-1}z}(dy)\) 给 \(y\) 后作 Cauchy 得到。单位三球的 \(\Delta\Re=-3\Re\)，Haar 分部给每槽梯度预算
\[
 \int|\nabla\sqrt{k_\lambda}|^2
       =\tfrac34\lambda\int(\Re g_i) k_\lambda(g)\,dg
       \le\tfrac34\lambda .
\]
式左只对该槽求导。群上 \(j\) 自旋的 Laplace 本征值为 \(4j(j+1)\)，故平滑 \(A\le3 b_*\lambda/16\)。在 O2 的 Jensen 证明里直接用 \(h\) 作共同上端。轨道平均差用 WB6，坏场付二倍原质量，最后用开根距离三角不等式，得 O3。

若只要求平滑读数自身的 \(M^\lambda\)，可直接丢掉 \(W_\lambda\)。特别在 \(D_{\rm syn}=O(k^{-\epsilon})\) 时，任何
\[
        \log(2+b_*\lambda)=o\left((k^\epsilon/H)^{1/\gamma}\right)
\]
均有 \(M^\lambda=o(1)\)。对任意原读数，若其 \(M\) 有正下端，则所有这一范围的平滑都必须造成正的开根距离，或同步边差假设失效。这里分辨率允许比裸格任意负幂更小。对没有角连续性的核，\(W_\lambda\) 在有限 \(\lambda\) 可以接近二，例如直接交出连续均匀的方向本身。没有把弱收敛当作 TV 收敛。
