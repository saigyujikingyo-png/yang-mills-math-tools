# 三种移位配分的混合差与四维单管传播

在原四维各向同性 \(SU(2)\) Wilson 立方格上，令 \(R_{ij}=Z_{s(i e_1+j e_2)}/Z\)，其中 \(s\) 是合法的空间移距，\(R_{00}=1\)。两轴混合差为 \(D_s=1-2R_{10}+R_{11}\)。在强耦合区，沿真实等边格增大时间和空间时，\(D_s\) 有空间体积乘以一个单管传播率的下界。因而在这个连通规范理论中，不能从两方向分别稀有推导出它们的指数代价相加。任意裸耦合下还存在一组四个方向的正差分，其物理指数上界允许热动量同时集中在十三条直线上。[原三配分的质量判据](thermal_momentum_transport.md#在非平凡热背景中检验阈值) · [原 Wilson 积分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L67)

## 原物理立方体内的精确比较

写 \(\theta_i=sp_i\bmod 2\pi,\ a_i=1-\cos\theta_i\)，平均取普通周期热动量分布。立方及逐轴反射对称给 \(D_s=\mathbb E[a_1a_2]\)。同一轴面内两条对角线给
\[
 B_s=1-2R_{11}+R_{20}
 =\mathbb E[(\cos\theta_1-\cos\theta_2)^2]\ge0 .
\]
用到 \((1-\cos(x+y))(1-\cos(x-y))=(\cos x-\cos y)^2\)。特别地，若 \(L_s=1-R_{10}\)，则
\[
       4L_s-L_{2s}=2D_s+B_s,\qquad
       L_s=\sum_{j\ge0}4^{-j-1}(2D_{2^js}+B_{2^js}).                \tag{1}
\]
余项为 \(4^{-J}L_{2^Js}\)，在固定有限格上趋零。由此可沿同一轴的加倍移位给混合差上界 \(D_s\le 2L_s-L_{2s}/2\)。

一个同时允许坐标轴、面对角及体对角背景的正量为
\[
 X_s=\mathbb E[a_1a_2(\cos\theta_1-\cos\theta_2)^2].
\]
置 \({\cal V}=(e_1,e_2,e_1+e_2,e_1-e_2)\)。在热步数 \(N\) 为偶数时，\(X_s=\|\prod_{v\in{\cal V}}(I-U_{s v})T^{N/2}\|_{\rm HS}^2/(16Z)\)，其中 \(U\) 是切片平移。按真实立方对称合并共轭移位，展开只有七张配分，
\[
  2X_s=1-R_{10}-R_{11}+2R_{21}-R_{30}-R_{22}+R_{31}.               \tag{2}
\]
相对于原量，\(0\le X_s\le4D_s,\ 0\le X_s\le4B_s\)。若 \(s/a=m\) 为整数，各因子的 \(1-\cos(mz)\le m^2(1-\cos z)\) 给 \(X_s\le m^8 X_a\)。因此也可以控制细格上的 \(a^{-8}X_a\)。

在动量相位环面上，将 (2) 的非负乘子对三个轴面对称求和。其零集 \(H\) 恰是十三个一维子环面的并。实际上，所有非零的 \(a_i\) 必须相等，故每个坐标相位只能是 \(0,\phi,-\phi\)。方向由 \(\{-1,0,1\}^3\) 中非零向量模掉整体变号给出。\(H-H\) 是有限个至多二维的子环面之并，任意接近原点都可以选到闭包与它分离的开球 \(U\)。记乘子之和为 \(\Phi\)，利用紧性有 \(c_U=\min_{p,q\in\mathbb T^3,\ q\in\bar U}[\Phi(p)+\Phi(p+q)]>0\)。在原热动量输运表中逐边使用此式及行列容量，得到
\[
       {\cal C}_\lambda(U)\le 3(1+e^{\lambda P})X_s/c_U .
\]
所以对固定正物理移距 \(s\)，若在原先格距后体积的极限上 \(X_s\le e^{-m_0P+o(P)}\)，原选取中的支撑各相均有 \(\Delta_i\ge m_0\)。证明应用既有局域谱窗定理，依次在一列趋于原点的固定好球上使用该界，再令 \(\lambda\uparrow m_0\)。对 \(B_s\) 单独使用相同论证时，零集为四条体对角线。已有任一指定相的 \(\Delta_i<m_0\) 时，沿支持原相的进一步子列也不可能满足上述 \(X_s\) 指数。此处 \(s\) 固定，平移阶随物理周期增长；若阶为 2 或 3，所有非零相位的余弦相同，\(X_s\) 在所有配置的动量标签上恒为零。[有限热表的输运谱窗和逐相量词](thermal_momentum_transport.md) · [原相的能动量谱](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicTheory.lean#L268-L276)

## 任意耦合下用局域态检验混合量

对 \(j\) 个平移方向取 \(A=\prod_{\alpha=1}^j(1-U_{sv_\alpha})\)，\(\chi=2^{-j}A^*A\)。记 \(\hat T=T/\lambda_0,\ {\cal L}_n=\operatorname{Tr}\hat T^n\)。给定任一有限族 Hilbert 向量 \(f_i\)，置 \(G=(\langle f_i,f_k\rangle)\)、\(d_i=\|Af_i\|^2\)。则对任意整数 \(1\le k\le n\) 有
\[
 \mathbb E_{\rho_n}\chi
 \ \ge\
 \frac{1}{2^j\|G\|\,{\cal L}_n}
 \sum_{i:d_i>0}d_i
       \left[\frac{\langle Af_i,\hat T^k Af_i\rangle}{d_i}\right]^{n/k}.
                                                                        \tag{3}
\]
事实上 \(\sum_i|f_i\rangle\langle f_i|\le\|G\|I\)。将其对正算子 \(\chi\hat T^n\) 取迹，再对每个归一化向量 \(Af_i/\sqrt{d_i}\) 的正谱使用 Jensen 不等式即得。同一式可将 \(\hat T^k\) 换成普通短热态 \(\rho_k=T^k/Z_k\) 并删去分母 \({\cal L}_n\)，因为 \(Z_n\le Z_k^{n/k}\)。这一版本只涉及同一真实空间的有限热迹，也允许选择可直接制备的开放背景。式 (3) 是下界，物理长圆上所需的混合量上界仍是动力学输入。

## 对所有传播时间保留一个空间体积因子

取各空间周期至少为 5，三向等边，\(n\ge3\)，令 \(t_\beta=I_2(\beta)/I_1(\beta)\)、\(Q=128\,\mathrm e(e^\beta-1)\)。对有限方向组令 \(\gamma_q\) 为 \(\chi\) 在阶为 \(q\) 的三维平移子群对偶上的均匀平均。若 \(\gamma_q\ge\gamma_*>0\)，则存在只依赖于方向组与 \(\gamma_*\) 的 \(C,\beta_0>0\)，使每个 \(0<\beta<\beta_0,\ Q<1\) 下
\[
 \mathbb E_{\rho_n}\chi
 \ \ge\ 3V_s\,\gamma_q(1-C\beta)\,
           [\,t_\beta^4(1-C\beta)\,]^n
           \exp[-\tfrac12 n V_s Q^{4n}].                             \tag{4}
\]
\(V_s\) 为空间格点数。对两轴原 \(D_s\)，所有 \(q\ge2\) 均有 \(\gamma_q=1\)。对 \(B_s\)，\(q=2\) 时为 2，\(q\ge3\) 时为 1。对四方向 \(X_s\)，每个 \(q\ge4\) 都有 \(\gamma_q=1/2\)。后者也可从 (2) 的常量项读取，所列六个非零移位在 \(q\ge4\) 时都不是恒等元。

为证 (4)，取有限周期空间的唯一正真空 \(\Omega\)，\(\phi_p=\operatorname{ReTr}U_p/2\)，试验态 \(f_p=(\phi_p-\langle\phi_p\rangle_\Omega)\Omega\) 遍历三取向全部基本面。在积 Haar 切片上每面方差 \(1/4\)，各面正交。小裸耦合的真空连接配对满足
\[
 G_{pu}=\tfrac14\delta_{pu}+E_{pu},\qquad
 \sup_p\sum_u|E_{pu}|\le C\beta,\qquad
 \langle f_p,\hat T f_u\rangle
       =\tfrac14 t_\beta^4\delta_{pu}+O(\beta^5).                    \tag{5}
\]
最后一个误差对两面位置及空间大小一致。为看第一式的行和，在两张外源面作有限耦合的混合导数。只有同时接触两个源面的共边连通簇进入对数。在固定的小复 \(\beta\) 圆上留出一个严格大于 1 的面数指数权；这给每项 \(C e^{-c\,{\rm dist}(p,u)}\) 的体积一致上界。每个空间距离球内面数至多按三次幂增长，故轮廓上的绝对行和一致有界。从此轮廓取 Cauchy 系数并扣去 \(\beta=0\) 的对角项即得 \(O(\beta)\)。同一有根展开可先取任意长的辅助时间圈，再送到有限空间真空。一步传播到四阶只剩四张跨时面围成同一方环，得到 \(t_\beta^4/4+O(\beta^5)\)；异面至少再付一张面。[原四维收敛区及一步局域相关](thermal_tube_cost.md#真实局域标量仍能读到这个对数首项) · [Kotecký 与 Preiss 的有根簇界](https://doi.org/10.1007/BF01211762) · [Münster 的规范理论质量强耦合展开](https://doi.org/10.1016/0550-3213%2881%2990570-8)

于是 \(\|G\|\le1/4+C\beta\)。每个 \(Af_p\) 是至多 \(2^j\) 个带符号平移之和，重复位置先合并。Haar 下其范数平方恰为 \(2^j\gamma_q/4\)，因为每个取向的面锚点在平移子群下是正则表示的若干份。由 (5)，\(d_p=2^j\gamma_q/4+O(\beta)\)，其一步 Rayleigh 商至少 \(t_\beta^4(1-C\beta)\)。代入 (3)，再用完整热管给 \(\log{\cal L}_n\le nV_s Q^{4n}/2\)，即证 (4)。上界方面，原单移位亏量 \(L_s\le nV_s Q^{4n}/4\)，故 \(D_s\le 2L_s\le nV_s Q^{4n}/2\)。[原格移位的管估计](local_thermal_curvature.md#真实四维基本面绕时管与控制模型) · [Langelage、Münster 与 Philipsen 的有限温管](https://arxiv.org/abs/0805.1163)

固定 \(n,V_s\) 后令 \(\beta\downarrow0\)，每个非恒等平移的缝均排除同一批 \(3V_s\) 条最短静直管，每种移位的亏量均为 \(3V_s t_\beta^{4n}+O_{n,V_s}(\beta^{4n+1})\)。因此 \(D_s/L_s\to1\)，而 \(\mathbb E\chi=3V_s\gamma_q t_\beta^{4n}+O_{n,V_s,\chi}(\beta^{4n+1})\)。一个更长时间的严格反例来自 (4)。任给 \(\delta>0\)，可固定充分小的 \(\beta>0\)，使
\[
 t_\beta^4(1-C\beta)>Q^{4(1+\delta)} .
\]
然后使 \(n\to\infty\)，允许任意多项式增长的空间格点数，包括边长同为 \(n\) 的真正四维立方。由 (4) 与单轴上界，
\[
 \liminf_{n\to\infty}\frac1n\log\frac{D_s(n)}{L_s(n)^{1+\delta}}
 \ \ge\ \log\frac{t_\beta^4(1-C\beta)}{Q^{4(1+\delta)}}>0 .           \tag{6}
\]
对阶数至少四的 \(X_s\) 同样成立。单个传播的基本面已同时携带多向动量，即使四个差分全部存在，逐方向相乘稀有概率也会给出错误的长时指数。这里固定小裸耦合和格距，四维连续极限的裸轨迹另需估计。

复算用有理数展开全部移位系数，核验各平移阶的单管系数、十三条线及算子比较。阶数为 \(4,7,12\) 时，共同看不见的标签分别有 \(34/64,\ 79/343,\ 138/1728\)。程序还对严格正的三维平移热核直接核对逐态 Jensen 下界。[复算程序](mixed_wilson_tubes.py)

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_wilson_tubes
~~~
