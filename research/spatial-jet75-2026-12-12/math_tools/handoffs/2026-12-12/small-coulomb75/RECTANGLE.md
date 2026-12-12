# 任意三个空间周期上的首个局部作用差

取相同的紧连通非阿贝尔简单李代数及同一度量。两份单面作用 \(S_+,S_-\) 都由固定忠实酉表示的 Wilson 价格按二次项匹配，故
\[
 S_\pm(e^X)=\tfrac12 |X|^2+O(|X|^4),\qquad
 S_+(e^X)-S_-(e^X)=\Phi(X)+O(|X|^{2n+2}).
\]
\(\Phi\) 是 \(2n\) 次齐次不变式，\(n\ge2\) 固定。记
\[
 d=\dim\mathfrak g,\quad r=n-1,\quad
 \rho_\Phi=d^{-1}\mathbf E\Delta\Phi(G),\qquad G\sim N(0,I_d).
\]
允许 \(\rho_\Phi=0\)，此时本阶归一隙差消失，不能据此宣称下一阶非零。
用共同价格参数 \(\beta\) 乘 \(S_\pm\)，即 [主稿](../spatial-jet75/TOPOLOGY.md) 的 \(b\)。三个整数周期 \(L_i\ge4\)，\(V=\prod_i L_i,\ L=\max L_i\)，
\(\tau=\beta^{-1/2},\ \kappa=(\beta V)^{-1/3},\ u=\sqrt\kappa\)。
每根电边各自除本作用的电 Haar 积分。读数按相同慢簇内的有序负对数，减去相应真空。可先固定周期再读系数，真实谱余项也适用于 \(L=\beta^{o(1)}\)。这要求 [第 71、72 轮所用的小盒簇识别及逐阶展开](../spatial-shape72/REDUCE.md)，只对每个固定慢能级使用。

## 1　六类面和四个标量

取 \(p_0\) 在 \((-\pi,\pi]\) 连续均匀，\(p_i=2\pi k_i/L_i\) 在各格均匀独立。记
\[
   \ell_\mu=2-2\cos p_\mu,\qquad
   m_\mu=\mathbf E\frac{\ell_\mu}{\ell_0+\ell_1+\ell_2+\ell_3},
   \qquad s_{\mu\nu}=m_\mu+m_\nu .
\]
总分母几乎必处处为正，\(\sum m_\mu=1\)。
设 \(K_i=-\Delta_{x_i}/2,\ Q_{jk}=|[x_j,x_k]|^2/2,\ H=\sum_i K_i+\sum_{j<k}Q_{jk}\)。则在减去与慢变量无关的共同能量平移后，慢一步负对数的新减旧最早可能非零的项为
\[
 \boxed{\qquad
 \kappa\beta^{-r}\rho_\Phi
       \left(\sum_{j<k}s_{jk}^r Q_{jk}-\sum_i s_{0i}^r K_i\right).
 \qquad}                                                          \tag{R1}
\]
实际使用时须压缩到慢簇，未假定三个 \(K_i\) 在簇内能同时对角化。

以下独立核对 (R1)。用 [FRAME (1086)–(1089)](../small-shape73/FRAME.md) 及 [KERNEL (E1)](../small-coulomb73/KERNEL.md) 的零场高斯。端点的非常值快变量为 \(z,z'\)，慢位移为标准 Gaussian \(\xi\)，\(x'=x+u\xi\)，边位移 \(v=I_0\xi+z'-z\)，\(I_0\xi=\widehat{\xi}/\sqrt V\)。在一个非零空间频率 \(p\) 上记 \(\ell=\sum_{i=1}^3\ell_i,\ \omega=2\operatorname{arsinh}(\sqrt\ell/2)\)，单色横向投影为 \(P_h(p)\)。端点边缘协方差为 \(\omega'(\ell)P_h(p)\)，两端差协方差为 \((1-\ell\omega'(\ell))P_h(p)\)。由振子核联合积分可得，亦见 [REDUCTION (E11)](../small-coulomb73/REDUCTION.md)。在 \(p=0\) 处两份快协方差都取零。恒等式
\[
     \mathbf E_{p_0}(\ell_0+\ell)^{-1}
      =(\ell(\ell+4))^{-1/2}=\omega'(\ell)
                 \qquad (\ell>0)
\]
由半角正切代换得到。

* 磁面的首项是 \(z\) 的格旋度。其 \(jk\) 方向行消去纵向，模方为 \(\ell_j+\ell_k\)。故一张面每色方差等于
  \(V^{-1}\sum_{p\ne0}(\ell_j+\ell_k)\omega'(\ell)=s_{jk}\)。
* 电面的首项是 \(v+D b\)，其中 \(D\) 为顶点到边差、\(b\) 是规变量，协方差为去常值的顶点 Laplace 逆，独立于三份端点高斯。\(D b\) 的协方差恰补回纵向投影，\(I_0\xi\) 补回常值块。故一条 \(i\) 向电边的方差为
\[
    1-\frac1V\sum_{p\ne0}(\ell-\ell_i)\omega'(\ell)
                   =1-m_j-m_k=s_{0i}.
\]
  且此边与 \(\xi_i\) 的互协方差为 \(I_d/\sqrt V\)，与其他慢位移的互协方差为零。

逐色独立性来自零场的正交归一。这里仅计算每一张面的边缘，不使用不同面独立。

## 2　差项与两次消元

写 \(\varepsilon=\beta^{-r}=V^r\kappa^{3r}\)。共同单面的对数变量先除以 \(\tau\)。在原规变切片和磁端点中，有
\[
 \begin{split}
 Z_{jk}&=(d_1 z)_{jk}+u[x_j,x_k]/\sqrt V+u^2 R_{jk}(x,z)+O(u^3),\\
 Z_{0i}&=v_i+(D b)_i+u^2 R_{0i}(x,v,b)+O(u^3).
 \end{split}
\]
其中每个 \(R\) 关于 \(x\) 线性。确实，\(\kappa x\) 的空间线性旋度为零，二次常边乘积除 \(\tau=\sqrt V\,u^3\) 给第一行的 \(u\) 项，常边与快边交叉给 \(u^2\)。电价两端共同常边相同，慢位移已在 \(v\) 中。右磁端点换成 \(x+u\xi,z'\) 另有 \(u^2\) 项与 \(x\) 线性。余项按 [SERIES (4)–(7)](../spatial-shape72/SERIES.md) 逐个固定系数使用。单边对数归一化只改标量。

到 \(\varepsilon u^2\) 只需要一次作用差插入 \(-\varepsilon\sum\Phi(Z)\)，磁端点左右各取一半。平方差为 \(O(\varepsilon^2)\)，高次单面余项为 \(O(\varepsilon u^6)\)。对 \(s>0\)，由简单性及同阶缩放，
\(\mathbf E\nabla^2\Phi(\sqrt{s}G)=\rho_\Phi s^r I_d\)。故有以下各项。

1. 磁移位的一次项为快奇函数，二次项给每面
\(-\varepsilon u^2\rho_\Phi s_{jk}^r |[x_j,x_k]|^2/(2V)\)。左右平均再按 \(V\) 张相同方向面相加。所有 \(R\) 项压缩后是不变线性泛函，故为零。
2. 电价与测试函数 \(f(x+u\xi)\) 的二阶平移交叉，用联合高斯分部积分给
\[
 \mathbf E[(\xi_{ja}\xi_{kb}-\delta_{jk}\delta_{ab})\Phi(Z_{0i}^{(0)})]
   = \mathbf1_{j=k=i}\,\delta_{ab}\rho_\Phi s_{0i}^r/V .            \tag{R2}
\]
   所以带中心二次矩的电项在转移中为
\(+\varepsilon u^2\rho_\Phi\sum_i s_{0i}^r K_i\)。电项的一次平移由同时取负全部零场变量而消失，磁移位一次项与平移一次项的交叉由 \(\xi\) 独立居中消失。
3. 记 \(\varepsilon\) 处所有零阶贡献的压缩为 \(cI\)。未中心化的二次平移与常值磁权使本项在转移中成为 \(\varepsilon c(I-u^2H)\)。普通核没有 \(u\) 系数，且 \(u^2\) 的其余快磁 Hessian 扰动只与 \(x\) 线性，见 [REDUCE (8)](../spatial-shape72/REDUCE.md)。在与插入的零阶项配对时先保留普通核中尚未对 \(\xi\) 积分的所有 \(x\) 线性项，包括依赖 \(\xi\) 的项。合并压缩后，这些线性部分仍由颜色不变性为零。

在第一次快消元中，插入的最低次非对角块与普通核的最低次非对角块可在 \(\varepsilon u^2\) 相遇。普通非对角块在 \(u^2\) 层仅来自对 \(x\) 线性的快扰动，因为 \(-H\) 乘快基准核是对角的。插入的零阶非对角块不含 \(x\) 和慢导数，故这两次顺序的回返仍为不变线性泛函，各自消失。普通更高次非对角块因次数不足不参与。取慢块负对数时，\(\varepsilon c(I-u^2H)\) 只留标量 \(-\varepsilon cI\)，其余两项取反即为 (R1)。

在第二次慢消元前先去此标量。剩下的首阶差只需按 \(H\) 整簇投影，因为此前所有非标量项相同，在 [REDUCE (10)–(12)](../spatial-shape72/REDUCE.md) 的约化慢块上，新差与普通高阶项的交叉至少再乘一次 \(\kappa\)。两份慢块均只有 \(u\) 的偶次。若展开到 \(\kappa^{3r+1}\)，实际有序负对数的余项为
\(O_{E,n}((1+L)^{C_{E,n}}\kappa^{3r+2})=o(\kappa\varepsilon)\)
在所述限序下成立。所有固定表示均可贡献常数。矩阵首差的有序谱值应通过整块极值原理比较。

## 3　整簇、逐支和真空扣除

对每个固定 \(H\) 本征值 \(E\)，令 \([X]_E=P_E X P_E\)。
每轴单独作伸缩并极化，得
\([K_i]_E=[Q_{ij}+Q_{ik}]_E\)，故
\(\sum_{j<k}[Q_{jk}]_E=E I_E/3\)。
对每一组互异下标 \(i,j,k\) 令
\[
   A_i=s_{0j}^r+s_{0k}^r-s_{jk}^r,\qquad
   \lambda_i=\tfrac12(A_j+A_k-A_i).
\]
则 (R1) 压缩后等于 \(-\kappa\varepsilon\rho_\Phi B_E\)，其中
\[
    B_E=\sum_i A_i[Q_{jk}]_E=\sum_i\lambda_i[K_i]_E .               \tag{R3}
\]
由 [SHAPE](SHAPE.md) 的 \(m_0>m_\ell\) 对每个空间轴均成立。于是
\[
 A_i>\max(s_{0j},s_{0k})^r\ge 2^{-r},\qquad
 2\lambda_i=2s_{0i}^r-s_{ij}^r-s_{ik}^r+s_{jk}^r>0 .                \tag{R4}
\]
第一处还用
\(\max(s_{0j},s_{0k})\ge m_0+(m_j+m_k)/2>1/2\)。
因此即使有一条空间轴比另外两条长得多，下面的结论仍适用。

* **完整簇的平均。** 慢算子在三轴置换下不变，故归一迹
\(\operatorname{tr}_E[Q_{jk}]_E=E/9\)。设 \(\overline{Y}_\pm(E,F)\) 是两簇平均负对数之差，直接有
\[
 \overline{Y}_+(E,F)-\overline{Y}_-(E,F)
  =-\kappa\varepsilon\rho_\Phi\,\frac{E-F}{9}\sum_i A_i
                              +o(\kappa\varepsilon).                \tag{R5}
\]
* **立方盒。** \(s_{jk}=s,\ s_{0i}=1-s\)，故
\(B_E=(2(1-s)^r-s^r)E I_E/3\)。任一有序谱值都满足 (R5)，而且两端可各自取单条。
* **任意群的逐支充分条件。** 普通真空唯一，\(B_{E_0}=E_0\sum_i A_i/9\)。因
\(B_E\succeq E\min_i A_i/3\)，若 \(E/E_0>\sum_i A_i/(3\min_i A_i)\)，则 \(B_E-B_{E_0} I_E\) 正定，满足统一严格余量时可直接给每支相对真空的差定号。若盒比变化，只要上述余量沿序列有正下端即可。本判据没有处理所有简单群的全部逐支。
* **李代数为 \(\mathfrak{su}(2)\) 时的每一支。** 令 \(\lambda>0\) 为度量下的叉积因子。由 [DIRECTION (D1)–(D2)](DIRECTION.md)，对所有 \(E>E_0\) 都有
\[
 B_E-B_{E_0} I_E
   \succeq\frac{\lambda^{2/3}}{200}\sum_i\lambda_i I_E
   \succeq\frac{3\lambda^{2/3}}{400\,2^r} I_E .                     \tag{R6}
\]
   于是 \(\rho_\Phi>0\) 时，每条有序真实负对数相对真空的差都向下移动，幅度至少为 (R6) 右端乘 \(\kappa\varepsilon\rho_\Phi\) 再加 \(o(\kappa\varepsilon)\)。负号时方向反转。这里用整块矩阵序和极值原理，不需要分裂后的本征向量在两份作用间有固定对应。

结论针对固定慢簇和任意可识别的中心标号。没有把不同中心真空之间的微小差当作正慢激发。各向异性时 (R6) 处理每个激发相对真空，未对两个任意激发之间的单条隙差断言统一符号。
