# 原周期格的协变导数和行列式

这里给出后续压力估计的全部线性输入。四个格周期 \(l_j\) 满足 \(m\le l_j\le 2m,\ m\ge4\)，记 \(N=\prod_j l_j,\ \ell=\log(2m)\)。空间和时间方向同等处理。群 \(G\) 为固定紧矩阵 Lie 群，使用给定忠实酉表示，记 \(g=\dim G>0\)。内积为归一化实 Hilbert–Schmidt 内积。原连接 \(U\) 在每个正向链接取一个群元。原作用收每个几何面一次，
\[
     s(P)=1-\operatorname{ReTr}(P)/q=|I-P|^2/2,\qquad
                  F(U)_p=\log P_p(U)
\]
其中 \(q\) 是表示维数，\(F\) 只在每个面接近单位元时取局部逆。顶点、正边及正面上的 Lie 代数值数组分别记为 \(\mathcal V,\mathcal E,\mathcal F\)，使用无权计数范数。常数只依赖于固定群、表示及给定的格周期比。

## 1　精确的右端点形式

顶点移动用 \(h\cdot U_{xy}=h_x U_{xy}h_y^{-1}\)。在每条边用实际左乘速度 \(X_e=\dot U_e U_e^{-1}\)。定义
\[
 \begin{split}
   A_U\phi&=(\phi_x-\operatorname{Ad}U_{xy}\phi_y)_{xy},\\
   C_U X&=(\dot P_p P_p^{-1})_p,\qquad D_U X=(\dot F_p)_p,\qquad
   \Delta_U=A_U^*A_U .
 \end{split}
\]
所有 \(P_{ij}(x)\) 按 \(i,j,-i,-j\) 取向。令 \(T_i f(x)=\operatorname{Ad}(U_i(x)) f(x+\hat i)\)，\(T_i\) 为正交算子。则
\(\Delta_U=\sum_i(2I-T_i-T_i^*)\)。写 \(X_i=T_i v_i\)，即 \(v_i\) 按边的右端点记坐标。令 \(L_i=T_i^*-I\)，则
\[
    (T_i^* A_{U,i})\phi=L_i\phi,\qquad
   (T_i T_j)^*(C_U X)_{ij}=L_j v_i-L_i v_j .                         \tag{1}
\]
确实，左平凡化的面导数是
\(X_i+T_i X_j-\operatorname{Ad}P_{ij}(X_j+T_j X_i)\)。
用 \(\operatorname{Ad}P_{ij}\,T_j T_i=T_i T_j\) 得 (1)。这是在当前实际连接上的等式。

由此在上述边坐标中
\[
       C_U^*C_U+A_U A_U^*=\Delta_U^{\oplus4}+E_U .                 \tag{2}
\]
\(E_U\) 的四个方向对角块全为零。各非对角块为一项交换子 \(L_i L_j^*-L_j^* L_i\)，其每个局部矩阵非零块受相邻面 \(C|I-P|\) 控制，每行每列至多固定数目。特别 \(\|E_U\|_{\rm HS}\le C\|F\|_2\)，而任一边数组 \(v\) 满足
\[
         |\langle v,E_U v\rangle|\le C\|F\|_2\|v\|_4^2 .
\]
令 \(\operatorname{ad}_w u=[w,u]\)。由指数微分是等距变换的平均、原面共轭变换以及局部导数的有界性，
\[
 D_U^*D_U\succeq C_U^* C_U,\qquad
       (D_U A_U\phi)_p=[\phi_{x(p)},F_p],\qquad
 |((D_U-C_U)X)_p|\le C |F_p|\sum_{e\in p}|X_e| .                   \tag{3}
\]
最后的差在原左乘坐标中写出。若 \(B\) 为另一连接，\(U=e^Y B\) 逐边相乘，则 \(A_U-A_B,\ D_U-D_B\) 的每个局部系数分别受 \(C|Y_e|\)、\(C\sum_{e\in p}|Y_e|\) 控制，在所有相应面落在固定小邻域时成立。

## 2　标量核及四维平方和

令 \(\Delta\) 为普通实标量 Laplace 正算子，\(P_U=I-\Delta_U/16\)。它是停留概率 \(1/2\) 的最近邻随机游走对每步另作正交搬运。故 \(P_U\) 谱在 \([0,1]\)，且任一 \(j\ge0\) 的核块满足
\[
 \|(P_U^j)_{xy}\|_{\rm op}\le(P_{\rm sc}^j)_{xy},\qquad
                  (P_{\rm sc}^j)_{xx}\le C[(1+j)^{-2}+N^{-1}] .     \tag{4}
\]
第二式在四轴 Fourier 求和中用
\(1-4\sum\sin^2(p_i/2)/16\le e^{-c|p|^2}\)
即可。按非负级数同样得到 \(e^{-t\Delta_U}\) 的对角上端 \(C[(1+t)^{-2}+N^{-1}]\)。由 \(t=m^2\)，小于任意固定 \(C_0/m^2\) 的本征值总数至多常数 \(C(C_0)\)。再以 \(t=1/\lambda\) 估计谱投影的每点对角，按二进谱壳求和可得，若 \(P_{\ge}\) 是 \([c_0/m^2,\infty)\) 的谱投影，
\[
  \sup_x\|((\Delta_U+m^{-2})^{-1})_{xx}\|\le C,\qquad
   \sup_x\|((\Delta_U+m^{-2})^{-2})_{xx}\|\le C\ell .                \tag{5}
\]
两项也适用于 \(P_{\ge}(\Delta_U+\nu)^{-1}\) 和它的平方，只要 \(\nu\ge0\)。第一项意味着相应逆平方根的每一行二范数至多 \(C\)，第二项给逆矩阵的每一行二范数至多 \(C\sqrt\ell\)。以下固定有限维块的 Hilbert–Schmidt 范数与算子范数可换常数。

设
\[
 I_\infty=\int_{[-\pi,\pi]^4}
     \log\left(4\sum_{i=1}^4\sin^2(p_i/2)\right)\frac{d^4p}{(2\pi)^4}.
\]
对 \(\nu=m^{-4}\)，有
\[
 \log\det(\Delta_U+\nu I)\ge g\log\det(\Delta+\nu I),\qquad
       \log\det{}'\Delta=N I_\infty+2\log m+O(1).                  \tag{6}
\]
第一式按 [BLOCKS 第 3 节](../charge-pressure56/BLOCKS.md) 的闭路方法，在 \(16+\nu\) 提出后作绝对收敛的对数展开。每个非恒定项系数为负，而搬运闭路的迹至多为 \(g\)。第二式也可用同一游走验证。记 \(p_j(x)\) 为无限格停步游走的 \(j\) 步位移概率，\(p_j(0)\le C(1+j)^{-2}\) 由 Fourier 积分。先分成两段，各段的最大点概率至多 \(C(1+j)^{-2}\)。若总位移为 \(x\)，至少一段有某一指定坐标的绝对位移不小于 \(|x|_\infty/2\)，由独立有界步的指数矩优化得
\(p_j(x)\le C(1+j)^{-2}e^{-c|x|_\infty^2/j}\)。
对 \(1\le j\le m^2\)，求和非零周期像即得
\[
        0\le\operatorname{Tr}P_{\rm sc}^j-N p_j(0)
                              \le C N j^{-2} e^{-cm^2/j}.
\]
按 \(1/j\) 加权的右端之和为 \(O(1)\)。对 \(j>m^2\)，由 Fourier 谱去掉常模，
\(\operatorname{Tr}P_{\rm sc}^j-1\le C e^{-c j/m^2}\)，这一段 \(N p_j(0)\) 的加权和也有界。将
\(\log\det{}'\Delta=(N-1)\log16-\sum_{j\ge1}(\operatorname{Tr}P_{\rm sc}^j-1)/j\)
与 \(N I_\infty=N\log16-N\sum_{j\ge1}p_j(0)/j\) 相减，前段扣掉常模给 \(\sum_{j\le m^2}1/j=2\log m+O(1)\)。由 (5)，非零普通模补上 \(\nu\) 对数变化至多 \(C\nu N=O(1)\)，唯一零模补上 \(\nu\) 贡献 \(-4\log m\)。

## 3　实际连接的行列式下端

设 \(\sqrt\ell\|F(U)\|_2\le c\)，其中 \(c>0\) 足够小。若 \(W\subset\mathcal V\) 的余维至多某个固定常数，写 \(G_U=A_U|_W\)，则
\[
 \boxed{\quad
 \log\det(D_U^*D_U+G_U G_U^*+\nu I)
               \ge4\log\det(\Delta_U+\nu I)-C\ell .
       \quad}                                                       \tag{7}
\]
更精确地，右边损失可取 \(C\ell\|F\|_2^2+C\log m\)，最后一项只付有限个维数的舍弃。

先由 (3) 用 \(C_U\)，以完整 \(A_U\) 作比较。删去顶点余空间的项只改变固定秩，两端谱在 \([\nu,C]\)，按本征值交错，对数代价 \(O(\ell)\)。在 (2) 的右端点坐标，令 \(P\) 是四份 \(\Delta_U\) 的 \([m^{-2},\infty)\) 投影，\(H=(\Delta_U+\nu I)^{\oplus4}\)。在 \(H+E_U\) 中将 \(E_U\) 换为 \(P E_U P\) 也只改变固定秩。两者都以 \(\nu I\) 为下端，因为后一矩阵在 \(P\) 内是前者的压缩，在补空间为 \(H\)。

置 \(J=P H^{-1/2}\)。矩阵 \(J E_U J\) 的迹为零，因为 \(J\) 按方向分块，\(E_U\) 无方向对角块。并且
\[
                 \|J E_U J\|_{\rm HS}^2\le C\ell\|F\|_2^2 .          \tag{8}
\]
展开左边为 \(\operatorname{Tr} E_U J^2 E_U J^2\)。对 \(E_U\) 每个局部条目先取绝对值，两个 \(J^2\) 条目的乘积用平方和的一半控制，同时两个 \(E_U\) 条目的乘积也可用平方和的一半控制。每行列的非零 \(E_U\) 块数有固定上界。对固定的第一个块与其权重平方，剩下一个 \(J^2\) 条目的平方沿另一指标求和，由 (5) 至多 \(C\ell\)。另一块的项相同，给 (8)。取 \(c\) 足够小后谱范数至多 \(1/2\)。因此
\(\log\det(I+J E_U J)\ge -C\|J E_U J\|_{\rm HS}^2\)
由一阶迹消失得到，合并所有有限秩损失即证 (7)。

## 4　高模上的矩阵 Sobolev 界

以下也使用四维离散不等式
\[
 \|f\|_4\le C(\|A_U f\|_2+m^{-1}\|f\|_2),\quad
 \|X\|_4\le C(\|C_U X\|_2+\|A_U^* X\|_2+m^{-1}\|X\|_2)             \tag{9}
\]
第二式要求 \(\|F\|_2\) 足够小。第一式先用相邻模长之差至多相应协变差，把问题化为实标量。对非负函数 \(v\)，每个轴上的指定点值至多该线上均值加总变差，记这个只依三条横坐标的上端为 \(v_i\)。用逐坐标 Hölder 得
\(\sum_x\prod_i v_i(x_{\ne i})^{1/3}\le\prod_i(\sum_{x_{\ne i}}v_i)^{1/3}\)。
确实积分任一坐标时只有三项依赖该坐标，取三次 Hölder 后仍保持同样的三分之一次幂，依次积分即可。代入 \(v=|f|^3\)，用
\(\sum |d v|\le C\|f\|_4^2\|d|f|\|_2\) 和 \(\sum v\le\|f\|_4^2\|f\|_2\)，得到第一式。第二式在右端点坐标逐方向用第一式，按 (2) 的二次型估计吸收 \(C\|F\|_2\|X\|_4^2\) 即得。
