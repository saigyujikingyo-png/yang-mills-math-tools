# 全支撑相里的紧壳检验

取同一十月构造，固定一个相或取混合表。全文取实欧氏坐标 \(0,1,2,3\)，重复指标求和。记 \(m_2\) 为正质量类时自旋二谱 \(d\sigma(s)\) 的 \(\sqrt s\) 支撑下端。[紫外式 (U3)](ULTRAVIOLET.md) 排除空支撑。后文若在单相排出 \(m_2<M\)，则由[完整平移荷到全谱的比较](../../../../scalar/shear_gap_transfer.md) 得物理全隙 \(\Delta\ge M/2\)。若先在混合表排出该开质量区间，则由[全支撑相核验](../../../../scalar/ward_shear_phase_audit.md) 得相同下界同时对每一相成立。用到的相依赖性只在固定 Schwartz 词上，[原件的连续性和积分分解](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L79) 足够。

## 用单个纯自旋二张量实施整个平移壳

取
\[
 B_{ab}=T_{ab}-\delta_{ab}\Theta/3,\qquad
 C_{jb|a}=\partial_j B_{ba}-\partial_b B_{ja}.
\]
这个旋度在[局域 Minkowski 荷](../../../../scalar/stress_rest_channels.md)中已用过。这里给出任意形状的欧氏壳。对 \(z\) 表示插入位置相对任一固定原点的坐标，令
\[
 G_{ja|b}=z_jT_{ab}-z_aT_{jb}-\delta_{jb}z_kT_{ak}+\delta_{ab}z_kT_{jk}
            -(\delta_{ab}z_j-\delta_{jb}z_a)\Theta/3.
\]
\(G_{ja|b}=-G_{aj|b}\)。直接用对称性和 \(\partial_a T_{ab}=0\) 得
\[
 \partial_a C_{jb|a}=0,\qquad
 \partial_jG_{ja|b}=2T_{ab}+z_j C_{jb|a}.                              \tag{S1}
\]
只在插入点避开全部原有槽时使用。故 [StressLaws.translation](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L72-L97) 中包住一个槽的平移壳精确等于
\[
 -\int \partial_a\chi(z)\,T_{ab}(z)\,d^4z
      =\tfrac12\int\partial_a\chi(z)\,z_j C_{jb|a}(z)\,d^4z .             \tag{S2}
\]
这里等式指与任意分离旁观者配对，\(\chi\) 为壳的平滑截断。反对称项只遇到 \(\partial_j\partial_a\chi\)，故完全消失，未假设任何接触项。对原混合表由 [Locals](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spec/Closed.lean#L33-L47) 给出，对每一相由 [Selection.Certificate](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L146) 给出。

## 对角总和及临界矩

固定整数 \(m\ge0\)，记 \(A=(\Delta_{\rm E})^m C\)，其中 \(\Delta_{\rm E}=\sum\partial_i^2\)。令 \(I=(j,b,a)\)，\(\varepsilon_I=(-1)^{\#\{I\text{ 中的 }0\}}\)，取全部有序指标。定义
\[
 W_m(t)=\sum_I\varepsilon_I\langle A_I(0)A_I(te_0)\rangle .
\]
真空常数、非零光锥及类时标量在 \(C\) 中消失。正质量壳上的 \(B\) 在标量通道与 \(p_ap_b\) 成正比，自旋二部分即原无迹极化。逐极化取镜范数后
\[
 W_m(t)=\int s^{2m}d\sigma(s)\int\frac{d^3p}{(2\pi)^3\,2E}
            e^{-tE}\left(20s+40|p|^2+\frac{16|p|^4}{s}\right),
 \qquad E^2=s+|p|^2.                                                     \tag{S3}
\]
为验系数，转到 \(p\) 沿 3 轴，记 \(v=|p|^2/s\)。静止归一是
\(P_{ij,kl}=\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}-2\delta_{ij}\delta_{kl}/3\)。
Lorentz 提升后，极化 \(e\) 的全部分量平方和对极化相加为 \(10+40v/3+16v^2/3\)，时间行平方和为 \(v(10+8v)/3\)。这是把第 3 方向欧氏长度平方由 1 改成 \(1+2v\) 的结果。守恒把欧氏行缩并换为 \(2E e_{0a}\)。于是旋度平方为前一个和乘 \(2s(1+2v)\)，再减后一个和乘 \(8E^2\)，得到 (S3)。

由 (S3) 有
\[
 \lim_{t\to\infty}-t^{-1}\log W_m(t)=m_2,\qquad
 -tW_m'(t)\ge2W_m(t),\qquad
 \sup_\xi\int_1^\infty t^{7+4m}W_{m,\xi}(t)\,dt<\infty.                 \tag{S4}
\]
第一式用正 Laplace 率。第二式把径向动量换成 \(E\)，相对于 \(E e^{-tE}dE\) 乘上 \(\mathbf1_{E\ge\sqrt s}\sqrt{1-s/E^2}\) 及另一个不减的正多项式，均值不降。第三式在 \(0<s\le1\) 将 \(t\) 积分下端换成 0，得 \(E^{-8-4m}\) 乘固定常数，再令 \(p=\sqrt s\,u\)，所剩无量纲积分收敛，幂恰为 \(s^{-2}\)。用 (U5) 及高质部分的较短正时间界即得。特别是对 \(R_j=2^jR_0\)、\(R_0\ge2\)，
\[
 \sup_\xi\sum_{j\ge0} R_j^{8+4m}W_{m,\xi}(R_j)<\infty .                 \tag{S5}
\]
这里没有交换对相取上确界与求和的次序。

## 真实紧球面三点

取端点 \(0,2Re_0\)，半径 \(R\)，\(n\in S^3\)，\(d=|2e_0-n|\)。令 \(H=T\) 或 \(H=C\)，分别定义
\[
 \begin{split}
 J_T(n)&=n_a\sum_I\varepsilon_I\langle A_I(0)T_{a0}(Rn)A_I(2Re_0)\rangle,\\
 J_C(n)&=n_a n_j\sum_I\varepsilon_I\langle A_I(0)C_{j0|a}(Rn)A_I(2Re_0)\rangle,\\
 M_H(R)&=\int_{S^3}\frac{|J_H(n)|}{W_m(R) W_m(Rd)}\,d\Omega(n).
 \end{split}                                                              \tag{S6}
\]
\(d\Omega\) 是面积测度。可将 \(T\) 扣去本读者的一点函数。球面取壳厚度趋零，整个过渡带与两点始终分离。(S2) 给
\[
 -W_m'(2R)=R^3\int J_T(n)d\Omega(n)=-\tfrac12 R^4\int J_C(n)d\Omega(n).
\]
由 (S4) 及 \(d\ge1\) 有
\[
 W_m(2R)\le R^4M_T(R) W_m(R)^2,\qquad
 W_m(2R)\le \tfrac12 R^5 M_C(R) W_m(R)^2 .                              \tag{S7}
\]
取绝对值在角积分内部，并用每条实距的两点作分母。没有把带符号的 Ward 恒等式直接当作三点上界。

## 可复用的定量反证

设 \(F>0\)，\(-\log F(t)/t\to\lambda\ge0\)，\(Y_j=R_j^p F(R_j)\) 可和，且
\(F(2R_j)\le R_j^a D_j F(R_j)^2\)。定义
\[
 B_j=\max(1,2^p D_j R_j^{a-p}),\qquad
 K_j=\exp\left(\sum_{\ell\ge0}2^{-\ell-1}\log B_{j+\ell}\right).
\]
允许 \(K_j=+\infty\)，约定其倒数为零。由 \(Y_{j+1}\le B_jY_j^2\) 迭代并取 \(2^n\) 次根，得
\[
 e^{-R_j\lambda}\le K_jY_j,\quad
 \lambda\ge \frac1{R_j}\log\frac1{K_jY_j},\qquad
 \lambda=0\ \Longrightarrow\ \sum_j K_j^{-1}\le\sum_jY_j<\infty.           \tag{S8}
\]
这允许稀疏坏尺度按对数几何权计费。在一次测量前须另有后续 \(K_j\) 的上界。有限多个尺度不能独自认证正隙。

取 \(w_j=(j+1)H_{j+1}\)，\(H_l=\sum_{r=1}^l1/r\)。两因子皆对数凹，故 \(\prod_{\ell\ge0}w_{j+\ell}^{2^{-\ell-1}}\le w_{j+1}\)，且 \(\sum w_j^{-1}=\infty\)。由 (S5)–(S8)，以下任一新增动力学估计即给 \(m_2>0\)
\[
 M_T(R_j)=O(R_j^{4+4m}w_j),\qquad
 M_C(R_j)=O(R_j^{3+4m}w_j).                                             \tag{S9}
\]
其中任一种即可，\(m=0\) 已足。若原相无隙，两种商对相应右端之比都必无界，且分别满足更强的 (S8)。这个判据使用[早先二点重叠论证](../../../../scalar/ward_overlap_tail.md)中的可和性思路。新增的是实际三点角函数、单张量任意形状欧氏壳、逐相临界矩与可容许坏尺度的定量条件。短距 OPE 给出的 (U1) 只适用 \(R\downarrow0\)，没有把它外推到 (S9)。
