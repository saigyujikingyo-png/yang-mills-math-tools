# 从一列的伸缩导数到有理矩

记 \(Y\) 为 [VIRIAL](VIRIAL.md) 的单位叉积坐标，\(\zeta=7/2,\ Z=\sqrt\zeta\,Y\)。在本页定义
\[
 A=Z^{\mathsf T}Z,\quad C=\operatorname{adj} A,\quad
 s=\operatorname{tr}A,\quad q=\operatorname{tr}C,\quad d=\det A.
\]
用下标 0 表去迹。写 \(U=A_0,V=C_0\)，试探波为
\[
 e^{-s/4}F,\qquad F=P(s,q,d)U+R(s,q,d)V.                              \tag{A1}
\]
标量情形只有 \(P\)。所有积分变为标准九维 Gaussian 平均，标量和张量内积按 [第 72 轮 (19)–(24)](../small-numeric72/MOMENTS.md)。特别是张量的存储范数平方 \(N=3\mathbb E\operatorname{tr}F^2\)，单位方向 \(\operatorname{tr}(W F)\) 的平方范数为 \(N/15\)。列伸缩 \(D_i=y_i\cdot\nabla_{y_i}\) 对 \(Z\) 的共同缩放不变。

## 1　一阶导数直接求平方

对单位列方向 \(u\) 令 \(P_u=uu^{\mathsf T},\ J=P_u-I/3\)。沿 \(Z\mapsto Z\exp(tP_u)\) 的导数记 \(D_u\)。定义
\[
 a=u^{\mathsf T}Au,\quad c=u^{\mathsf T}Cu,\quad
 T_A=(P_u A+A P_u)_0,\quad T_C=(P_u C+C P_u)_0 .
\]
直接微分得
\[
 (D_u s,D_u q,D_u d,D_u a,D_u c)=(2a,2(q-c),2d,2a,0),\qquad
 D_u U=T_A,\quad D_u V=2V-T_C.                                       \tag{A2}
\]
对标量系数 \(P\) 定义
\[
 \mathcal D P=4aP_s+4(q-c)P_q+4dP_d+4aP_a-aP
            =2e^{s/4}D_u(e^{-s/4}P).
\]
初始系数不依赖 \(a,c\)，二次作用时需保留 \(P_a\)。于是
\(B=2e^{s/4}D_u(e^{-s/4}F)\) 在下列八个矩阵上的系数为
\[
\begin{array}{c|c}
 \text{矩阵}&\text{系数}\\ \hline
 U,\ V &4(qP_q+dP_d),\quad4(qR_q+dR_d+R)\\
 aU,\ aV&4P_s-P,\quad4R_s-R\\
 cU,\ cV&-4P_q,\quad-4R_q\\
 T_A,\ T_C&2P,\quad-2R .
\end{array}                                                         \tag{A3}
\]

将坐标轴旋转成 Haar 正交标架。因原测度不变，三项 \(D_i\) 求和可按第一轴 \(u\) 的均匀平均乘 3。给定 \(u\)，每个余轴 \(v\) 在正交补的单位圆上边缘均匀。记 \(\mathsf P_E\) 为该标架的对角投影。由二维四阶球矩
\[
 \mathbb E(\mathsf P_E B\mid u)=
    \tfrac12 B-\tfrac12(P_uB+BP_u)+\tfrac74 gP_u-\tfrac14g I,
 \qquad g=u^{\mathsf T}Bu .                                         \tag{A4}
\]
确实，记 \(D=I-P_u\)，另两根轴的总贡献为
\((\operatorname{tr}(DB)D+2DBD)/4\)，还要加 \(gP_u\)。
令
\[
 B_E^2=\tfrac12\operatorname{tr}B^2-|Bu|^2+\tfrac74 g^2,\qquad
 B_T^2=\operatorname{tr}B^2-B_E^2 .
\]
分别除以两个子空间的维数并用 (V4) 的归一，得到
\[
 \mathcal D_E(w)=\frac{45}{8N}\mathbb E B_E^2,\qquad
 \mathcal D_T(w)=\frac{45}{12N}\mathbb E B_T^2 .                      \tag{A5}
\]
其中已计入 (A3) 额外的二倍。

[sphere.py](sphere.py) 在 \(A\) 的本征坐标中用 (A3) 八个矩阵的三倍计算 (A5) 的双线性核。对角元是 \(t_i=u_i^2\) 的多项式，非对角元去掉 \(u_i u_j\) 也如此。所需矩为
\[
 \mathbb E_u\prod_i t_i^{n_i}
  =\frac{\prod_i(2n_i-1)!!}{(2\sum_i n_i+1)!!},\qquad \sum n_i\le4.    \tag{A6}
\]
由三维标准 Gaussian 的半径和方向分离即得。以 945 清分母，另乘 \(9\cdot4\) 计入矩阵三倍和 (A4) 的分母。对 \(A\) 的三个特征值的对称多项式，用字典序首项 \(x_1^i x_2^j x_3^k\) 逐次扣去 \(s^{i-j} q^{j-k}d^k\) 的相应倍数。全部结果成为 \((s,q,d)\) 的多项式，余下矩由 [moments.py](moments.py) 与第 72 轮的递推精确计算。

## 2　有符号差算子的直接作用

(V8) 需要作用到波上的算子。对任意等变张量场，先在每个分量上用 \(D_u^*D_u=-D_u^2-3D_u\)，再将结果按群平均压回等变子空间。由 (A4) 与 (V5)，
\[
 \mathcal K=\mathbb E_u\, H_u D_u^*D_u,\qquad
 H_u B=\tfrac52 B-\tfrac{25}4\mathbb E(\mathsf P_E B\mid u).
                                                                         \tag{A7}
\]
这是在等变向量与测试向量之间的矩阵元恒等式。可以先固定标架分部积分，因为该方向的对角投影与列伸缩导数对易。再变换标架并用 (A4)，绝不对已经选取的单一 \(W\) 作独立旋转平均。

\(H_u\) 对 \(u\) 的零、二阶球矩全消。逐项代入 (A4)、(A6) 得
\(\mathbb E H_u M=\mathbb E H_u(u_j u_k M)=0\) 对任意固定对称无迹 \(M\) 成立。具体地，\(\mathbb E H_u(\cdot)\) 对固定 \(M\) 的零次平均由对角子空间维数比例 \(2/5\) 得出。二次平均可先对任意对称矩阵 \(S\) 求
\(\mathbb E (u^{\mathsf T}Su)\mathsf P_E M\)。对标架三轴对称求和，\(\mathsf P_E M\) 在置换下不变，所得恰为 \((\operatorname{tr}S)/3\) 倍其零次平均。

写符号 \(\alpha=2\partial_s-1/2,\ \beta_0=-2\partial_q,\ L=a\alpha+c\beta_0\)。在 \(L^2\) 中暂把 \(a,c\) 当常数。由
\[
 D_u^2 U=T_A+2aJ,\qquad D_u^2 V=4V-3T_C+2cJ
\]
和零、二阶消去，留在 (A7) 的正是
\[
 e^{s/4}\mathcal K(e^{-s/4}F)=
 -\mathbb E_u H_u\big[
 (L^2P)U+(L^2R)V+2(LP)T_A-2(LR)T_C+2(aP+cR)J\big].                   \tag{A8}
\]
末项贡献恰为 \(F\)，因为 \(H_u J=-15J/4,\ \mathbb E aJ=2U/15,\ \mathbb E cJ=2V/15\)。

[signed.py](signed.py) 在 \(A\) 的对角坐标上按 (A6) 计算其余五种系数映射。平均后非对角元由符号反射消去。设输出为 \(\operatorname{diag}(z_i)\)，特征值为 \(x_i\)，令
\[
 G_{ij}=(z_i-z_j)/(x_i-x_j),\quad
 b=(G_{12}-G_{23})/(x_1-x_3),\quad a_0=G_{12}+x_3 b .
\]
程序按多项式精确除尽并验证 \(z=a_0 U+bV\) 的系数为对称多项式。此处不需要除以任意样本的特征值间距。两条路径的 (V5) 差在整个 972 项试探波上用整数核对成同一分数。

## 3　旋转平均项

\(\mathcal L=3\mathbb E_u D_u^*D_u\)。在 (A1) 上，先舍去公共高斯因子。将结果乘 \(-4/3\)，对下列多项式取球平均
\[
 \begin{split}
 &(\mathcal D^2+6\mathcal D)P\,U+
           (4\mathcal D+16)P\,T_A+8aP J\\
 &+(\mathcal D^2+14\mathcal D+40)R\,V+
           (-4\mathcal D-24)R\,T_C+8cR J .
 \end{split}                                                        \tag{A9}
\]
对标量波只保留 \((\mathcal D^2+6\mathcal D)P\)。公式由两次 (A2) 展开。平均表直接来自 (A6)，例如
\[
 \begin{split}
 15\mathbb E(a^2,ac,c^2)&=(3s^2-4q,sq+6d,3q^2-4sd),\\
 15\mathbb E(aT_A,cT_A)&=(6sU+4V,2qU),\\
 15\mathbb E(aT_C,cT_C)&=(2sV,6qV+4dU).
 \end{split}
\]
[isotropic.py](isotropic.py) 按此实现，再与 (A5) 的 \(2:3\) 加权平均作精确分数比较。[cartesian.py](cartesian.py) 用九个原始矩阵元各自的一维 Gaussian 矩，对低阶标量和张量多项式独立核对 (A5)、(A8)、(A9)、[四次列矩](FOURTH.md)、(V2) 以及两类分量的等范数。对 (V2) 特意使用非本征试探，检验左边没有作为零丢掉。

## 4　数据布局

主波和所有辅助波沿用 [第 72 轮单项式顺序](../small-numeric72/MOMENTS.md)。辅助文件只存整数系数，每项一行，标量使用原 ground 的范数归一，张量使用原 tensor 的范数归一。程序将 (A8)、(A9) 的算子作用统一放大为整数，公因子为
\(4\cdot3\cdot16\cdot945\)。[dual.py](dual.py) 在有限阶基中近似求解
\((h-m+ww^*)T=(O-p)w\)。三阶张量两份截断度数均为 44，标量为 32，四阶张量为 40。载入后直接验 (V8) 下的残差和配对，包含全部高次余项。辅助矩阵的求逆精度没有进入论证。
