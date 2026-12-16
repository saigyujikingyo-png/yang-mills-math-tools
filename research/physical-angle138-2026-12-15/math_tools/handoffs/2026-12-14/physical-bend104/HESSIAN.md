# 固定色通量下的矢量二次型

使用 [SLICE](SLICE.md) 的 \(D_z,H_z,W_z\)。将边 \(v_i(x)\) 记在起点，格域
\[
   \Omega_i=\{0,\ldots,R-1\}\ \text{沿 }i,\qquad
                     \{1,\ldots,R-1\}\ \text{沿其余各轴}.
\]
缺失的边变量为零。置 \(T_\mu v(x)=\operatorname{Ad}B_\mu(x)v(x+\mu)\)，\(D_\mu=T_\mu-I\)。将 \(B\) 的原公式暂延至无限格。作用在全体内边的分块标量算子记为
\[
 \mathcal L_z=\bigoplus_i L_z^i,\qquad
 \langle v_i,L_z^i v_i\rangle=\sum_{\mu\ne i}\|D_\mu v_i\|^2
                                  +\|D_i^*v_i\|_\Omega^2 .          \tag{29}
\]
其中第一和在整格对零延拓求和。末项在内点求和，等于沿 \(i\) 的近邻平方差，不计常值延至边界外的代价。因而每个 \(L_z^i\) 是沿 \(i\) 取 Neumann、其余三向取 Dirichlet 的标量联络 Laplace。\(D_z\) 则全取 Dirichlet。这些算子在零场最小特征值至少为 \(c/R^2\)，由任一 Dirichlet 轴的一维正弦基即可。对实场同一界也成立，由模长差不超过联络差。

## 1　四边面的左速度

用 \(b=z/R^2\) 为本页变量，在所有算子上以点表示对 \(b\) 的导数。只有一类面 \(p=(0,1;x)\) 的积 \(P=\exp(bc)\) 不同于一。记 \(J=\operatorname{ad}_c\)。在一般 \(ij\) 面的四个速度依实际顺序搬回起点，有
\[
     l=(v_i,\ T_i v_j,\ -\operatorname{Ad}P\, T_j v_i,\
                                   -\operatorname{Ad}P\, v_j).
\]
即沿 \(v\) 的测地线，面矩阵是 \(\prod_{r=1}^4\exp(t l_r)\,P\)。逆边的段落用经过该边后的前缀。对归一面价求两次导数得
\[
   -\operatorname{ReTr}\left[
       \left\{(\sum_r l_r)^2+\sum_{r<s}[l_r,l_s]\right\}P\right]/\dim\rho.
                                                                    \tag{30}
\]
若 \(P=1\)，只剩 \(|D_i v_j-D_j v_i|^2\)。在 \(01\) 面上，(30) 为该项加
\[
   -2b\langle D_i v_j-D_j v_i,J(T_jv_i+v_j)\rangle
       + b\left\langle c,\sum_{r<s}[\bar l_r,\bar l_s]\right\rangle
       +O(b^2)\sum_{r}|l_r|^2,                                    \tag{31}
\]
\(\bar l\) 表示仅去掉两个 \(\operatorname{Ad}P\)，仍保留 \(T_i,T_j\)。
实迹与 \((\sum l)^2\) 的线性接触项为零。余项是四个运输到该面起点的速度之间的二次型，在局部平行标架内各系数均 \(O(b^2)\)。求两次导数时各系数有常数上界，因 \(b^2\) 消去了运输本身的全部导数。

在全体内点加入 \(d_zd_z^*\)。展开平方，纯块为 (29)，对 \(i<j\) 混合项为
\[
       2\langle v_i,(D_i D_j^*-D_j^*D_i)v_j\rangle .
\]
确实混合乘积可在无限格求和。两个散度支撑相交处必为内点，两份旋度支撑相交处的面在盒内，因而无缺项。
仅 \(i=0,j=1\) 有
\[
       [T_0,T_1^*]=(e^{-bJ}-I)T_1^*T_0 .                            \tag{32}
\]
这里与 (31) 使用同一取向。

## 2　只需要两次导数的分解

将 (31) 去掉第一因子 \(b\) 的两项及 (32) 的 \(-J T_1^*T_0\) 代入混合项，作为 \(V_z\)。即
\[
   W_z=\mathcal L_z+b V_z+b^2 R_z,\qquad
   W_0=\mathcal L_0 .
\]
\(V_0,R_0\) 的行、列支撑和系数绝对值一致有界。\(V_z\) 内各次平行运输只过固定步。所有矩阵可按 \(e^{tJ}\) 逐顶点改框，\(J\) 与这些矩阵对易。求一指定行 \(x\) 与一相邻列 \(y\) 的迹配对时，把所有 \(B_1(u)\) 换成
\(\exp[b(u_0-x_0)c]\)，这是沿 1 轴的规变。在这一标架内
\((\dot V_0)_{xy}\) 一致有界；不在原来的坐标中逐项丢掉 \(O(R)\) 运输导数。

远离盒皮时，\(V_0\) 是有限平移和。在空间上作用于常向量 \(v\) 时，(31) 第一项为零，第二项为
\(2\langle c,[v_0,v_1]\rangle=-2\langle v_0,Jv_1\rangle\)。再加 (32) 贡献的相同一项，因而其零频矩阵为
\[
 \boxed{\quad
   V_*=\begin{pmatrix}0&-2J\\2J&0\end{pmatrix}\oplus0,\qquad
                           \operatorname{tr} V_*^2=8\kappa(c,c).
                                      \quad}                       \tag{33}
\]
这两项若少取一项，后面的负对数系数将落为四分之一。

## 3　精确算式

记 \(G_z=\mathcal L_z^{-1},\ G=G_0\)。直接在 \(b=0\) 微分，换回 \(z\)，有
\[
 \begin{split}
 \tfrac12(\log\det W_z)''-(\log\det D_z)''
   ={}&\tfrac12\sum_i(\log\det L_z^i)''-(\log\det D_z)''\\
     &+R^{-4}\left\{(\operatorname{Tr}G_z V_z)^{\displaystyle\cdot}\big|_0+
       \operatorname{Tr}G R_0-\tfrac12\operatorname{Tr}G V_0 G V_0\right\}.
 \end{split}                                                       \tag{34}
\]
点为对 \(b\) 的导数，双撇为对 \(z\) 的二次导数。\(W_0\) 的正下端同时说明 [SLICE (27)](SLICE.md) 所用的横截面非退化。
