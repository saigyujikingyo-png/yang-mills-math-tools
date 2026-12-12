# 四阶共同有限项的三维散度与四轴配平

固定第 73 轮的度量、紧连通单群、忠实酉表示、原 Wilson 各向同性转移和立方空间，\(C=C_{\rm Ad}\)，
\(R=t_\rho/d\)，\(d=\dim G\)，
\(t_\rho=\operatorname{ReTr}_\rho[(-\sum_a T_a^2)^2]/\dim_{\mathbb C}\rho\)，生成元取该度量下正交归一基。令 \(V_4^{\rm sym}\) 表示常边共线结果按**完全对称四色伴随迹**的延拓，取全部非零动量。写剩余势为 \(z_{ij}|[x_i,x_j]|^2\)，其中 \(i<j\)。单向动能 \(K_i=-\Delta_{x_i}/2\)，对应的矩阵系数为 \(A_i\)。所有格和下文都按 \(V=L^3\) 除过。四阶所需的同一线性组合为
\[
              W_{ij}=A_i+A_j+2z_{ij}.
\]
在立方盒三个数都相同。这样合并的原因是
\([K_i]_E=\sum_{j\ne i}[Q_{ij}]_E,\ Q_{ij}=|[x_i,x_j]|^2/2\)，由单轴伸缩对易子给出，下标 \(E\) 指在同一 \(H\) 本征空间内取全矩阵。特别有 \([\sum_{i<j}Q_{ij}]_E=E I_E/3\)。

## 1　恒等式与约定

记原频率和两个标量常数为
\[
\begin{gathered}
     a_i=2-2\cos p_i,\quad r=a_1+a_2+a_3,\quad
       g(r)=[r(r+4)]^{-1/2},\qquad
     \langle f\rangle_L=\frac1V\sum_{p\ne0} f(p),\\
     Z_0=\int_{\mathbb T^4}\frac{d^4p}{(2\pi)^4(r+a_0)},\qquad
     {\cal E}=\lim_{L\to\infty}
       \left(\langle -g'(r)\rangle_L-\frac{\log L}{8\pi^2}\right).
\end{gathered}
\]
三维格和取 \(p_i=2\pi m_i/L\)，而 \(a_0=2-2\cos p_0\) 只用于把三维积分补成四维。\({\cal E}\) 存在由 [第 73 轮 (21)](../spatial-anisotropy73/FINITE.md)，本轮另给无奇性数值公式。结论为
\[
 \boxed{\quad
   W_*=\lim_{L\to\infty}\left(W_{ij}-\frac{11C}{24\pi^2}\log L\right)
      =\frac R4+C\left(\frac5{36}Z_0-\frac1{16}+\frac{11}3{\cal E}\right).
 \quad}                                                             \tag{1}
\]
它是**对称伴随迹约定**的有限项。对 \(SU(2)\) 改用单列半径的多项式作延拓，会在此数之外出现确定的形状换基项。

写 \(c_i=\cos p_i,\ s_i=\sin p_i,\ S=\sum s_i^2\)，
\(M_i=(1-a_i/r)(1/12+(1-a_i/4)/r)\)，
\(u_i=\langle (1-a_i/r)r g\rangle_L\)。按 [第 73 轮 (22)](../spatial-anisotropy73/FINITE.md) 的电项，
\[
 \begin{split}
  A_i=\frac R2(1-u_i)-\frac C8+\frac C{12}u_i+
       C\left\langle(r+2)g
                 \left(\frac{M_i}2-4s_i^2 g^4\right)\right\rangle_L .
 \end{split}                                                        \tag{2}
\]
按本轮非交换磁 Hessian 的原格推导，先对独立方向反射平均，\(z_{ij}\) 是下式的格和，
\[
\begin{split}
  &C\left(g' c_i c_j/6+g''(s_i^2 c_j+s_j^2 c_i)/3\right)
        -\frac g4[R(a_i+a_j)+C(c_i+c_j)]\\
  &\quad+Cg'\left(-\frac{s_i^2+s_j^2}4
                    +\frac{(4-a_i)(4-a_j)}8\right)
       + Cg(M_i+M_j)\\
  &\quad-\frac C2\left((c_i+c_j)g/r
                       +2(s_i^2+s_j^2)(g'/r-g/r^2)\right).
\end{split}                                                         \tag{3}
\]
(1) 只需要对 (2)、(3) 作严格的代数运算、Riemann 求和及可积函数换轴，无外部耦合常数输入。这里的 \(A_i,z_{ij}\) 尚未扣除对数。原四阶另有 \(-\nabla Q\cdot\nabla V_2/(12V)\) 和两种慢回返，它们按第 73 轮另行处理。

## 2　散度先合并再积分

令横线表三个单轴或三个无序轴对上的均值。立方格先在求和号内作此平均。比例为 \(R\) 的总项恰为 \(R(1-\langle rg\rangle_L)\)。比例为 \(C\) 的项，除去常数 \(-1/4\)，以 \(f\) 表其被加数。以下所有恒等式对 \(p\ne0\) 逐点成立。定义 \(U=(U_i)\)，
\[
 U_i=\frac19 s_i\sum_{j\ne i} c_j g'
            +s_i\left(\frac49g^3+\frac1{18}g\right).
\]
则
\[
         f=\operatorname{div}U
             +\left(\frac r4+\frac{13}{18}\right)g
             -\frac{14}3 r g^3-\frac{11}3 g'.                      \tag{4}
\]
为核对系数，第一项散度恰减去 (3) 的 \(g''\) 部分，同时从 \(g'\) 再减 \(2\overline{c_i c_j}/3\)。利用
\[
 \bar M=\frac1r-\frac1{36}-\frac S{3r^2},\quad
     \overline{c_i c_j}=1-\frac r3+\frac{r^2-4r+4S}{24},
 \quad \overline{(4-a_i)(4-a_j)}=16-\frac{8r}3+\frac{r^2-4r+4S}6 ,
\]
余下恰为
\[
  (r/4+1/6+4/r)g+(11/3-2r/3+r^2/36)g'
  + S\left[-(r+2)g/(3r^2)-8(r+2)g^5/3-2g'/9-4g'/(3r)\right].
\]
括号等于 \(2(4g^3/9+g/18)'\)，因为 \(g'=-(r+2)g^3\)。再减去 \((3-r/2)(4g^3/9+g/18)\) 即得 (4)。

在原点附近第一项向量含 \(-p_i/(18|p|^3)\)，第二项恰含 \(+p_i/(18|p|^3)\)。**两项的内边界费用分别不为零。** 相加后 \(U=O(1)\)，\(\nabla U=O(|p|^{-1})\)，由 \(r=|p|^2+O(|p|^4)\) 及其导数展开即得。因此散度项除去零点的格均趋于连续积分，积分本身为零。没有对未经配平的奇性作分部积分，也没有声称有限格上普通导数之和为零。

## 3　原时间方向

令四维动量和 \(D=r+a_0\)。直接积分 \(p_0\) 给 \(\int D^{-1}dp_0/(2\pi)=g\)，\(\int D^{-2}dp_0/(2\pi)=-g'\)。故连续三维平均有
\[
        \int g=Z_0,\qquad \int rg=\frac34,\qquad
        \int rg^3=\frac12\int(g+rg')=
                      \frac12\int_{\mathbb T^4}\frac{a_0}{D^2}=\frac{Z_0}8 .
\]
每个积分取其环面概率体积。最后两个等式使用四个轴相同的真实裸色散关系，离散空间、连续时间的 Hamiltonian 不能沿用这一步。代 (4) 后，
\[
 -\tfrac14+\tfrac3{16}=-\tfrac1{16},\qquad
 \tfrac{13}{18}-\tfrac{14}{24}=\tfrac5{36}.
\]
余下只有 \(-g'\) 对数项，证得 (1)。
