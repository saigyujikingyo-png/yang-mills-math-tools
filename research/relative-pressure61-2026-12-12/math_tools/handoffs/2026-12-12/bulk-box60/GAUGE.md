# 小连接的内在 Coulomb 规、核导数与分区对齐

本页给 [CUTOFF](CUTOFF.md) 使用的确定性引理。取 [PROJECTION](PROJECTION.md) 的自由盒 \(D\)，边长 \(n\asymp R\)。群 \(G\subset U(q)\) 为固定紧连通矩阵群，投影 \(\Pi\) 及矩阵范数沿用 [SHELL](../bulk-soft59/SHELL.md)。对原连接 \(U\)，任意框架 \(W\) 下
\[
         V_e=W_xU_eW_y^{-1},\quad
         A_e=\Pi(V_e-I),\quad F_f=\Pi(P_f(V)-I),\qquad e=(x,y).
\]
\(P_f(V)\) 为有向正面乘积。本页的 \(a\) 表小角上端，与物理格距无关。使用 \(a R\log^2(2R)\ll1\) 且 \(R\ge2\)，所有常数可依 \(D\) 的固定边长倍数。

## 1　存在与唯一性

记 \(G_0=(d_0^*d_0)^\dagger\) 为自由盒顶点零均值逆。其核满足
\[
 \begin{split}
    |(G_0d_0^*)_{ve}|&\le C U_3(v-e),\\
    |(d_0 G_0d_0^*)_{e'e}|&\le C U_4(e'-e).
 \end{split}                                                       \tag{162}
\]
第一行的核在输入边沿任意轴平移一格时的差分也为 \(O(U_4)\)，前提是两条输入边都在盒内。由 [PROJECTION §1](PROJECTION.md) 的奇偶延拓，分别在输出或输入多作一次差分即可。输入边平移时，各像位置也只动一格，符号不变。以下记 \(\ell=\log(2R)\)，顶点函数取
\[
         \|\varphi\|_*=\max(R^{-1}\|\varphi\|_\infty,
                                      \|d_0\varphi\|_\infty).
\]
由 (162)，\(G_0d_0^*\) 从边一致范数到此范数的算子上端为 \(C\ell\)。

若已存在框架 \(W^0\) 使 \(\max |V^0_e-I|\le a_0\le a\)，则可取 \(W_x=e^{\varphi_x} W^0_x\) 达到
\[
      d_0^* A=0,\qquad \|\varphi\|_*\le C a_0\ell,\qquad
                   \max|V_e-I|\le C a_0\ell .                     \tag{163}
\]
在所有满足 \(d_0^* A=0,\ \max|V_e-I|<a\) 的框架中，若存在则唯一至一个整体左乘。

证明写
\[
 \Pi(e^{\varphi_x}V^0_e e^{-\varphi_y}-I)
       =A^0_e-(d_0\varphi)_e+\mathcal R_e(\varphi).
\]
当 \(R\|\varphi\|_*,R\|\psi\|_*\le c\) 时，
\[
 \begin{split}
  \|\mathcal R(\varphi)\|_\infty
       &\le C\|\varphi\|_\infty(a_0+\|d_0\varphi\|_\infty),\\
  \|\mathcal R(\varphi)-\mathcal R(\psi)\|_\infty
       &\le C R(a_0+\|\varphi\|_*+\|\psi\|_*)\|\varphi-\psi\|_* .
 \end{split}                                                       \tag{164}
\]
可将 \(V^0_e-I\) 的贡献单列。在其余项中以 \(\varphi_x\) 和 \(\varphi_y-\varphi_x\) 为两个独立参数，余项在第二参数为零时恒为零，在联合原点的一阶微分也为零。沿第二参数积分并用有界二阶导数即得。于是零均值球上的映射
\(\varphi\mapsto G_0d_0^*(A^0+\mathcal R(\varphi))\)
在半径 \(C a_0\ell\) 内是自映射和严格压缩，给 (163)。最后的整边界用
\(\|e^X e^{-Y}-I\|\le C\|X-Y\|\)。

若有两个小 Coulomb 框架，彼此的相对旋转在每边的增量至多 \(Ca\)。先用常量旋转使某一顶点相等，则其余顶点的相对旋转距一至多 \(C R a\)。取 Lie 对数 \(\varphi\)，有 \(\|\varphi\|_*\le C a\)。以第一框架为初值，第二框架的方程给
\(\varphi-\operatorname{mean}\varphi=G_0d_0^*\mathcal R(\varphi)\)。
右侧的 \(\mathcal R\) 可减去常量输入 \(\mathcal R(\operatorname{mean}\varphi)\)，因为整体共轭保持 Coulomb 条件。用 (164) 得 \(\varphi\) 为常量，故唯一。

## 2　平滑选择与导数的颜色结构

令 \(\Omega_a\) 为存在满足上节严格不等式的小 Coulomb 框架的原边表集合。指定某个盒内顶点 \(z\)，在此开集取 \(W_z=I\)。该框架光滑。可从一个已选好的小框架出发，对附近原边表沿 (164) 的方程用隐函数定理，再用整体左乘恢复 \(W_z=I\)。具体地，零均值未知量的方程在零的小邻域的线性化与恒等之差至多 \(C R a\ell<1\)，故可逆。唯一性使邻域上的这些选择一致。

对原边 \(i\) 从起点 \(s_i\) 左乘单位颜色 \(D\)，以 \(\partial_i\) 表此导数，置
\[
       T_i=\operatorname{Ad}_{W_{s_i}}D,\qquad
                         \xi_v=(\partial_i W_v)W_v^{-1}.
\]
\(i\) 也可包含所选颜色的编号。存在确定实标量 \(c_{vi}\)，\(|c_{vi}|\le C U_3(v-i)\)，以及余项 \(E_{vi}\)，满足
\[
      \xi_v=(c_{vi}-c_{zi})T_i+E_{vi}-E_{zi},\qquad
                         |E_{vi}|\le C a U_2(v-i).                \tag{165}
\]
为证明，先用零均值代表 \(\xi^0\) 代替 \(\xi\)。整体常量改变引起的 \(\partial_i A\) 为与 \(A_e\) 的交换子，取 \(d_0^*\) 为零。按
\[
     \partial_i V_e=({\bf1}_{e=i}T_i+\xi_x)V_e-V_e\xi_y
\]
及 \(d_0^*\partial_i A=0\)，得到精确方程
\[
  \xi^0=G_0d_0^*({\bf1}_{e=i}T_i+J_i+\mathcal L\xi^0),\quad
        |(J_i)_e|\le C a{\bf1}_{e=i},\qquad
        |(\mathcal L u)_e|\le C a(|u_x|+|u_y|).
\]
这里 \(J_i\) 来自 \(T_i(V_e-I)\)，\(\mathcal L\) 来自左右旋转乘以 \(V_e-I\)，均取 Lie 投影。置 \(c_{vi}=(G_0d_0^*)_{vi}\)。用四维求和
\(U_3*U_3\le C U_2\) 及 \(U_3*U_2\le CR U_2\)（在固定倍 \(R\) 的盒内），对 \(\xi^0-c_{\cdot i}T_i\) 以 \(U_2(\cdot-i)\) 除后取上确界。第一项和 \(c_{\cdot i}T_i\) 插入 \(\mathcal L\) 的项费用 \(Ca\)，其余项的系数 \(CaR<1/2\)，得 (165)。该式选取整体常量使 \(\xi_z=0\)。

特别地，\(\partial_i V_e\) 等于 \(b_{ei}T_i\) 加余项，其中 \(|b_{ei}|\le C U_3(e-i)\)，余项至多
\[
              C a[U_2(e-i)+U_3(z-i)].                             \tag{166}
\]
前式由 (165) 中相同的 \(c_{zi},E_{zi}\) 在差分相消，乘 \(V_e-I\) 的部分再用 \(a U_2\le C U_3\) 得到。该上界也适用于任一面前缀乘积的左平凡化导数，\(e\) 换成面基点。前缀至多四条有向边，每次伴随变换与恒等的差至多 \(Ca\)。

可在原格上使用光滑截断
\[
    \tau=\prod_{e\in D}\zeta(|V_e-I|^2/a^2)\quad\text{在 }\Omega_a,
               \qquad \tau=0\quad\text{在其余位置}.                \tag{167}
\]
取 \(\zeta=1\) 于 \([0,1/4]\)，在 \([9/16,\infty)\) 为零，值域 \([0,1]\)。支撑的闭包在 \(\Omega_a\) 内，因为有界盒的群值框架可逐顶点取收敛子列，极限仍满足 \(|V_e-I|\le3a/4\)。故乘 \(\tau\) 的光滑量可延零。由 (165)–(166)，截断的一阶导数至多 \(C R^4/a\)。这些结论不需要对随机取得的初始框架求导。

## 3　由小盒连接得到大盒初值

假设有 \(2\le r\le R\) 及 \(a_r>0\)。大盒的一棵固定坐标轴树的框架记 \(P_x\)，假设沿每条轴向直段 \(\gamma:x\to y\) 有
\[
               |P_x U_\gamma P_y^{-1}-I|\le \sigma_0,\qquad
                       r a_r\le C\sigma_0,\qquad \sigma_0\ll1 .     \tag{168}
\]
再假设在覆盖大盒的半宽 \(4r\) 小盒中各有一个框架 \(W^j\) 使其所有链接距一至多 \(a_r\)。小盒可越过大盒边界，只在其与大盒的交中使用，中心 \(o_j\) 在大盒内。取每个坐标上间隔至多 \(r\) 的网点，末段可并为间隔至多 \(2r\)，保持 \(r\) 的固定倍数下界，取直积。以半宽 \(3r\) 的帐篷函数平移后除以其和，得一致有限重叠的权重 \(\lambda_j\)，和为一，邻差至多 \(C/r\)，在相邻端点有一端非零的项均在对应小盒中可读。常数倍的固定小半径同样适用。

先按整体左乘使 \(W^j_{o_j}=P_{o_j}\)。从 \(o_j\) 到覆盖区域每一点可取至多四条轴段、总长至多 \(16r\) 的路，故
\(|W_x^j-P_x|\le C\sigma_0\)，由 (168) 和小盒框架的边上端得到。令 \(Z_x=\sum_j \lambda_j(x) W_x^j\)。对正边 \(e=(x,y)\)，
\[
   Z_xU_e-Z_y
      =\sum_j\lambda_j(x)(W_x^j U_e-W_y^j)
          +\sum_j(\lambda_j(x)-\lambda_j(y))(W_y^j-P_y).
\]
在每边上其模至多 \(C(a_r+\sigma_0/r)\)。取 \(W_x^0\) 为 \(Z_x\) 在环境矩阵空间到 \(G\) 的局部最近点投影。此投影在紧光滑嵌入子流形的一致管状邻域内光滑，左右乘群元均等变，因为环境范数双侧不变。也可在单位元图上用法向量与切空间的直和及逆函数定理构造该邻域，紧性使远处群点不参与极小。由投影的局部 Lipschitz 性得到
\[
         \max_e |V^0_e-I|\le C(a_r+\sigma_0/r)=:a_0,\qquad
                           |W^0_x-P_x|\le C\sigma_0 .              \tag{169}
\]
这些框架只用于证明一个开集的大概率性，不需选出随原边可测的分区或极小化分支。

## 4　Coulomb 变换保留轴向部分和

在 (168)–(169) 下，假设 \(a_0\le a\)，\(R^2 a^2\le C\sigma_0\)，且 \(a R\ell^2\ll1\)。初值在每段的乘积距一至多 \(C\sigma_0\)，因端点框架与大树相近。故其 \(A^0\) 的任一轴向部分和至多 \(C(\sigma_0+R^2 a_0^2)\le C'\sigma_0\)，将矩阵乘积逐项望远镜再用前缀增量的粗上端即可。

由 (162) 对 \(G_0d_0^* A^0\) 作沿输入边方向的 Abel 求和。在距输出顶点 \(l\) 的二进环上，每线核的总变差加端值至多 \(C l^{-3}\)，涉及 \(C l^3\) 条线。环截断的差分 \(O(1/l)\)，截到盒端点只增加核端值。得
\(\|G_0d_0^* A^0\|_\infty\le C\ell\sigma_0\)。将此式代回 (163) 的零均值方程并用 (164)，
\[
                 \|\varphi\|_\infty
          \le C\ell \sigma_0+C R a_0\ell\|\varphi\|_\infty
          \le C'\ell \sigma_0 .
\]
最后一个不等式表示已吸收小系数项。于是 Coulomb 框架与大树仍只相差 \(C\ell\sigma_0\) 和一个整体左乘。对 \(\max|V_e-I|\le a\) 的此框架，所有轴段有
\[
                   \left|\sum_{\gamma} A_e\right|
                                  \le C\ell\sigma_0 .              \tag{170}
\]
证明再次用轴段有序积及 \(O(R^2a^2)\) 的加性和误差。整体旋转只共轭这些矩阵，不影响模。实际使用时 (163) 的 \(Ca_0\ell<a/2\)，所以 (167) 恒为一且 (170) 对锚定框架成立。
