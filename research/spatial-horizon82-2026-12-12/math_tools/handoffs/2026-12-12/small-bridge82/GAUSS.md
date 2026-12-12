# 一步原核的动心振子上端

用 [TRANSFER (1002)–(1003)](../small-flat71/TRANSFER.md) 的固定紧连通群 \(G\)、固定忠实酉表示及归一实内积，李代数非阿贝尔简单。\(h=\beta^{-1/2}\)，\(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_i L_i\)，\(N=3V\dim G\)，\(r=h^{2/3}\)。\(P_*\) 表 \(L,1+|\log h|\) 的固定正多项式，可逐处增大。\(O_*\) 允许乘此类多项式。实边表空间 \(\mathcal X=G^{3V}\) 用积 Riemann 距离 \(d_E\)，等距嵌入的弦长写作 \(|X-Y|\)。

令 \(p(X)=(P_f(X)-I)_f\)，\(S(X)=|p(X)|^2/2\)，\(J_X\) 为 \(p(e^xX)\) 在零点的微分。定义
\[
 F(X)=\tfrac12\operatorname{Tr}\omega(J_X^*J_X),\quad
 \omega(u)=2\operatorname{arsinh}(\sqrt u/2),\qquad
 \eta(X)=d_E(X,\mathcal F),\qquad
 U(X)=F(X)-F_0+\frac{c_0}{Vh^2}\eta(X)^4 ,
\]
其中 \(\mathcal F=\{p=0\}\)，\(c_0>0\) 是充分小的固定常数。
由 [BLOCK (B2)](../small-bridge76/BLOCK.md)，
\(|F(X)-F(Y)|\le C\sqrt N\,|X-Y|\)，**仅在平坦表上**用
\(F(X)-F_0=D(X)=\operatorname{Tr}\omega(\Delta_X)-F_0\)。
\(F,\eta,U\) 在站点规变与中心末缝下均不变。面乘积在规变下被面起点共轭，左指数坐标在边起点作伴随变换，这些都是正交变换。

用 \(B_\beta\) 表逐根电归一、未投影的原核，\(\lambda_0\) 为实际首值，
\(W(X,Y)=h^{-2}(|X-Y|^2/2+(S(X)+S(Y))/2)\)。
给任意两份预定多项式 \(P_1,P_2\) 和实环境向量 \(|v|\le P_2\)，置
\[
 K_v(X,Y)=
 \frac{B_\beta(X,Y)}{\lambda_0}1_{\{W(X,Y)\le P_1\}}
 \exp\left(\frac{\langle v,X-Y\rangle}{h}
           -\frac{|v|^2}{2}+\frac{U(X)+U(Y)}2\right).
\]
则
\[
   \boxed{\quad \log\|K_v\|_{\rm op}\le O_*(r),\qquad
                         \log\|K_v\|_{\rm HS}\le O_*(1).\quad}        \tag{U1}
\]
这是一条对非负核的算子范数估计。其倾斜方向可以逐个时间段指定，\(K_v\) 无须自伴。截断阈值在 [UPPER](UPPER.md) 中按 [LOCAL (A18)](../spatial-action81/LOCAL.md) 选择。

## 1　磁价分解

用 [TRANSFER (1004)](../small-flat71/TRANSFER.md) 半径 \(r\) 的逐边平方和一分片。对任一支架，在某个指数坐标 \(X=e^x X^0\) 中取逐边半径 \(C r\) 的闭球乘积 \(\mathcal B\) 包住它，\(\mathcal B\) 是凸集。若图中没有一对点满足截断，可跳过。取 \(x_*\in\mathcal B\) 使 \(S\) 最小，\(X_*=e^{x_*}X^0\)，\(b=p(X_*)\)，\(C_*\) 为坐标函数 \(p(e^xX^0)\) 在 \(x_*\) 的微分。则
\[
 S(X_*)\le 2h^2P_1,\qquad
 p(e^xX^0)=b+C_* z+R(z),\qquad z=x-x_*,
 \qquad \langle b,C_*z\rangle\ge0.
\]
最后一式沿从 \(x_*\) 到 \(x\) 的线段求右导数，即使最小点在边界也成立。在 \(|z|\le C\sqrt N\, r\) 上，
\(\|R\|\le P_*r^2,\ \|\nabla R\|\le P_*r\)。此处把坐标函数定义在整个稍大的球上，截去某些正交坐标后仍能代入它。于是
\[
  S(e^x X^0)\ge \tfrac12 S(X_*)+
       \tfrac12|C_*z+R(z)|^2-O_*(r^4).
\]
其中只对 \(\langle b,R\rangle\) 使用了平方吸收。

取 \(C_*\) 的正交奇异值坐标，域内按
\(s_1\le\cdots\le s_N\) 排列，零值在前。若必要可将靶补零。存在 \(P_*\) 和仅依赖 \(z_1,\ldots,z_{i-1}\) 的实函数 \(\theta_i\)，使
\[
 S(e^xX^0)\ \ge\
  \tfrac12 S(X_*)+
   \tfrac12\sum_{i=1}^N (s_i-P_*r)_+^2
                       (z_i+\theta_i(z_{<i}))^2-O_*(r^4).
                                                                    \tag{U2}
\]
证明如下。先只取 \(s_i\ge 2r\)，记这组为 \(I\)，令
\[
  f_i(z_{<i})=R_i(z_{<i},0,\ldots,0),\quad
  t_i=s_i z_i+f_i,\quad e_i=R_i(z)-f_i .
\]
则 \(|f_i|\le P_*r^2\)，\(|e_i|\le P_*r\,|z_{\ge i}|\)。
按 \(r/s_i\) 取平方吸收，
\[
 \begin{split}
 |C_*z+R|^2
    &\ge\sum_{i\in I}(1-r/s_i)t_i^2
                -P_* \sum_{i\in I}r s_i\sum_{j\ge i}z_j^2\\
    &\ge\sum_{i\in I}(1-P'_*r/s_i)t_i^2-O_*(r^4).
 \end{split}
\]
倒数第二项用 \(s_i\le s_j\) 收到 \(P_* \sum_{j\in I}r s_j z_j^2\)，再代入 \(s_j z_j=t_j-f_j\)。为避免留下负系数，在第一行就可以把 \(I\) 改成 \(s_i\ge P''_* r\) 的末段。取 \(P''_*\ge \max(2,P'_*)\)，上面估计的常数均可用原先全体 \(N\) 个坐标给出，不依赖这个末段的选择。用
\((1-P''_*r/s_i)^2\le 1-P'_*r/s_i\) 和 \(\theta_i=f_i/s_i\) 即证。其余 \(\theta_i\) 置零，并在所需球外任意可测延拓。

另一方面，由 [CLOSE (1462)](../small-shape80/CLOSE.md) 的整表界和 \(\eta(X)\le\eta(X_*)+C\sqrt N r\)，
\[
    \eta(X)^4\le C V S(X_*)+C V^2r^4
          \qquad (x\in\mathcal B).
\]
因此 \(c_0\) 足够小时 (U2) 的第一项吸收 \(U\) 的距离项，余误差 \(O_*(r^4/h^2)=O_*(r)\)。令 \(\widetilde s_i=(s_i-P''_*r)_+\)。指数微分相对左平凡化的正交标架偏差为 \(O_*(r)\)，故 \(C_*\) 与 \(J_{X_*}\) 的算子范数差为 \(O_*(r)\)。由奇异值扰动上界、\(u\mapsto\omega(u^2)\) 在非负半轴的 1-Lipschitz 性及 (B2)，有
\[
       \sup_{x\in\mathcal B}
        \left|F(e^x X^0)-\tfrac12\sum_i\omega(\widetilde s_i^2)\right|
                   \le O_*(r).                                     \tag{U3}
\]

## 2　真实电价、线性倾斜和逐纤维积分

在同一图中以平方根 Haar 密度搬到 Lebesgue 空间。由 [TRANSFER (1006)–(1007)](../small-flat71/TRANSFER.md)，电核上端为
\(e^{O_*(r^2)}k_{\gamma,N}(x-y)\)，其中
\(\gamma=(1-Cr^2)h^{-2}\)，
\(k_{\gamma,N}(z)=(\gamma/(2\pi))^{N/2}e^{-\gamma |z|^2/2}\)。
在截断的点对上 \(|x-y|\le P_* h\)，故
\[
  \frac{\langle v,X-Y\rangle}h
         =\frac{\langle v_0,x-y\rangle}h+O_*(r),\qquad |v_0|\le|v|.
\]
\(v_0\) 来自图原点的等距微分。配方后电核至多为 \(e^{O_*(r)} k_{\gamma,N}(x-y-v_0/(h\gamma))\)，因倾斜常数扣除了 \(|v|^2/2\)。此后才去掉截断和图内限制来估上端。

在 (U2) 的正交坐标中最后的电核仍是逐坐标平移的乘积。给定较小指标的两组坐标，对指标 \(i\) 的两侧磁权分别为
\(\exp[-h^{-2}\widetilde s_i^2(z_i+\theta_i)^2/4]\)，中心可以不同。由 [TRANSFER (1008)、(1010)](../small-flat71/TRANSFER.md)，先平移一个变量消去电位移，再用正半定卷积的 Cauchy 不等式，该一维算子范数至多
\[
    \exp[-\tfrac12\omega(\widetilde s_i^2/(h^2\gamma))]
             \le \exp[-\tfrac12\omega(\widetilde s_i^2)] .          \tag{U4}
\]
从 \(i=N\) 递减，每次把两个非负测试函数换成沿该坐标的二范数。剩余磁中心均不依赖已经积分的变量。故可乘齐 (U4)，即使中心不是线性函数也不产生 Jacobian。由 (U3) 抵消 \(F\)，再由 [GAP (1035)](../small-flat71/GAP.md) 得
\(-F_0-\log\lambda_0=O_*(r)\)。这证明逐图的第一上端。

最后在截断点对上
\(\sum_\alpha\chi_\alpha(X)\chi_\alpha(Y)\ge1-O_*(h^2/r^2)=1-O_*(r)\)。
对两份非负测试函数，先按此式插入分片，再用逐图上端和平方和一的 Cauchy 合并，即得 (U1) 第一式。在保留点上 \(S/h^2,\ |X-Y|/h,\ |U|\le P_*\)，由 (1006) 得核逐点至多 \(e^{P_*}\)，故第二式成立。

## 3　无截断的两个版本

对任意指数球乘积 \(\mathcal B\)，每边半径至多 \(s\)，\(\sqrt N\,s\le c_G\)，取其上实际磁价最小点 \(X_*\)。未经首值归一的**整份**原核满足
\[
    \log\|1_{\mathcal B} B_\beta1_{\mathcal B}\|
     \le -F(X_*)-\frac{S(X_*)}{2h^2}
                          +P(L)(s+s^4/h^2+h^2).                    \tag{U2a}
\]
这里 \(P\) 是固定多项式，允许图中心不平坦。确实 §1 到 (U2) 为纯代数估计，除注明的 \(S(X_*)\le2h^2P_1\) 外均不需截断。把 \(r\) 换成 \(s\)，只在实际磁价两端使用 (U2)，不加势 \(U\) 也不加电倾斜。电比较直接用 (1006) 在整个图内成立，(U3) 的奇异值比较和 (U4) 的算子界仍然适用。其余误差来自磁价四次余量 \(P(L)s^4/h^2\)、频率变化 \(P(L)s\)、密度及电归一 \(P(L)(s^2+h^2)\)。各多项式只用到维数、图径及面导数的固定次幂。

对全空间的 (U1)，若把势 \(U\) 换成
\[
       U_0=F-F_0,\qquad\text{或}\qquad
       U_1=F-F_0+\frac{c_1}{V^2 L^4 h^2}\eta^4
\]
且 \(c_1>0\) 足够小，也可去掉指标 \(1_{\{W\le P_1\}}\)。在小步上直接用 (U1) 及非负核支配。大步上由 [CLOSE (1463)](../small-shape80/CLOSE.md) 保证 \(U_1-U_0\le S/(4h^2)\)。倾斜项用一半电价吸收。计入归一与有界频率，剩余核逐点至多
\(\exp(CV(1+|\log h|)+C P_2^2-c W)\)。选 \(P_1\) 足够大，其 Hilbert–Schmidt 范数可使至多 \(h^{10}\)。这就给无截断、确定方向倾斜的 (U1)。该论证不对原先系数 \(c_0/V\) 在大面上强求吸收。
