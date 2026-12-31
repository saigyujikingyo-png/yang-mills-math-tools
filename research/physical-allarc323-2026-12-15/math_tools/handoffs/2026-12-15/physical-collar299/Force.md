# 一臂中两端各一张 Wilson 电面

沿 [CF7](Transfer.md) 的同一只矩形，\(r\) 至少两个原格步。第一步在任一有限格证明。\(Z\) 给定，\(p(A,B\mid Z)\) 仍用真外部积分，\(B=(B_-,B_+)\)。本页的谱只涉及有限格私截面上的加权拉普拉斯。它的本征值没有物理能量解释。

## 1　只留下朝内的那一张面

每条 \(e\in A\) 都是 \(x,z,t\) 三方向之一。对每臂 \(\sigma=\pm\)，它在 \(y\) 朝该臂方向有唯一一张邻面。沿 \(e\) 正向起读，面绕积写作 \(P_{e,\sigma}=U_e V^{-1}\)，\(V\) 是其余三边组成的同端绕路。在 \(B_\sigma\) 的每条 \(f\) 也取朝本臂内部的唯一一张邻面。用单位四元数和左乘虚单位的正交框，记
\[
 F_{e,\sigma}=-\Im P_{e,\sigma},\qquad G_{f,\sigma}=-\Im P_{f,\mathrm{in}} .
\]
确实 \(\frac{d}{ds}\Re(\exp(s{\bf e}_j)P)|_{s=0}=-(\Im P)_j\)，这里 \(\Re\) 是半迹。每个力都只用一张面，未除六。设 \(E_\sigma\) 是**只在本臂内**给 \(A,B_\sigma\) 和本臂侧壁后的真实桥期望。定义
\[
 m_e=\sum_\sigma E_\sigma F_{e,\sigma},\qquad
 C^\sigma_{ef}=\operatorname{Cov}_\sigma(F_{e,\sigma},G_{f,\sigma}),\qquad
 \mathcal C=\sum_{\sigma,e\in A,f\in B_\sigma}
                                \|C^\sigma_{ef}\|_{\rm HS}^2 .
\]
每个协方差是 \(3\times3\) 实矩阵。梯度取左框，两端分别变框保持其 HS 范数。记 \(m=(m_e)_e,\ \bar m(A)=E_p(m\mid A)\)。则
\[
 \begin{aligned}
 \nabla_A \log\frac{p}{p_Ap_B}&=\beta(m-\bar m),\\
 \partial_{f,k}m_{e,j}&=\beta(C^\sigma_{ef})_{jk},\qquad f\in B_\sigma,\\
 \partial_{f,k}\partial_{e,j}\log p&=\beta^2(C^\sigma_{ef})_{jk}.
 \end{aligned}                                                     \tag{CF14}
\]
第一式用 CF7。中央磁权导数只依赖 \(A,Z\)，在减掉 \(\nabla\log p_A\) 时精确消去。外部项没有 \(A\) 导数。再对 \(B_\sigma\) 求导时，另一臂没有该变量，磁权在桥归一中消去。两端不共面，故没有直接二阶导数，只余本臂内协方差。特别不应把 \(B_\sigma\) 朝外的电面也放入 \(C^\sigma\)。有限格上权光滑严格正，积分和求导可逐项交换。

## 2　把费用放在高阶本征值和面力上

对私截面 \(A\) 用概率 \(p_A\)，对 \(B\) 用给定 \(A\) 后的概率 \(p(B\mid A,Z)\)。两边都取各自加权二次型
\(\int\sum_e |\nabla_e f|^2\,d\nu\) 和内积 \(L^2(\nu)\)。只在保持两张侧壁上点框不动的截面内部点规不变函数中计重。确实内部顶点的点规可逐点延拓到整格，真边缘、\(A\) 上的密度比和 \(B\) 上的每个 \(m_{e,j}\) 对应不变。这里 \(m_{e,j}\) 对 \(B\) 上的点规不变，在 \(A\) 上按力变框。也可不作点规限制，用全空间的较弱上端。

常数为第一根，令 \(\Lambda_D(Z)\) 是 \(A\) 上第 \(D+1\) 根，\(D\ge1\)。令 \(\gamma(A,Z)\) 是 \(B\) 上第一正根。有限格上的密度有依格正上下界，故型域及紧嵌入可与积球面比较。具体在积球谐基中，能量有界给高阶平方尾趋零，有限低阶部分紧。常数以外的隙用同样的比较及方差的最优常数定义得到。限制到闭不变子空间仍成立。各本征值可由可数稠密试函数的极小极大式选为可测。计入重数并允许在重根处任选正交基。

写
\[
 \begin{split}
 f_B(A)&=\sqrt{\frac{p(A,B\mid Z)}{p_A(A)p_B(B)}},\\
 \mathcal E(Z)&=E_{p_B}\|\nabla_A f_B\|_{L^2(p_A)}^2
          =\frac{\beta^2}{4}E_p|m-\bar m|^2,\\
 \kappa_D(Z)&=\frac{\beta^4}{4\Lambda_D(Z)}
                     E_p\frac{\mathcal C}{\gamma(A,Z)} .
 \end{split}                                                        \tag{CF15}
\]
给 \(A,Z\) 后用 \(B\) 的 Poincaré 不等式和 CF14，
\(\mathcal E(Z)/\Lambda_D(Z)\le\kappa_D(Z)\)。这一步允许 \(B_-,B_+\) 通过外部耦合。若要避免最慢根，给 \(A,Z\) 取 \(B\) 的规范化本征函数 \(\psi_j\) 与正根 \(\gamma_j\)。写 \(C_i\) 为 \(m_i\)（\(i\) 合并边和方向）所对应的全部 \(B\) 导数行除以 \(\beta\)，即 CF14 的一行。则精确地
\[
 \mathcal E(Z)=\frac{\beta^4}{4}
       E_{p_A}\sum_{i,j:\gamma_j>0}
           \frac{\left|\int C_i\cdot\nabla_B\psi_j\,dp(B\mid A,Z)\right|^2}
                {\gamma_j^2}.                                     \tag{CF16}
\]
这是本征方程的弱式和 Parseval。慢根若与实际协方差正交就不产生费用。

任取 \(u\in(0,b)\)，有
\[
 \boxed{\quad
 E_p[i(A:B\mid Z)]_0^b
 \le u+(b-u)\min\left\{1,\left(\sqrt{D e^{-u}}+
          \sqrt{\mathcal E(Z)/\Lambda_D(Z)}\right)^2\right\}.
 \quad}                                                           \tag{CF17}
\]
故第二个根号内也可换成 \(\kappa_D(Z)\)。

**证明。** 取 \(A\) 的前 \(D\) 根投影 \(P_D\)，核对角为 \(k_D(A)=\sum_{j\le D}|\phi_j(A)|^2\)。每个 \(B\) 都有 \(\|f_B\|_2=1\)，所以 \(|P_D f_B(A)|^2\le k_D(A)\)。固定 \(A\)，\(E_{p_B}f_B(A)^2=1\)，事件 \(D_u=\{f_B(A)^2>e^u\}\) 的 \(p_B\) 质量至多 \(e^{-u}\)。于是
\[
 \begin{split}
 \sqrt{\Pr_p(D_u)}
 &=\|{\bf1}_{D_u} f_B\|_{L^2(p_Ap_B)}\\
 &\le \sqrt{D e^{-u}}+
   \left(E_{p_B}\|(1-P_D) f_B\|_2^2\right)^{1/2}
 \le\sqrt{D e^{-u}}+\sqrt{\mathcal E(Z)/\Lambda_D(Z)} .
 \end{split}
\]
这也适用于任一 \(D\) 维试空间，保留中行的实际投影余量即可。截断即证。给 \(Z\) 后，外部 \(W\) 既没有被假定有隙，也没有通过独立臂抽样替代它。

## 3　两种与原峰相接的形式

若 \(s_2\ge\epsilon b-o(b)\)，对任一 [CF5](Rectangle.md) 误差 \(o(b)\) 的预定矩形和任意 \(0<\zeta<\alpha<\epsilon/6\)，取 \(D=\lfloor e^{\zeta b}\rfloor\)。CF2、CF17 在 \(u=\alpha b\) 给出
\[
 \boxed{\quad E_\mu\min(1,\kappa_D(Z))\ \ge
 E_\mu\min(1,\mathcal E(Z)/\Lambda_D(Z))
 \ge\frac{\epsilon/6-\alpha}{1-\alpha}-o(1) .\quad}               \tag{CF18}
\]
前两项只按短侧壁取平均。高阶根、给中片后的边界慢根和朝内两电面的连通响应共用同一条件律。只在极小概率的一批侧壁 \(Z\) 上出现巨大协方差或极小谱隙不能达到这条式子。给定每份侧壁后，罕见的私端点仍有可能主导内层平均。

另一种形式使用 \(A\) 上的辅助热迹 \(Z_A(s)=\sum_j e^{-s\lambda_j(A\mid Z)}\)，\(\lambda_j(A\mid Z)\) 表截面算子本征值。任意 \(s>0\) 有
\[
 E_p[i(A:B\mid Z)]_0^b
 \le \min\{b,\ \log Z_A(s)+s\mathcal E(Z)
                     +3\log(1+b)+3\}.                            \tag{CF19}
\]
事实上在 CF17 证明中对任意 \(t\in[0,b]\)，用所有 \(s\lambda_j\le t\) 的投影，秩至多 \(e^t Z_A(s)\)。尾门槛取 \(t+\log Z_A(s)+3\log(1+b)\)。平方后低阶项与交叉项合计至多 \(3(1+b)^{-3/2}\)，高阶余量平方从 \(0\) 到 \(b\) 的积分至多 \(s\mathcal E(Z)\)。若起始门槛已过截断，直接用 \(b\)。这证明 CF19，\(s\) 可按 \(Z\) 选择。给定满足 \(C_*=o(b)\) 的矩形，只要有这样的 \(s\) 使 \(\log Z_A(s)+s\mathcal E(Z)=o_{\Pr}(L^2)\)，便可用 CF2 消去二向费用。没有用普通整圈热表控制 \(Z_A\)。

**边界检验。** 不带谱代价的“典型协方差小”不足以推出互信息小。取圆上 \(N\) 个互不相交的等长短区，在各区内选光滑概率密度 \(\rho_i\) 支撑在其内部，联合密度为 \((1-\xi)\sum_i\rho_i(A)\rho_i(B)/N+\xi\)，底为两圆均匀积。固定 \(N\) 送 \(\xi\downarrow0\)，可由区号同时读出同一均匀字，信息趋于 \(\log N\)。在极限质量几乎处处，非零的局部乘积项主导，混合对数导数趋零。该例只检验把 CF18 的加权积分换成无权依概率收敛的错误。它没有 Wilson 单面作用。
