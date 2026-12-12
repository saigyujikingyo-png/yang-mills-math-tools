# 电归一、相对定位与移动中心振子

取紧连通矩阵 Lie 群 \(G\)，李代数非阿贝尔简单，\(d=\dim G\)。固定忠实酉表示，省去表示符号。实内积按表示维数归一，\(|U-V|\) 为相应弦长，\(s(P)=1-\operatorname{ReTr} P/\dim_{\mathbb C}\rho=|I-P|^2/2\)。本组稿件在**三个空间周期** \(L_i\ge4\) 上工作，允许奇数，不取连续极限。用
\[
   L=\max_i L_i,\qquad V=\prod_i L_i,\qquad
        {\cal X}=G^{3V},\qquad n=3dV,\qquad dX=\prod_e d{\rm Haar}(X_e)
\]
记最大周期、点数、正边表、实维数及概率 Haar。常数 \(c,C\) 只依群与表示，可逐式改变。下标 \(L\) 表允许依固定空间。每张空间几何面计一次。

## 1　真实一步

采用 [LINES §1](../spatial-maxwell66/LINES.md) 的时间规，显式除去每根电边的 Haar 积分。置
\[
 \begin{split}
    S(X)&=\tfrac12\sum_p|I-P_p(X)|^2,\qquad
    E(X,Y)=\tfrac12\sum_e|X_e-Y_e|^2,\qquad
    z_\beta=\int_G e^{-\beta s(g)}\,dg,\\
    B_\beta(X,Y)&=z_\beta^{-3V}
             e^{-\beta[E(X,Y)+(S(X)+S(Y))/2]},\\
    T_\beta&=P B_\beta P=P B_\beta=B_\beta P .
 \end{split}                                                       \tag{1002}
\]
\(P\) 是全部顶点规变的 Haar 正交投影。沿一条时间边积分相当于规变一端的空间表，故留一个 \(P\) 即得实际转移。若改用电核 \(e^{\beta\Phi}\)，同时除去的常数为 \(e^\beta z_\beta\)，结果相同。\(B_\beta\) 为紧、自伴、正半定且核严格正。正半定由环境欧氏高斯核的 Fourier 公式限制到群，再乘两端磁权得到。因此
\[
 0<\lambda_0=\|T_\beta\|=\|B_\beta\|\le1 .
\]
电卷积本身每行积分一。最大特征值有唯一正的二范数归一特征函数 \(\psi\)，因取模不减 Rayleigh 商而严格正核排除首态变号，再由正交性得简单性。它连续且处处正，并且在所有顶点规变及保持核的全部测度对称下不变。于是首态落在 \(P\) 内。整个正物理谱均可在 \(B_\beta\) 中读出。

定义
\[
 \begin{split}
    \omega(u)&=\operatorname{arcosh}(1+u/2)=2\operatorname{arsinh}(\sqrt u/2),
                    \quad u\ge0,\\
    \lambda_{\rm osc}
       &=\exp\left(-d\sum_{p\ne0}\omega(\kappa_p^2)\right),\qquad
   \kappa_p^2=\sum_{i=1}^3|1-e^{\mathrm i p_i}|^2,\qquad
           p_i=2\pi j_i/L_i .
 \end{split}                                                       \tag{1003}
\]
每轴 \(0\le j_i<L_i\)。记 \(F_0=-\log\lambda_{\rm osc}\le C_0V\)。零频率的 \(\omega(0)=0\)。实正交计数与复化后全部共轭动量的总重数相同。后文证明首值与该量匹配。它不是预先代入的真空特征值。

## 2　相对定位

对任意小 \(0<r<c\)，在一根群边取有限个实函数 \(0\le\chi_j\le1,\ \sum_j\chi_j^2=1\)，每个支架的测地直径不超过 \(r\)，并有
\(\sum_j|\chi_j(U)-\chi_j(U')|^2\le C r^{-2}|U-U'|^2\)。
可用极大 \(r/8\) 分离网，在半径 \(r/4\) 内作分段线性锥函数后按平方和归一。有限维小球体积可比，交叠数有共同上端。测地与弦长在该紧群上可比。取逐边乘积 \(\chi_\alpha\)。乘积的内积是逐边内积的乘积，因各因子在 \([0,1]\)，
\[
 \sum_\alpha\chi_\alpha(X)^2=1,\qquad
 0\le1-\sum_\alpha\chi_\alpha(X)\chi_\alpha(Y)
                          \le C E(X,Y)/r^2 .                       \tag{1004}
\]
支架个数可以指数大，本式不付该数目。

给 \(\|f\|_2=1,\ f\ge0\)，置 \(R_f=\langle f,B_\beta f\rangle\)。当 \(R_f\ge\lambda_{\rm osc}/2\) 时，
\[
 \begin{split}
  \int f(X)B_\beta(X,Y) f(Y)\, E(X,Y)\,dX\,dY
                       &\le C V R_f/\beta,\\
 \left(1-\frac{C V}{\beta r^2}\right) R_f
       &\le\sum_\alpha\langle\chi_\alpha f,B_\beta\chi_\alpha f\rangle .
 \end{split}                                                        \tag{1005}
\]
在两个端点上将 \(f B_\beta f\) 除 \(R_f\) 归一。记 \(J=E+(S(X)+S(Y))/2\ge E\)，则
\[
  {\bf E}_{f,\beta}e^{\beta J/2}
       =(z_{\beta/2}/z_\beta)^{3V}
                       \langle f,B_{\beta/2}f\rangle/R_f\le e^{CV}.
\]
最后使用 (1003)、电卷积收缩及 \(z_{\beta/2}/z_\beta\le C\)（见下节）。Jensen 及 (1004) 即给 (1005)。这一步把定位费用放在真 Rayleigh 商的相对尺度上。若只用未加权电核的二阶矩，固定小数的绝对误差可能超过 \(\lambda_{\rm osc}\)。

## 3　图内的电核

每根边在任意固定 \(U_e\) 左侧用 \(X_e=e^{x_e}U_e\) 参数化。以李代数正交 Lebesgue 体积为参考，局部 Haar 密度 \(j(x)=j_G(1+O(|x|^2))\)，其中 \(j_G=1/\operatorname{vol}(G)\)。由反演等距知一次项为零。对 \(\beta\ge1\) 有
\[
 z_\beta=j_G(2\pi/\beta)^{d/2}(1+O(\beta^{-1})),\qquad
 (1-Cr^2)|x-y|^2\le |e^x-e^y|^2\le |x-y|^2\quad(|x|,|y|\le C' r).
                                                                    \tag{1006}
\]
第一式在固定小球内用 \(s(e^x)=|x|^2/2+O(|x|^4)\)，差值由 \(C\beta |x|^4e^{-c\beta|x|^2}\) 控制，球外忠实性和紧性给指数尾。第二式上端沿直段积分指数微分，它是等距变换的平均。下端展开 \(e^x-e^y=x-y+(x^2-y^2)/2+O(r^2|x-y|)\)，二次项 Hermitian，与反 Hermitian 一次项实正交。\(C'\) 取任意预定绝对常数。

将所有边乘平方根密度，等距地把局部 \(L^2(dX)\) 搬到 \(L^2(dx)\)。在逐边半径 \(O(r)\) 的图中，正核由下式逐点支配，
\[
 e^{C V(r^2+\beta^{-1})}
      e^{-\beta S(e^xU)/2}\,
        k_{\gamma,n}(x-y)\,e^{-\beta S(e^yU)/2},
 \quad
       k_{\gamma,n}(u)=(\gamma/2\pi)^{n/2}e^{-\gamma|u|^2/2},
       \quad\gamma=\beta(1-Cr^2)>0 .                               \tag{1007}
\]
归一常数的变化含在最前的因子中。后续仅以非负测试使用逐点比较。

## 4　移动中心不收费

在欧氏 \(k_{\gamma,n}\) 两侧乘
\(\exp[-\beta\langle x-c,H(x-c)\rangle/4]\)，其中 \(H\succeq0\)。所得算子范数为
\[
             \exp\left[-\tfrac12\operatorname{Tr}
                            \omega((\beta/\gamma)H)\right].         \tag{1008}
\]
平移、正交对角化及坐标乘 \(\sqrt\gamma\) 后，只需核
\((2\pi)^{-1/2}\exp[-(x-y)^2/2-u(x^2+y^2)/4]\)。
\(u>0\) 时令 \(b=1+u/2,\ a=\sqrt{b^2-1}\)。对 \(e^{-a x^2/2}\) 直接积分，特征值 \((b+a)^{-1/2}=e^{-\omega(u)/2}\)。用同一正函数作 Schur 权给上端，因此取等。\(u=0\) 为范数一的高斯卷积，宽盒常值逼近。各坐标相乘即证。

分解 \(x=(z,v)\) 为正交两组。假设在待积支架上
\[
      S(x)\ge S_1(z)+\tfrac12\langle v-c(z),H(z)(v-c(z))\rangle ,
 \qquad
     \inf_z\tfrac12\operatorname{Tr}\omega(H(z))\ge F_* .          \tag{1009}
\]
可只对非空截面使用。若每一截面的 \(v\) 端点权记为 \(M_z\)，则对任意两端截面 \(z,z'\)，
\[
 \|M_z k_{\gamma} M_{z'}\|
 \le \|M_z k_{\gamma} M_z\|^{1/2}
                        \|M_{z'} k_{\gamma} M_{z'}\|^{1/2}
 \le e^{-F_*}.                                                       \tag{1010}
\]
这里 \(k_\gamma\) 为 \(v\) 变量上的高斯卷积。第一式按正半定平方根作 Cauchy，第二式用 (1008)、\(\gamma\le\beta\) 及 \(\omega\) 递增。把测试函数的每个 \(v\) 截面以二范数代替，保留 \(z\) 的归一高斯和 \(S_1\) 两端半权，故总范数至多该剩余算子的范数乘 \(e^{-F_*}\)。可依次使用此式。无需对不同 \(z\) 的中心移动作 Lipschitz 估计，也允许 \(H\) 随 \(z\) 变。实际应用中各局部图先放宽到闭凸盒，中心由连续最小化或单调标量零点确定。即便在个别空截面不选中心，只按非空截面逐对使用 (1010) 亦足够。
