# 固定外边的原 Wilson 盒与凸规范切片

本页在真实 Wilson 层给定盒外的原边，精确保留穿墙边及乘积 Haar 的换元因子。所有常数只依固定紧连通矩阵群及归一内积。用 [SOURCE](SOURCE.md) 的 \(s_G(P)=|P-I|^2/2\)。下文的 \(a,\alpha\) 都是小角上端。参考 [GAUGE](../bulk-box60/GAUGE.md) 处理自由边界的办法，本页用固定外部的零边值问题。

## 1　复形与谱

设 \(D=\{1,\ldots,s\}^4,\ s\ge1\)，\(D^+=\{0,\ldots,s+1\}^4\) 嵌在周期内，周围一层无周期识别。记 \(I_D\) 为至少一端在 \(D\) 的全部正边，固定其余全部原边，外部取值记为 \(\omega\)。含 \(I_D\) 边的所有面都在 \(D^+\)。令 \(d_0\) 在 \(D\) 上取顶点函数，延零到外部，再取前差分。令 \(d\) 将 \(I_D\) 上的一上链在其余边延零后取面差分。写
\[
 T=d_0^*d_0,\quad {\cal H}=\ker d_0^*,\quad
 {\cal D}=d^*d|_{\cal H},\quad
         \lambda_s=12\sin^2\!\left(\frac{\pi}{2(s+1)}\right).
\]
于是
\[
 \begin{split}
   \|dX\|_2^2+\|d_0^*X\|_2^2
    &=\sum_{i,k\ne i}\|\partial_k X_i\|_2^2+
                  \sum_i\sum_{x\in D}|X_i(x)-X_i(x-\hat i)|^2\\
    &\ge\lambda_s\|X\|_2^2,\qquad {\cal D}\ge \lambda_s I .
 \end{split}                                                       \tag{258}
\]
第一和对每个 \(i\) 和 \(k\ne i\) 取，\(\partial_k\) 是正向差分。全格延零的离散 Hodge 恒等式由展开交叉项及差分交换直接得到。全格散度平方和比盒内多出外壁顶点所见各单根跨墙边的模平方，正好是全格纵向差分中两端越界的模平方，扣掉即为第一式。每条横向坐标线有 \(s\) 个值、两端为零，最低正弦频率给 \(4\sin^2(\pi/[2(s+1)])\)；每根边有三条横向，得 (258)。另外 \(d d_0=0\)，故 \({\cal D}\) 作用在指定空间。

有以下标量核界，\(U_m(x)=(1+|x|)^{-m}\)，\(\ell_s=\log(2+s)\)，
\[
 |(T^{-1}d_0^*)_{ve}|\le C U_3(v-e),\quad
 |(d_0 T^{-1}d_0^*)_{e'e}|\le C U_4(e'-e),\quad
               \sup_{x\in D}(T^{-1})_{xx}\le C .                   \tag{259}
\]
对前两式，在各轴的 \(0,s+1\) 作奇延拓到边长 \(2(s+1)\) 的环面。所得顶点核是零均值环面核在各输入点正反像的带号和。对落在外壁的端点，两像相消，因而跨墙边同样按一阶差分估。像距在所取半周期盒内不小于直接距离，边基点的固定偏移可并入常数。用 [PROJECTION §1](../bulk-box60/PROJECTION.md) 的周期核差分界即得。对末式也可将顶点函数延零，用全格 Fourier 上
\((2\pi)^{-4}\int_{[-\pi,\pi]^4}(4\sum_i\sin^2(k_i/2))^{-1}\,dk<\infty\)
控制 \(|f(x)|^2/\|d_0f\|_2^2\) 后取上确界。特别 \(T^{-1}d_0^*\) 从边上确界到顶点范数
\(\|\varphi\|_*=\max(s^{-1}\|\varphi\|_\infty,\|d_0\varphi\|_\infty)\)
的范数至多 \(C\ell_s\)。

## 2　固定壳规范与共同凸域

若壳 \(D^+\setminus D\) 上存在顶点框架使**壳内两端都在壳的边**距一至多 \(\alpha\)，任选并固定一份这样的外框架，在其他外点任意补全。若还存在另一框架使整个 \(D^+\) 内的边距一至多 \(\alpha\)，则能保持固定外框架而将 \(I_D\) 上的边距一控制在 \(C\alpha\)。这里要求 \(s\alpha\) 足够小。更一般地，外框架与另一框架可分别用上端 \(\alpha_1,\alpha_2\)，结论用 \(C(\alpha_1+\alpha_2)\)。

证明比较两框架在壳上的左相对旋转 \(g_x\)。沿每条壳边其增量至多 \(C(\alpha_1+\alpha_2)\)。壳的内部路距与格点 \(\ell^1\) 距离一致可比。若两点在同一面，取面内最短路；在相交面时先保留一个壁坐标抵达交面，再在另一面移动；两面相对时两点距离至少 \(s+1\)，可经另一壁绕行 \(O(s+1)\) 格。去掉一份常量旋转后可取小 Lie 对数，按正交基逐坐标由
\(\inf_y(f(y)+C(\alpha_1+\alpha_2)|x-y|_1)\)
延进盒内，仍有相同量级的 Lipschitz 上端。指数后恢复常量，左乘于另一框架即可。此论证只比较实际外边相同的两份框架，不要求内部边相同。

以后固定外框架，在此框架读外边。取
\[
   a=C_*\alpha\ell_s,\qquad
                  a s\ell_s\le c_*                                  \tag{260}
\]
其中 \(C_*\) 先固定充分大，\(c_*\) 充分小。记 \({\cal C}_\omega\) 为能由内部顶点规范变换写成
\[
               V_e=e^{A_e},\qquad A\in{\cal H},\qquad
                              \max_{e\in I_D}|A_e|<a
\]
的全部内部填写。外框架不动。在 \(I_D\) 上的对数取单位元附近的光滑逆。则每一份在整个 \(D^+\) 有 \(\alpha\) 小规的填写均属于 \({\cal C}_\omega\)，且 \({\cal C}_\omega\) 中每一填写所对应的内部框架和 \(A\) 唯一。

为证明存在性，先按上段求得初始 \(A^0\)，\(\|A^0\|_\infty\le C\alpha\)。以在外部为零的顶点函数 \(\varphi\) 改变内部框架。写
\[
 \log(e^{\varphi_x}e^{A_e^0}e^{-\varphi_y})
             = A_e^0-(d_0\varphi)_e+{\cal R}_e(\varphi).
\]
在 \(s\|\varphi\|_*,s\|\psi\|_*\le c\) 时，
\[
 \|{\cal R}(\varphi)-{\cal R}(\psi)\|_\infty
 \le C s(\|A^0\|_\infty+\|\varphi\|_*+\|\psi\|_*)\,
                                                  \|\varphi-\psi\|_* .
\]
这是在 \((\varphi_x,\varphi_y-\varphi_x,A_e^0)\) 上直接 Taylor。后两变量为零时函数恒为零，联合原点一阶余项也为零。用 (259) 解
\(\varphi=T^{-1}d_0^*(A^0+{\cal R}(\varphi))\)，在半径 \(C\alpha\ell_s\) 的球中为严格压缩并映入自身，故 (260) 给出所需填写。若两份小切片代表同一原场，内部相对旋转沿边增量 \(O(a)\)，在壳上恒等，故可取小对数 \(\varphi\) 且 \(\|\varphi\|_*\le Ca\)。从第一份出发，上述方程右端的 \(T^{-1}d_0^*A^0=0\)，于是 \(\varphi=0\)。所有严格条件下可光滑求解，亦可直接用下一节的微分可逆性。

## 3　精确推送密度与换元 Hessian

给定 \(\omega\) 后，内部真实密度为相对乘积 Haar 的 \(\exp(-\beta S_\omega)\) 乘归一常数，其中 \(S_\omega\) 计入所有含 \(I_D\) 边的原面。对 \({\cal C}_\omega\) 限制再归一。若读数对内部顶点规范不变，它在此条件律下的积分恰由凸域
\({\cal A}=\{A\in{\cal H}:\max_e |A_e|<a\}\)
的密度 \(e^{-\Phi_\omega(A)}\,dA\) 归一给出，其中
\[
 \begin{split}
  \Phi_\omega(A)&=\beta S_\omega(e^A)-\sum_{e\in I_D}\log j(A_e)
                                              -\log\det N(A),\\
  N(A)&=T^{-1/2}d_0^* P(A)T^{-1/2},\\
  (P(A)\xi)_e&=\left.\frac d{dt}\right|_{0}
                \log(e^{-t\xi_x}e^{A_e}e^{t\xi_y}) .
 \end{split}                                                       \tag{261}
\]
\(j\) 是单边指数坐标相对 Haar 的体积密度，零点常量可吸收。顶点 Lie 变量 \(\xi\) 在壳上取零，\(T\) 在颜色上按恒等延拓。证明从 \((A,W)\) 到内部原边
\(U_e=W_x^{-1}e^{A_e}W_y\)
换元。外端 \(W\) 固定。用 Haar 的左右等距性把内部框架速度平移到单位元后，先在各边的对数坐标读取微分，得到两组列 \((I_{\cal H},P(A))\)，再乘各边指数坐标密度。至 \({\cal H}^\perp\) 的正交基可取 \(d_0T^{-1/2}\) 的列，余下行列式为 \(\det N(A)\det T^{1/2}\)。后者中的常量并入归一。由 \(P(0)=d_0\) 及逐边有界导数，
\[
                \|N(A)-I\|\le C a\,\|T^{-1/2}\|\le C a s<1/2 .
\]
故行列式正，换元在上述唯一分支上为光滑双射，内部群积分只给常量。原面跨墙时，外端规范已经一同变换，价格仍相同。

换元的非作用部分满足
\[
  \left|D^2\!\left(\sum_e\log j(A_e)+\log\det N(A)\right)[X,X]\right|
                              \le C\|X\|_2^2 .                     \tag{262}
\]
单边项是光滑函数的有界 Hessian。对行列式，写 \(U_0=d_0T^{-1/2}\)，其列正交。每根边的 \(D P(A)[X]\) 只读两个端点，系数至多 \(C|X_e|\)，二阶系数至多 \(C|X_e|^2\)。由 (259) 末式，每个顶点的 \(T^{-1/2}\) 行范数至多固定常数。所以
\[
 \|DN(A)[X]\|_{\rm HS}^2\le C\|X\|_2^2,\qquad
 \|D^2N(A)[X,X]\|_{\rm tr}\le C\|X\|_2^2 .
\]
第一式对 \(DP\,T^{-1/2}\) 逐行平方求和再乘 \(U_0^*\)。第二式将 \(D^2P\,T^{-1/2}\) 按边拆成有限秩项，每项秩至多群维数，迹范数至多 \(C|X_e|^2\)。代入
\(\operatorname{tr}(N^{-1}N''-N^{-1}N'N^{-1}N')\)
即得 (262)。不需要 \(N\) 对称。

## 4　固定外边下的 Wilson 二次变分

有
\[
 \left|D^2 S_\omega(e^A)[X,X]-\|dX\|_2^2\right|
 \le C\left(a\|dX\|_2\|X\|_2+a^2\|X\|_2^2\right),\qquad X\in{\cal H}.
                                                                    \tag{263}
\]
这里二次变分沿 \(A+t X\) 计算。将碰到的外边也写成小对数 \(A_e\)，用固定壳上端，因而 \(X_e=0\) 于这些外边。令 \(P=P_f(e^A)\)，按正面 \(i<j\) 的基点 \(x\) 取带号边变化
\[
   h_1=X_i(x),\quad h_2=X_j(x+\hat i),\quad
             h_3=-X_i(x+\hat j),\quad h_4=-X_j(x).
\]
记 \(b_f=\sum_\nu |h_\nu|\)。有 \(P-I=(d A)_f+O(a^2)\)，
\(P'=(dX)_f+O(a b_f)\)，以及
\[
        P''=\Big(\sum_\nu h_\nu\Big)^2+
                  \sum_{\nu<\mu}[h_\nu,h_\mu]+O(a b_f^2).
\]
第三式在 \(A=0\) 将乘积求两次导数，余项按光滑性。价格二阶为 \(|P'|^2+\langle P-I,P''\rangle\)。其中 Hermitian 平方与反 Hermitian 的 \(dA\) 正交。除 (263) 右侧允许费用外，剩下
\(\sum_f\langle (dA)_f,\sum_{\nu<\mu}[h_\nu,h_\mu]\rangle\)。
把 \(h_2,h_3\) 替为基点处的 \(X_j,-X_i\)，误差至多
\(C a\sum_f b_f(|\partial_i X_j|+|\partial_j X_i|)\)，由 (258) 可付。替后交换子和正是 \(2[X_i(x),X_j(x)]\)。

最后该乘积只在 \(x\in D\) 可能非零。将 \(dA=\partial_i A_j-\partial_j A_i\) 的差分移到乘积上，只需
\[
 \sum_x|\partial_i[X_i,X_j]\!(x)|+
                \sum_x|\partial_j[X_i,X_j]\!(x)|
                                \le C\|X\|_2\|dX\|_2 .
\]
对于 \(i\) 向，内部纵差及 \(j\) 分量的横差用 (258)。两端越界时，\(X_j\) 在 \(i\) 的墙上为零，故乘积边界值可用内点 \(|X_i|\) 乘跨墙的 \(|\partial_i X_j|\) 支付，不用 \(X_i\) 本身的纵向越界差。\(j\) 向同理。由 Cauchy 得式，完成 (263)。

综上在整个凸域闭包上
\[
 \boxed{\quad
    (1-\varepsilon_s)\beta{\cal D}
         \ \le\ \nabla^2\Phi_\omega\ \le\
                 (1+\varepsilon_s)\beta{\cal D},\qquad
       \varepsilon_s=C_G\left(a s+\frac{s^2}{\beta}\right).
       \quad}                                                      \tag{264}
\]
用 (258) 将 \(a^2s^2\) 吸收到 \(as\)。这里没有将全域真实条件律宣称为单个凸分支。凸性只用于 \({\cal C}_\omega\) 上准确归一的条件律，且该分支含所有局部小规填写。对 [LOG (205)](LOG.md) 取 \(\alpha=C\ell^2/\sqrt\beta,\ \ell=\log(2+\beta)\)，可在 \(s\le C'\sqrt\beta\,\ell^{-q},\ q>5\) 同时满足 (260) 和 \(\varepsilon_s=o(1)\)。
