# 保留全部空间边的穿越下界

沿用 [BARRIER](BARRIER.md) 与 [AXIS](AXIS.md) 的归一、增长及有界长宽比。下文给出同一时间真空下的反向不等式
\[
 \limsup_{h\downarrow0}
   \left\{-h\log(1-\lambda_\chi/\lambda_0)-S_{\chi,L}\right\}\le0 .
                                                                    \tag{11}
\]
证明在完整的 \(3V\) 根边上走动。路径端点用真实 Gauss 投影积分，路径内部允许含纵向和零模的全部涨落。这样无需对随位置改变的稳定子取商。

## 1　两井之间的原核

按 [第 71 轮 (1019)](../small-flat71/ROOTS.md) 的 \(d_\eta\) 定义
\[
     {\cal G}_\eta=\{d_\eta(X)\le M L^4 h^{2/3}\},\qquad
                       \eta\in{\cal Z}=Z(G)^3 .
\]
固定足够大的 \(M\)，这些集合对小 \(h\) 两两不交。取任何非单位的 \(z\in Z(G)\)，写 \(\xi\in{\cal Z}\) 为仅在轴 \(i\) 放 \(z\) 的元。对固定 \(0<\epsilon<1\)，存在 \(n\le C_\epsilon L/h\)，使
\[
   (P B_h^n P)(X,Y)
       \ge \lambda_0^n\psi(X)\psi(Y)
            \exp\{-(S_i(z)+C\sqrt\epsilon+o_\epsilon(1))/h\}
                   \quad
  (X,Y)\in{\cal G}_\eta\times{\cal G}_{\xi\eta}.                    \tag{12}
\]
下标 \(\epsilon\) 表示固定该值后令 \(h\to0\)。一切误差可对有限个轴和中心值一致。中心平移化到 \(\eta=1\)。

设 \(\Gamma(s)\) 为 [AXIS (6)](AXIS.md) 的常边平坦路径，\(0\le s\le1\)，记 \(\ell=\sqrt V |a_z|/L_i\asymp\sqrt L\)。把参数改为 \(t\)，沿
\[
      \ell\,ds/dt=\sqrt{2({\cal D}(\Gamma(s))+\epsilon/L)} .
\]
则时长 \(T\asymp_\epsilon L\)，速度至多 \(C/\sqrt L\)。在各边的同一左平凡化中，速度向量总变差至多 \(C_\epsilon/\sqrt L\)，由 (4) 的一致 Lipschitz 界和此处的正截断得到。这条路满足
\[
       \int_0^T({\cal D}(\Gamma)+|\dot\Gamma|^2/2)\,dt
                            \le S_i(z)+C\sqrt\epsilon .
\]
将时长拉长到 \(Nh\)，\(N=\lceil T/h\rceil\)，作匀速比的重参数，作用至多再加 \(O(h/L)\)。记 \(\Gamma_j=\Gamma(jh)\)，
\(u_j=h^{-1}\log(\Gamma_j^{-1}\Gamma_{j+1})\) 逐边取局部对数。由于严格沿同一一参子群，\(u_j\) 是速度的区间均值。于是
\[
 h\sum_{j=0}^{N-1}({\cal D}(\Gamma_j)+|u_j|^2/2)
                       \le S_i(z)+C\sqrt\epsilon+o_\epsilon(1).       \tag{13}
\]
速度项用 Jensen，势能项用 (4)。

## 2　逐步共动的高斯链

下文 \(D=3dV\) 专指全表实维数。取 \(A=h^{-1/8},\ \delta=h^{1/8}\)，在时刻 \(j\) 用
\(X_j=\Gamma_j\exp(hw_j)\)，只保留欧氏球 \(|w_j|\le A\)。设 \(C_j\) 为在 \(\Gamma_j\) 处的面微分，\(H_j=C_j^*C_j\)，\(Q_j=H_j+\delta^2 I\)。每根边和每张面只与有界多个局部量耦合，故
\[
 \|H_j\|_{\rm op}\le C,\qquad \|H_{j+1}-H_j\|_{\rm op}\le C h .
\]
在各图把概率 Haar 平方根乘到两端，核相对于 Lebesgue 测度的逐点下端是
\[
 e^{-|u_j|^2/2-u_j\cdot(w_{j+1}-w_j)-C V h(A+1)^3}
 K_j(w_j,w_{j+1}),\qquad
 K_j(v,w)=e^{-v^*Q_jv/4}\,g_1(v-w)\,e^{-w^*Q_jw/4}.                 \tag{14}
\]
事实上电弦一阶向量为 \(h(u_j+w_{j+1}-w_j)\)，磁面底场严格平坦，二次近似余项同 [BARRIER §2](BARRIER.md)。在右端磁二次型以 \(H_j\) 代 \(H_{j+1}\) 只多付 \(O(h A^2)\)，另加的 \(\delta^2 I\) 只降低核。归一化含每边一个 \(h^d\)，被 \(z_\beta\) 中的同因子抵消，故 \(g_1\) 是标准概率密度。所有步的速度交叉项相加绝对值至多 \(C_\epsilon A\)，这是对 \(w_{j+1}-w_j\) 分部求和，不能把各项绝对值再相加。

记 \(G_j=(Q_j+Q_j^2/4)^{1/2}\)，\(\varphi_j(w)=\exp(-w^*G_jw/2)\)。逐坐标高斯积分给
\[
  K_j\varphi_j=\Lambda_j\varphi_j,\qquad
  \log\Lambda_j=-\tfrac12\operatorname{Tr}\omega(Q_j)
                  \ge -F_0-{\cal D}(\Gamma_j)-C V\delta .
\]
等式中的未正则部分由平坦时横向两份谱及纵向零模得出，见 [SPECTRAL](../small-flat71/SPECTRAL.md)。标量余项用
\(\omega(x+\delta^2)-\omega(x)\le\delta\)。有
\(\|G_{j+1}-G_j\|\le Ch/\delta\)，可由平方差的 Sylvester 方程用两侧半群积分得到。
定义每步真概率核
\[
 {\sf Q}_j(v,dw)=\frac{K_j(v,w)\varphi_j(w)}
                                 {\Lambda_j\varphi_j(v)}\,dw .
\]
这是一条随时间改变的线性高斯链。转移均值为 \(R_jv\)，协方差为 \(R_j=(I+Q_j/2+G_j)^{-1}\)，且 \(\|R_j\|\le(1+\delta)^{-1}\)。所以从任意 \(|w_0|\le1\) 出发，每个边缘高斯均值模至多一，协方差算子至多 \(C/\delta\)，不要求不同 \(Q_j\) 同时对角化。总逃出概率不超过
\[
                 N\exp(CD-c\delta A^2)=o_\epsilon(1).
\]
这是单时刻 Gaussian 范数平方的指数矩再作并集界，因 \(D\le Ch^{-3/50}\)，\(\delta A^2=h^{-1/8}\)。将 (14) 沿这组截断球积分，取回的 \(\varphi\) 比在第一点下界为正，末点因 \(1/\varphi_{N-1}\ge1\) 可丢，内部相邻比的总对数损失至多 \(CNh A^2/\delta\)。于是除去 \(\Lambda^N\) 的总指数，乘 \(h\) 后至多
\[
   S_i(z)+C\sqrt\epsilon+o_\epsilon(1)
     + C_\epsilon\{h A + L[Vh(A+1)^3+V\delta+h A^2/\delta]\}.
\]
大括号一致趋零，其中最慢的一项 \(LV\delta\le h^{1/8-4/50}\)。由 (1035)，把 \(\Lambda^N\) 换成 \(\lambda_0^N\) 的同尺度损失至多 \(C_\epsilon L^4 h^{2/3}=o_\epsilon(1)\)。

## 3　端点及规范平均

取 \(n=N+2\)。最左和最右各加一个真实核，左接 \(w_0\) 的单位球，右接 \(|w_N|\le A\) 的完整截断。\(P B_h^n P\) 可在两端分别取独立的站点 Haar 平均。中心缝与常边终点规范等价，故对 \(X,Y\) 可选两组顶点变换，使每根边到相应 \(\Gamma_0,\Gamma_N\) 弦距均不超过 \(M L^4 h^{2/3}\)。在各自这些变换的每站半径 \(h\) 的球中做平均，边误差再加 \(Ch\)，总测度至少 \(\exp[-C V|\log h|]\)。磁面弦距按边误差之和控制。

两额外真核、坐标换测度的两端半密度以及 \(w_0\) 欧氏单位球体积的总对数损失，乘 \(h\) 后至多
\[
 C_M\{hV(|\log h|+\log(2+D))+hVA^2+VL^8 h^{1/3}\}=o(1).
\]
末项用 \(11/50<1/3\)。原核归一常数和端点半密度只各付一次 \(O(V|\log h|)\)。最后 \(\sup\psi\le e^{CV|\log h|}\) 由正本征式、\(\lambda_0\ge e^{-CV}\) 及核上端直接得到。吸收这项并用 \(\lambda_0\le1\) 即有 (12)。所有选取均是核在给定一对外部点时的逐点估计，无需把最优规变作为额外可观测量。

## 4　真实中心特征下端

令 \(\xi\) 达到 \(S_{\chi,L}\)，取任意该特征首态 \(f\) 且 \(\|f\|_2=1\)。由 (7) 与 (1032)–(1035)，
\[
  \int D_1(X)|f(X)|^2\,dX+\int D_1(X)\psi(X)^2\,dX
                            \le C L^4 h^{2/3}.
\]
故 \(M\) 充分大时，两态各自在所有 \({\cal G}_\eta\) 并上有至少 \(7/8\) 的质量。各自按 \(|{\cal Z}|\) 等分，因为绝对值不变。写 \(a=f/\psi,\ \mu=\psi^2dX\)。对真空变换后的 \(n\) 步 Dirichlet 型，用 (12) 只保留一对 \({\cal G}_1,{\cal G}_\xi\)，得
\[
\begin{split}
 n(1-\lambda_\chi/\lambda_0)
 &\ge 1-(\lambda_\chi/\lambda_0)^n\\
 &\ge \tfrac12 e^{-(S_{\chi,L}+C\sqrt\epsilon+o_\epsilon(1))/h}
       \int_{{\cal G}_1^2}|a(X)-\overline{\chi(\xi)}a(Y)|^2
                                                       d\mu(X)d\mu(Y).
\end{split}
\]
末积分不小于
\(2(1-\max(0,\operatorname{Re}\chi(\xi)))\mu({\cal G}_1)\int_{{\cal G}_1}|f|^2dX\)，
直接展开平方并对均值用 Cauchy。常数严格为正，在有限特征表上一致。利用 \(h\log n\to0\) 后令 \(\epsilon\downarrow0\)，即 (11)。

这也说明为什么至少要保持原谱的中心分解。只有在目标特征为非平凡时，最后一个均值的相位才以严格正系数进入。

