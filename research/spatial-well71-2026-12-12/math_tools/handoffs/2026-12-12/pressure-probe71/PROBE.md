# 非交换群的局部读数在 \(\beta\) 量级分离

采用 [MARGINAL](MARGINAL.md) 的盒、图和常值背景。令 \(\pi_{\mathfrak g}\) 为归一实 Hilbert–Schmidt 内积到实 Lie 代数的正交投影，\(e_a\) 是其正交归一基。记
\[
   \Theta(X,Y,Z)=\langle X,[Y,Z]\rangle,\qquad
   f_{abc}=\Theta(e_a,e_b,e_c),\qquad
   c_{\mathfrak g}=\sum_{abc} f_{abc}^2 .
\]
\(\Theta\) 全反对称，\(c_{\mathfrak g}>0\) 恰在 Lie 代数非交换时成立。以下取 \(c_{\mathfrak g}>0\)。所有计算都保留原表示和原价格 \(s(U)=|I-U|^2/2\)。

## 1　同一非线性读法

记四根格基向量为 \(\hat 1,\ldots,\hat 4\)。约定有向单位面先沿较小轴正走，再沿较大轴正走，然后依次逆走。以 \(d_i\) 表三条单位小圈的有号边表，逆边记在对应正边上，系数为负。

| 边表 | 起点 | 步序 |
|---|---|---|
| \(d_1\) | \(0\) | \(1,3,-1,-3\) |
| \(d_2\) | \(\hat 1\) | \(2,4,-2,-4\) |
| \(d_3\) | \(\hat 1+\hat 2\) | \(-1,-3,1,3\) |

三表各自无散度且各方向总和为零。令 \(C_0\) 为普通格旋度，\(c_i(p)=(C_0d_i)_p\)。只保留至少一个 \(c_i(p)\ne0\) 的面。从根走到该面基点的有号轴序最短路记为 \(\Gamma_p\)，按 \(1,2,3,4\) 依次走，同一个面在三份读数中使用同一路径。以 \(P_p\) 表原面积，\(U_{\Gamma_p}\) 表沿路的酉乘积。定义
\[
 \begin{split}
    Y_i(U)&=\sum_p c_i(p)\,
           \pi_{\mathfrak g}\big(U_{\Gamma_p}(P_p(U)-I)
                                                U_{\Gamma_p}^{*}\big),\\
    H_\tau(U)&=\tau^{-3}\Theta(Y_1(U),Y_2(U),Y_3(U)).
 \end{split}                                                       \tag{P6}
\]
三个 \(Y_i\) 在根处同时共轭，故 \(H_\tau\) 是原群规范不变量。每个读数使用 109 条不同的正边，包括逆走时对应的正边。取 \(k=k_m\to\infty,\ k=o(N)\) 个平移根，令各固定邻域两两不交，作用 Hessian 的邻接边也不跨两个邻域。可取在基本盒内离缝至少 5 格、各坐标间距为 12 的子网格。记 \(S_k=k^{-1/2}\sum_{j=1}^k H_{\tau,j}\)。

两律都用 (P6) 作用于真实群乘积。真实律为 \(\zeta\sim\lambda_m,\ y=\tau R\zeta\)，Gaussian 参照律为 \(\xi\sim\gamma,\ y=\tau R\xi\)，两者均在 \(U=e^y e^b\) 上读数。则
\[
 \boxed{\begin{aligned}
    S_k\quad &\Longrightarrow\mathcal N(0,s_{\mathfrak g}^2)
                          &&\text{在真实律下},\\
    S_k-\tfrac12 c_{\mathfrak g}\tau\sqrt k\quad
             &\Longrightarrow\mathcal N(0,s_{\mathfrak g}^2)
                          &&\text{在 Gaussian 参照律下},\\
   s_{\mathfrak g}^2&=46620\,c_{\mathfrak g}.
 \end{aligned}}                                                    \tag{P7}
\]
此处先确定极限分布的位置。两律用了相同的非线性读数，比较时不用在实际数据上分别减去不同的中心。下面逐项求出共同读法的二阶偏置及真实速度产生的反向位移。

## 2　局部展开和独立的首项

给定一个根，令 \(g_{i,b}(y)=Y_i(e^y e^b)\)。用 \(L_b\) 表原作用在 \(y=0\) 的**未压缩**边 Hessian，所以 \(D_b=\iota_E^*L_b\iota_E\)。对一般边表 \(z\) 定义
\[
    \langle e_a,\ell_i^b(z)\rangle
                      =\langle d_i e_a,L_b z\rangle .
\]
在 \(b=0\)，\(g_{i,0}'(0)=\ell_i^0\)，因 \(L_0=C_0^*C_0\) 且根路微分在单位面上消失。用 \(|b|=O(1/m)=O_K(\tau)\) 得
\[
 \begin{split}
 \tau^{-1}g_{i,b}(\tau z)
    &=\ell_i^b(z)+\tau\{t_i+a_i(z)+B_i(z,z)\}
                     +O(\tau^2(1+|z|_{\rm loc}^3)),\\
 t_i&=\tau^{-2}g_{i,b}(0),\quad
 a_i=\tau^{-1}(g_{i,b}'(0)-\ell_i^b),\quad
 B_i=\tfrac12 g_{i,0}''(0).
 \end{split}                                                       \tag{P8}
\]
这些有限模板的系数都一致有界。常值面与单位距离 \(O(|b|^2)\)，故 \(t_i\) 也有界。局部范数只涉及固定邻域。定长的酉乘积及其固定阶微分在所有实 Lie 代数输入上有界，余项可用积分 Taylor 公式。\(L_b\) 只耦合共面的边，这一步若先将 Hessian 投到横向空间，局部性将不再明显。

记 \(Z=R\xi,\ W=Rw(\xi)\)。每个坐标的任意固定阶矩一致有界，由 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md)、(P5) 前的二次方差和 \(R\) 的行范数。写 \(\ell_i=\ell_i^b(Z)\)。在根 \(j\) 处有
\[
   (\ell_i)_a=\langle u_{j,i,a},\xi\rangle,\qquad
                u_{j,i,a}=D_b^{1/2}(d_i e_a)\in E .
\]
因为 \(d_i e_a\) 完整落在 \(E\)，这里 \(d_i\) 已按根平移。不同根的 \(u\) 两两正交，内积即两份局部边表与 \(L_b\) 的配对。在同一根，
\[
 \langle u_{j,i,a},u_{j,h,c}\rangle
       =G_{ih}\delta_{ac}+O(\tau),\qquad
 G_{ih}=\langle C_0d_i,C_0d_h\rangle,\qquad
 G=\begin{pmatrix}36&0&1\\0&36&0\\1&0&36\end{pmatrix}.
                                                                    \tag{P9}
\]
逐面将 \((c_1,c_2,c_3)\) 的外积相加可得此表，见 [有号面枚举](check.py)。每条小圈本身给 \(4^2+4\cdot5=36\)。故
\[
                 F_j(\xi)=\Theta(\ell_1,\ell_2,\ell_3)
\]
在各根独立，均值为零，固定矩有界，方差趋于 \(\det(G)c_{\mathfrak g}\)。确实在极限 Gram 表中，根内任一相互配对均给重复颜色指标而消失，余下六个跨副本配对按 \(\Theta\) 的反对称性给行列式。于是 \(k^{-1/2}\sum F_j\) 趋于 (P7) 的零均值正态，亦可逐根作特征函数二阶展开，三阶总误差 \(O(k^{-1/2})\)。该量只读至多 \(3k\dim G=o(N)\) 个线性方向，由 (P3) 在 \(\omega_m\gamma\) 下有同一极限。

对每个根，在原 Gaussian 输入中使用 (P8)。下标的循环求和按 \((i,h,n)=(1,2,3),(2,3,1),(3,1,2)\)。记
\[
   U_j=\sum_{\rm cyc}\Theta(t_i+a_i(Z)+B_i(Z,Z),\ell_h,\ell_n),
       \qquad V_j=\nabla F_j(\xi)\cdot w(\xi).
\]
则在 \(\gamma\) 下任一固定 \(L^p\) 中，
\[
 \begin{array}{ll}
 H_{\tau,j}(e^{\tau Z}e^b)
       = F_j+\tau U_j+O_p(\tau^2),\\
 H_{\tau,j}(e^{\tau Z+\tau^2 W}e^b)
       = F_j+\tau U_j+\tau V_j+O_p(\tau^2).
 \end{array}                                                       \tag{P10}
\]
第一行读参照律，第二行读试变换。两行均计入同一个 \(U_j\)。余项汇总后至多 \(C_p\tau^2\sqrt k=o(1)\)，因 \(N\asymp\tau^{-4}\)。

## 3　非线性读法的偏置

由 (P9) 与反对称性，\(t_i\) 项期望为 \(O(\tau)\)。\(a_i(Z)\) 项为奇次，均值为零。计算 \(B_i\) 项时，用
\[
     E[Z_e(\ell_h)_a]=(d_h)_e e_a
\]
这一精确恒等式，它来自 \(R u_{j,h,a}=d_h e_a\)。两份 \(\ell\) 自相配对仍只给 \(O(\tau)\)。两种交叉配对给
\[
 E U_j=\sum_{\rm cyc}\sum_{a,c}
       \Theta\big(g_{i,0}''(0)[d_h e_a,d_n e_c],e_a,e_c\big)+O(\tau).
                                                                    \tag{P11}
\]
只须算有限词的二阶系数。对有向词每次走边，取其有号三维增量 \(D_r=((d_1)_r,(d_2)_r,(d_3)_r)\)，令
\(c=\sum_r D_r,\ J=\sum_{r<s}D_r\times D_s\)。
二阶乘积的对称矩阵部分在 \(\pi_{\mathfrak g}\) 下为零，因为 Lie 代数矩阵均反 Hermitian。余下为 \(\frac12\sum_{r<s}[z_r,z_s]\)。所以 (P11) 中一个面的贡献等于
\[
                         \tfrac12 c_{\mathfrak g}\,c\cdot J .
\]
这里 \(c=(c_1(p),c_2(p),c_3(p))\) 由面本身决定。若加上共同根路和其逆，\(J\) 只增加 \(2(\sum_{\Gamma_p} D_r)\times c\)，点积保持不变。

若单位面未同时碰到三个边表，则其全部增量缺少同一个坐标，\(c\cdot J=0\)。同时碰到 \(d_1,d_3\) 的只有原点的 \(1,2\) 面。确实两圈分居第 2 坐标为 0、1 的两层，连接它们的单位面必须以平行对边分别落在两圈上。沿第 3 方向的边在两圈上的第 3 坐标区间分别为 \([0,1]\)、\([-1,0]\)，不能相对。沿第 1 方向的边仅在第 3 坐标为零时可以相对。在该唯一面上四个增量依次为三个正单位基向量和零，\(c\cdot J=1\)。故
\[
                           E U_j=c_{\mathfrak g}/2+O(\tau).        \tag{P12}
\]

各 \(U_j\) 是有界系数的局部 Gaussian 多项式。按 [FOURIER (13)](../variance62/FOURIER.md)，两处协方差绝对值至多
\(C(1+\operatorname{dist}(j,j'))^{-2}\)，因为中心化后的配对至少有一条跨邻域边。距离按两个根的周期距离读。对每个根，其余 \(k\) 个不同格点的这份权重之和至多 \(C\sqrt k\)，在半径 \(k^{1/4}\) 处分开即可。于是
\[
        \operatorname{Var}(\tau k^{-1/2}\sum_j U_j)
                       \le C\tau^2\sqrt k=o(1).                   \tag{P13}
\]

## 4　真实三次作用的位移

由 [OUTPUT (2)](../spatial-pressure68/OUTPUT.md) 的 \(\operatorname{div}v=0,\ \xi\cdot v=P(\xi)=-V_{b,3}(R\xi)\)，Gaussian 分部积分给
\[
         E[\nabla F_j\cdot v]=E[F_j P].
\]
\(P\) 在完整 Gaussian 上为纯三次 Wick 多项式，因其一次正规项平移不变而 \(E\) 无不动向量。按 \(F_j\) 的三条线性腿配对，右端等于
\[
      -\sum_{a,c,d} f_{acd}
       \,\partial^3 V_{b,3}[d_1 e_a,d_2 e_c,d_3 e_d].
\]
把 \(b\) 换成零仅付 \(O(\tau)\)，因三根物理腿支架有限，\(|b|=O(\tau)\)。普通单位背景下每面三次项为
\[
          \tfrac12\left\langle\sum_r z_r,
                                  \sum_{r<s}[z_r,z_s]\right\rangle ,
\]
由实面价 \(\frac12|P_p-I|^2\) 和第 3 节的矩阵乘积展开得到。只有上述唯一面可以含全部三腿，三微分为 \(f_{acd}/2\)。在 \(w\) 中还须扣去 \(v(x)\)。每个 \(u_{j,i,a}\) 的低频投影至多 \(C_B/(m\sqrt N)\)，因为 \(d_i\) 是固定支架，\(D_b^{1/2}\) 在低频上至多 \(C_B/m\)。\(v(x)\) 是中心二次式，必须与 \(\nabla F_j\) 上的两根低频投影交叉配对，代价至多 \(C_B/(m^2 N)\)，由 [INPUT (F8)](../pressure-ghost70/INPUT.md) 的极化界。故
\[
                              E V_j=-c_{\mathfrak g}/2+O(\tau).     \tag{P14}
\]

这里 \(V_j\) 含非局部速度，不能按局部支架直接宣称独立。固定一组循环与颜色指标，写其单项为
\[
    \langle a_j,w\rangle\,\langle b_j,\xi\rangle\langle c_j,\xi\rangle
\]
其中三类向量都取自 (P9)，跨根正交。令 \(M_j\) 为第一因子的二次 Wick 对称矩阵，则
\(\|\sum_j \alpha_j M_j\|_{\rm HS}^2\le C\sum_j|\alpha_j|^2\)
由 \(Eww^*\preceq C I\) 和 \(a_j\) 的正交性。对各根求和后，四次正规张量在对称化前为
\(\sum_j M_j\otimes b_j\otimes c_j\)，其范数平方为 \(O(k)\)。二次正规项只有固定倍数的
\[
 \sum_j M_j b_j\otimes c_j,\qquad
 \sum_j M_j c_j\otimes b_j,\qquad
 \sum_j\langle b_j,c_j\rangle M_j .
\]
前两项各有一根正交腿，末项用上面的矩阵和界。故同样都是 \(O(k)\) 的范数平方。对称化不会增大范数。全部指标仅固定多个，所以
\[
              \operatorname{Var}(\tau k^{-1/2}\sum_j V_j)
                                      \le C\tau^2 .                \tag{P15}
\]
合并 (P10)–(P15)，两行与各自首项加位置常数的差在 \(\gamma\) 下依概率趋零，包含 \(O(\tau^2\sqrt k)\) 的两份期望误差。由 (P1) 一致可积，第二行的这一概率结论可移到 \(\omega_m\gamma\)。第 2 节的首项在该加权输入下仍有同一极限，再按 (P1) 换回真实律，证得 (P7)。本证明只用概率收敛转移误差，没有把加权高次矩当作已知。

## 5　全变差的可见分离

当 \(k\tau^2\to\lambda\in(0,\infty)\)，以 \(S_k\) 超过两极限均值的中点为事件，两律在这些局部读数上的全变差满足
\[
   \liminf d_{\rm TV}\ge
       2\Phi_{\rm N}\!\left(\frac{c_{\mathfrak g}\sqrt\lambda}
                                   {4s_{\mathfrak g}}\right)-1>0,
                                                                  \tag{P16}
\]
其中 \(\Phi_{\rm N}\) 是标准正态分布函数。若 \(k\tau^2\to\infty,\ k=o(N)\)，同一中点检验的两种错误概率均趋零，全变差趋一。对 \(SU(2)\) 的标准二维表示，归一度量给 \(c_{\mathfrak g}=24\)，共同偏置为 \(12\tau\sqrt k\)，方差为 \(1\,118\,880\)。交换群的此读数恒零，不作分离结论。
