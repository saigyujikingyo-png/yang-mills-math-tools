# 真实末步的局部可读阈值与临界高斯比较

令 \(\Lambda_w=\{0,\ldots,w\}^4\) 为末步**输出**粗格盒，\(w\) 计粗步，\(F\) 只读两端均在该盒的输出边。要求 \(F\) 对盒内每个顶点的独立规范不变。记 \(K^*F(U_N)\) 为同一原场上的真回拉。以下对实值 \(|F|\le1\) 取上确界，\(g=\dim G\)，\(\ell=\log(2+\beta)\)，\(J\) 为末步的卷积次数。群非平凡时有下列阈值。

* 当 \(w=o(J^{1/3})\)，整盒轨道与原场的互信息趋零，所有这样的回拉的方差一致趋零。
* 当 \(w/J^{1/3}\to c\in(0,\infty)\)，方差上确界有一个严格正的极限，见 (301)。该极限只涉及六份 Lie 代数坐标的高斯观测。
* 当 \(w/J^{1/3}\to\infty\)，可在该盒中读出原场上一组局部面量的全部有界 Lipschitz 同时共轭不变函数，回拉均方误差趋零。方差上确界趋于一。

最后两项给出 [LAST (242)](LAST.md) 不可无条件延伸到增大支撑的反向见证。它们不说明这类短程读数具有慢时间动力学。

## 1　六个常二形式及其最小势

在 \(\Lambda_w\) 取自由边界的边、面差分 \(d_0,d\)。对每个面向 \(\alpha=(i,j),i<j\)，令 \(C^\alpha\) 取值一于该向全部正面，其他取零。定义实边表 \(B^\alpha\) 由
\[
                  d B^\alpha=C^\alpha,\qquad d_0^* B^\alpha=0 .
\]
具体地，在该向的二维方盒取 \(w\times w\) 个面，令 \(T_2\) 为这些面上的 Dirichlet Laplace 正算子。取二维边表 \(d_{\rm 2D}^* T_2^{-1}{\bf1}\)，在另两坐标上作常数延拓，其他边分量置零。二维面上 \(d_{\rm 2D}d_{\rm 2D}^*=T_2\)，可直接按共享边逐项核算，故满足方程。所有势之差为顶点梯度，因为零环流可沿轴序从原点积分，各种路径按单位面交换一致。于是 \(B^\alpha\) 是唯一最小二范数解。

不同面向的 \(B^\alpha\) 正交。对只属于其中一个面向的坐标反射，两个解因唯一性分别变号和保持，内积只能为零。六者模长相同，记
\[
 \begin{split}
 m_w^2&=(w+1)^2\langle{\bf1},T_2^{-1}{\bf1}\rangle,\qquad
                    b^\alpha=B^\alpha/m_w,\\
 \lim_{w\to\infty}m_w^2/w^6
        &= b^2=\frac{64}{\pi^6}
                   \sum_{\substack{k,l\ge1\\k,l\ {\rm odd}}}
                       \frac{1}{k^2 l^2(k^2+l^2)}>0 .
 \end{split}                                                       \tag{293}
\]
证明 \(T_2\) 的归一正弦基按两轴取积。单轴常量与第 \(k\) 个基向量配对为
\(\sqrt{2/(w+1)}\cot(k\pi/(2(w+1)))\) 当 \(k\) 奇，偶数时为零。特征值为
\(4(\sin^2(k\pi/(2(w+1)))+\sin^2(l\pi/(2(w+1))))\)。
代回，按 \(\cot u\le 1/u,\ \sin u\ge 2u/\pi\) 作统一可和控制，得到极限。

## 2　任意盒读数的真输入量

以盒原点为 \(X\)，用 [SMOOTH (289)](SMOOTH.md) 的共同 Coulomb 框架定义六个原场量
\[
       \sigma=(\sqrt\beta J)^{-1},\qquad
       X_\alpha=\sigma^{-1} f_{0}(p_\alpha),\quad
                 p_\alpha=\text{原点的正粗面}.
\]
以下 \(X=(X_\alpha)_\alpha\) 总指这一向量。它是原场的确定函数，受原规范变换时按原点作共同伴随旋转。确实锚定规在变换后由唯一性只差此整体旋转，截断也不变。由 [LAST (238)–(240)](LAST.md) 及 [LOOP (211)–(212)](LOOP.md)，
\[
          X\ \Rightarrow\ \Gamma\sim {\cal N}(0,vI_{6g}),
       \qquad v=\frac9{2\pi^2},\qquad \sup_N E|X|^m<\infty            \tag{294}
\]
对每个固定 \(m\) 成立。矩收敛到高斯矩蕴含此弱收敛，可由各固定线性组合的指数特征函数作偶阶 Taylor 余项并用高斯偶矩验证。

对给定的 \(Q\) 表，从原点到 \(x\) 的固定轴序积记 \(h_x(Q)\)，将每键旋到
\(R_e=h_x(Q)Q_e h_y(Q)^{-1}\)。
这是一条基于原点的闭路。将最后一步移到对应的轴序位置，仅需 \(Cw\) 次单位面交换。记该填充在面向 \(\alpha\) 的带号总重数为 \(a_e^\alpha\)，则
\[
       |a_e^\alpha|\le Cw,\qquad d a^\alpha=C^\alpha .
\]
第二式可对任一常曲率势作加性闭路积分，轴序的端点项在单位面上相消。由 (290) 和 (289) 的一阶差分，在 \(w\le J^{3/8}\) 有
\[
   \left\| R_e-\exp\left(\sigma\sum_\alpha a_e^\alpha X_\alpha\right)
                                                      \right\|_2
       \le C\left(\frac{w^2\sigma}{\sqrt J}
                     +\frac{w^2 H^2\ell^4}{\beta}\right)
                                            +O(\beta^{-\infty}).     \tag{295}
\]
将每个面平移回原点需 \(O(w)\) 次差分，填充只需 \(O(w)\) 个面。这里的卷积平滑性用于线性项；非线性部分仍按原核的真实闭路上端计算。

在尚未限制 \(w\le J^{3/8}\) 时，只要盒能在周期中无重复地放下，还可直接由 [LAST](LAST.md) 的单位面二阶矩及上述 \(Cw\) 张面得到 \(\|R_e-I\|_2\le Cw\sigma\)。对输出同时作 \(h_x(Q)\) 规范旋转，再与纯乘积噪声比较，[DENSITY §4](DENSITY.md) 的 KL 界给
\[
      I(U_N;[V|_{\Lambda_w}])
            \le I(Q;[V|_{\Lambda_w}])
                         \le C b_0 w^6/J^2 .                       \tag{296}
\]
此处方括号表示盒内轨道。还可把右端作为旋转后表对纯噪声的平均相对熵上端，故所有有界轨道读数距纯噪声平均的均方误差至多其两倍。第一项阈值结论随即成立。

## 3　消去纯梯度后的通道比较

设 \(w=o(J^{3/8})\)，包括下文临界尺度。写
\[
    a^\alpha-B^\alpha=d_0\chi^\alpha,\quad\chi^\alpha(0)=0,\qquad
               t_w=\frac{\sqrt{b_0}\,m_w}{J}.
\]
按 \(m_w\le C w^3\)，沿树积分给 \(\|\chi^\alpha\|_\infty\le C w^4\)。在 \(R_e\) 基础上再用顶点旋转
\(k_x=\exp(\sigma\sum_\alpha\chi^\alpha(x)X_\alpha)\)。
令 \(\widetilde Q_e=k_xR_e k_y^{-1}\)。对封闭小量的一阶乘积展开，余项可按各生成元模长总和的平方全局上控，因为超过一时两群元的距离有界。由 (294) 的四阶矩和 (295)，
\[
       E\,\kappa\sum_e
      \left|\widetilde Q_e-
           \exp\left(\sigma\sum_\alpha B_e^\alpha X_\alpha\right)\right|^2
        \le C\left[\frac{w^8}{J^3}
             +\frac{w^8 H^4\ell^8}{\beta}
             +\kappa w^{20}\sigma^4\right]+O(\beta^{-\infty})
        =o(1).                                                      \tag{297}
\]
第二项由 (216) 至多 \(C w^8 J^4\ell^{-8}=o(1)\)，第三项因 \(w\) 只到对数幂而小。给定 \(U_N,Q\) 旋转真实输出，噪声仍为相同乘积律；由单键 KL 和 Pinsker，平均总变差趋零。再把标签积分回去，比较核仅需原场的 \(X\)。

可将上式比较核进一步换成如下高斯构造，仍为按原场平均的总变差 \(o(1)\)。令 \(\xi_e\) 为各边独立标准 Lie 高斯，独立于原场，置
\[
          \mathcal V_e=
             \exp\left(\frac{\xi_e+t_w\sum_\alpha b_e^\alpha X_\alpha}
                              {\sqrt\kappa}\right).
                                                                    \tag{298}
\]
这里独立只用于比较核。具体验证单键 \(n\exp(v_1/\sqrt\kappa)\) 与 \(\exp((\xi+v_1)/\sqrt\kappa)\) 的比较。先限制 \(|X|\le\ell\)，由 (294) 丢掉概率 \(o(1)\)。因 \(w\le J^{3/8}\) 且 \(\sum_e |b_e^\alpha|^2=1\)，所有 \(|v_1|\le C\ell^2\)。在单位元对数图中取 \(z=\sqrt\kappa\log V\)，\(|z|\le\ell^4\)。归一密度除以平移高斯密度的比为
\(1+O(\ell^C/\sqrt\kappa)\)。这是由
\[
       \kappa s_G(e^{z/\sqrt\kappa}e^{-v_1/\sqrt\kappa})
                 =|z-v_1|^2/2+O(\ell^C/\sqrt\kappa)
\]
以及指数 Haar 密度在零点的光滑正值直接得到。归一常数用 \(v_1=0\) 时同一展开，在 \(\ell^4\) 外以局部二次下界和远离单位元的正价格下界估计，尾至多 \(C\kappa^{g/2}e^{-c\ell^8}\)。平移后保留同型尾。高斯对数图外的多值回绕总质量也在这个上端内。全盒仅有 \(O(w^4)\) 个键，求和后仍为 \(o(1)\)。这一步没有对整周期作乘积近似。

## 4　有限维观测与反向提取

用 \(N\sim{\cal N}(0,I_{6g})\) 写
\[
               {\cal P}h(y)=E h(N+y).
\]
对任一有界盒内规范不变 \(F,\ |F|\le1\)，存在 \(|h_F|\le1\) 的 Borel 函数，在六个 Lie 向量的共同伴随旋转下不变，使
\[
          \sup_F\|K^* F(U_N)-{\cal P}h_F(t_w X)\|_2=o(1).
                                                                    \tag{299}
\]
确实 (298) 中
\(N_\alpha=\sum_e b_e^\alpha\xi_e\) 为六份独立标准向量，余下正交补 \(\xi^\perp\) 与它们独立。定义 \(h_F(y)\) 为在
\(\exp((\xi_e^\perp+\sum b_e^\alpha y_\alpha)/\sqrt\kappa)\)
上对 \(F\) 取余下高斯平均。共同共轭不变性由 \(F\) 及高斯等距性得到。按 (297)–(298) 的平均总变差，所有输出上的测试都有共同 \(L^1\) 误差，在有界条件下即得 (299)。

反向地，对任一有界 Lipschitz 同时共轭不变 \(h\)，可直接使用真正输出 \(V\)。令
\[
 \widehat Y_\alpha(V)=\sqrt\kappa\sum_e b_e^\alpha\,
                  \Pi\big(h_x(V)V_e h_y(V)^{-1}-I\big),
 \qquad F(V)= h(\widehat Y(V)).
                                                                    \tag{300}
\]
这里 \(h_x(V)\) 指前面的轴序路径积，与测试函数 \(h\) 无关。该向量只在原点共同共轭，故 \(F\) 为合格读数。在 (298) 的高斯构造中，展开长 \(O(w)\) 的各条闭路。线性项里树的两端路径和形成顶点梯度，由 \(d_0^* b^\alpha=0\) 完全消掉，剩余恰为
\(N_\alpha+t_w X_\alpha\)。每条闭路在乘以 \(\sqrt\kappa\) 后的二阶余项的二范数至多
\(C w^2(1+t_w)^2/\sqrt\kappa\)，用 (294) 的四阶矩及高斯矩即可，对任意长度的指数乘积可沿共同参数求两次导数控制余项。再乘
\(\sum_e|b_e^\alpha|\le Cw^2\)，得整体 \(o(1)\)。由 Lipschitz 性、条件 Jensen 和相同总变差比较，(300) 满足
\(\|K^*F-{\cal P}h(t_w X)\|_2=o(1)\)。
对一致有界、一致 Lipschitz 的变动测试也成立。

## 5　临界上确界和超临界恢复

当 \(w/J^{1/3}\to c\in(0,\infty)\)，有 \(t_w\to t=\sqrt{b_0} b c^3\)，且
\[
 \boxed{\quad
 \lim_N\ \sup_{\substack{|F|\le1\\F\ {\rm 盒内规范不变}}}
           \operatorname{Var}(K^*F)
      =
      \sup_{\substack{|h|\le1\\h\ {\rm 同时共轭不变}}}
           \operatorname{Var}_\Gamma\big({\cal P}h(t\Gamma)\big)>0 .
 \quad}                                                            \tag{301}
\]
上端由 (299)，因为 \({\cal P}h\) 对所有 \(|h|\le1\) 统一 Lipschitz，平移高斯密度的一阶导数可积。由 (294) 对这种统一有界、统一 Lipschitz 函数的均值及平方均值可一致取极限，例如先用紧性截到大球，再用有限网。下端用 (300)，并将右侧任意 Borel \(h\) 在 \(N+t\Gamma\) 律下用有界 Lipschitz 函数依二范数逼近，再按共同群作用 Haar 平均。这个平均保持上端且不增加逼近误差。取 \(h(y)=e^{-|y|^2/2}\) 得
\({\cal P}h(t\Gamma)=2^{-3g}e^{-t^2|\Gamma|^2/4}\)，其方差严格正。

对半单群，(301) 右端还至多
\[
                         \left(\frac{t^2v}{1+t^2v}\right)^2.
\]
将 \(N+t\Gamma\) 和 \(\Gamma\) 分别标准化，两者对应分量相关系数为 \(\rho=t\sqrt v/\sqrt{1+t^2v}\)。高斯条件期望在总阶数 \(k\) 的 Hermite 空间上的乘数为 \(\rho^k\)，由指数生成函数逐项积分即可。Hermite 多项式稠密可由与全部多项式正交的函数乘高斯密度后，其指数变换全纯且所有系数为零推出。一次空间上同时共轭不变向量为零，因为半单 Lie 代数中心为零。去掉常量后最大平方乘数为 \(\rho^4\)，且输入方差至多一。

最后若 \(w/J^{1/3}\to\infty\)，只取子盒
\(w'=\min(w,\lfloor J^{17/48}\rfloor)\) 即可，有 \(w'=o(J^{3/8})\) 且 \(t_{w'}\to\infty\)。在 (300) 改用 \(h(y/t_{w'})\)，则真实回拉与 \(h(X)\) 的二范数误差趋零，因为 \(N/t_{w'}\to0\)。以 \(|\Gamma|\) 的中位数为界的两号函数可以由值域 \([-1,1]\) 的固定 Lipschitz 函数在高斯律中任意逼近。先取极限再提高逼近精度，方差上确界趋于一。此处的高方差来自末步原场的短程预测面，不是从固定物理支撑或固定能量的慢观测反推而来。
