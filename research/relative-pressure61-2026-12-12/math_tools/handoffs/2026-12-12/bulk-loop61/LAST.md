# 原轨迹最细一步的预测闭路与实际粗读数

本页使用 [SOURCE](SOURCE.md) 的同一历史，\(N\) 为最细层，\(L,J,H,b_0\) 为 \(N\to N-1\) 的参数，\(\beta=\beta_{N,p}(N)\)，\(\ell=\log(2+\beta)\)。固定 \(5<q<11/2\)，在 [LOOP](LOOP.md) 取 \(R=\lfloor\sqrt\beta\,\ell^{-q}\rfloor\)。固定有限组粗格闭走线 \(\Gamma\)，公共起点置为原点，以粗格单位记录位置和有向次数 \(c_{s,i}^\Gamma\)。可以自交、重复、共边。原周期最终足够大使所用图及局部提升都无绕圈。先讨论真实核的预测，再加上实际惩罚噪声。

## 1　原闭流的精确线性首项

把 \(\Gamma\) 的每个粗步按方向变成 \(L\) 个原步，得到细格路 \(\Gamma^L\)。令
\[
             j^\Gamma=\sum_x w(x)j_{\Gamma^L+x},\qquad
             \mathcal A_{ij}^\Gamma=\sum_s s_j c_{s,i}^\Gamma .     \tag{238}
\]
粗格中 \(s\) 为整数坐标。闭性给 \(\sum_s c_{s,i}^\Gamma=0\)，\(\mathcal A\) 是反对称矩阵，后者可沿路径对 \(s_i s_j\) 的差分求和，\(i=j\) 时还用总方向次数为零。该矩阵只依带号投影面积，与起点平移无关。若反转路径则整体取负。

令 \(Q_\Gamma\) 为真实一步核给定原场后所选标签的预测环积。由 (216)，全部参与补丁最终都在 [LOOP](LOOP.md) 的中心半宽 \(R/4\) 内。在该文高概率好集上选锚在原点的共同框架，记细边的 Lie 坐标为 \(A_e\)，\(a_{\rm loc}=C\ell^2/\sqrt\beta\)。由 [FRAME (218)](FRAME.md)，这些补丁都选最优分支，标签对所求预测没有影响。由 (215) 的一阶方程，
\[
 \Pi(Q_b-I)=\sum_x w(x)
       \left(\phi_s(x)-\phi_t(x)+\sum_{r=0}^{L-1}A_{Ls+x+r\hat i,i}\right)
                                     +O((Ha_{\rm loc})^2).
\]
这里 \(\phi_s=\Pi(h_s-I)\)，粗起点 \(s\) 在细格上为 \(Ls\)。该式先对连接子积及 \(Q_b^{-1}\) 展开，余项按各路径的一阶增量绝对和的平方计。逆向粗边的 Lie 投影变号。对闭路再展开一次；同一站点的 \(\sum w\phi_s\) 对所有相邻键都相同，故完全抵消。因框架在原点为一，闭路仍在原坐标中。于是对任意固定 \(m\) 有
\[
 \left\|\sqrt\beta\,\Pi(Q_\Gamma-I)
          -\sqrt\beta\,\tau\sum_e j^\Gamma(e)A_e\right\|_m
         \le C_{\Gamma,m} H^2\ell^4/\sqrt\beta+O(\beta^{-\infty}).
                                                                    \tag{239}
\]
坏事件上按真实标签分支抽取即可，紧性和 [LOG](LOG.md) 的坏概率足够。没有将共享的站点标签、细边或输入场各自另抽。

## 2　卷积后只留下带号面积

仍写 \(G_0^\infty=(-\Delta)^{-1}\)。则
\[
 \boxed{\quad
   J^2\langle j^\Gamma,G_0^\infty j^{\Gamma'}\rangle
            \longrightarrow \frac{9}{4\pi^2}
                       \sum_{i,j=1}^4\mathcal A^\Gamma_{ij}
                                         \mathcal A^{\Gamma'}_{ij}.
       \quad}                                                      \tag{240}
\]
证明取 Fourier 变量 \(\theta\in[-\pi,\pi]^4\)，变换采用正指数。令
\[
 D_L(v)=\sum_{r=0}^{L-1} e^{irv},\quad
 \varphi_L(v)=\frac{\sin(Lv/2)}{L\sin(v/2)},\quad
                 p_i^\Gamma(v)=\sum_s c_{s,i}^\Gamma e^{i s\cdot v}.
\]
则
\[
       \widehat j^\Gamma_i(\theta)
             =\prod_{b=1}^4\varphi_L(\theta_b)^J\,
                                  D_L(\theta_i)\,p_i^\Gamma(L\theta).
\]
用 \(u=L\sqrt J\,\theta\)。由 \(J\to\infty,\ L\to\infty\)，对固定 \(u\)，有
\[
 \prod_b|\varphi_L(u_b/(L\sqrt J))|^{2J}\longrightarrow e^{-|u|^2/12},
 \quad D_L(\theta_i)/L\to1,\quad
           \sqrt J\,p_i^\Gamma(L\theta)\to i(\mathcal A^\Gamma u)_i .
\]
这里最后一个 \(i\) 乘子为虚数单位。负 Laplace 的乘子 \(4\sum\sin^2(\theta_b/2)\) 与 \(|\theta|^2\) 在频率盒内可比，且在原点有相同首项。故 \(J^2\) 乘配对的极限为
\[
   (2\pi)^{-4}\int_{\mathbb R^4}e^{-|u|^2/12}
            \frac{(\mathcal A^\Gamma u)\cdot(\mathcal A^{\Gamma'}u)}{|u|^2}
                                    \,du .
\]
为核对极限，\(|p_i^\Gamma(v)|\le C_\Gamma |v|\)，\(|D_L|\le L\)，故缩放后除卷积因子外整个被积量一致有界。由 [SECOND (225)](SECOND.md) 的一维估计，在 \(|u_b|\le\pi\sqrt J\) 时该维可用 \(e^{-c u_b^2}\) 上控，在其余处以 \((\pi\sqrt J/|u_b|)^{2J}\) 上控，后一段总积分为 \(O(J^{-1/2})\)。因此可先取紧区极限再放大。最后用径向积分
\(\int e^{-|u|^2/12}du=(12\pi)^2\)，角平均贡献 \(1/4\)，得到 (240)。

取 \(s_i=1/J\) 用 [LOOP §2](LOOP.md)。对每个固定 \(\Gamma\) 有 \(M_i\le C_\Gamma L,\ D_i\le C_\Gamma L^2\)，从而
\[
   J\varepsilon_\beta L^2=o(\ell^{q-11/2}),\quad
   J\sqrt a\,L=o(\ell^{-2}),\qquad J H^2\ell^4/\sqrt\beta=o(1),
\]
其中 \(a=C_*\ell^3/\sqrt\beta\)。这正是用 \(q<11/2\) 的位置。由 (209)–(213)、(239)–(240)，给定中心半宽 \(\lceil\sqrt\beta\rceil\) 的原盒外信息，整列
\[
                    J\sqrt\beta\,\Pi(Q_\Gamma-I)
\]
的所有固定阶条件混合矩，在任意固定 \(L^m\) 中趋于同一中心高斯的相应矩。其协方差为 (240) 右端乘颜色恒等阵。尤其同一取向的固定平移粗面共享同一个极限。基本单位粗面的每个颜色方差为 \(9/(2\pi^2)\)。任意带号面积为零的固定闭走线在此归一化下趋零，包含多种自交或抵消的走线。该结论关于**预测**，尚未给输出噪声乘上 \(J\)。

## 3　惩罚噪声及任意有界局部读数

给定细场及标签，用 \(V_b=n_bQ_b\)，\(n_b\) 按 [SOURCE](SOURCE.md) 的实际惩罚密度。固定 \(\kappa=b_0\beta\)。对每个 \(b\)，
\(\sqrt\beta\Pi(n_b-I)\) 的所有固定矩收敛到协方差 \(b_0^{-1}I_g\) 的中心高斯矩。确实 \(s_G(n)=|n-I|^2/2\) 在局部正交指数坐标的首项为 \(|z|^2/2\)，概率 Haar 的局部密度在原点光滑严格正，固定邻域外价格有正下界。令 \(z=\beta^{-1/2}x\)，使用局部 \(s_G(e^z)\ge c|z|^2\) 作控制直接积分。不同原粗键的这些噪声在给定输入和标签后独立。把细场转到共同小规后，输出噪声按起点共轭，条件律不变。

由 (218) 和固定路径乘积展开，给定 \(U_N\) 时，\(\sqrt\beta\Pi(V_\Gamma-I)\) 的所有固定阶条件混合矩在任意固定 \(L^m\) 中趋于高斯矩，其协方差为
\[
                 \frac{1}{b_0}\sum_{s,i}c_{s,i}^\Gamma c_{s,i}^{\Gamma'} I_g.
                                                                    \tag{241}
\]
每个有向出现次数都使用同一根噪声；重复经过的项先按符号相加。预测项由 (239)–(240) 只有 \(O_{L^m}(1/J)\)，前缀对噪声的旋转误差为 \(O_{L^m}(Ha_{\rm loc})\)，纯噪声高阶误差为 \(O_{L^m}(\beta^{-1/2})\)。故 (241) 不把实际输出当成新的原 Wilson 律。

还可对一个**固定有限**连通粗图 \(\mathcal T\) 的任意有界规范不变 Borel 读数 \(B\) 作统一比较。令
\(m_B=E B((n_b)_{b\in\mathcal T})\) 为只含真实惩罚噪声的基准。若群半单，则
\[
  \left\|\sup_{|B|\le1,\ {\rm 规范不变}}
           |\mathcal K_N^* B(U_N)-m_B|\right\|_m
                                           \le C_{\mathcal T,m} J^{-2}. \tag{242}
\]
可将上确界理解为轨道上两概率测度的总变差范数，紧度量空间上的连续函数可取可数稠密子集。证明在好事件将预测 \(Q\) 按图的一棵确定生成树规范化，树边全为一，其他边为固定闭路的积，根在同一原点。该操作对规范不变期望无影响，因为每根噪声仅需共轭。令 \(R_b\) 为其余正规化链接，\(z_b=\log R_b\) 取小图。由 (239)–(240) 及 (218)，\(\|\sqrt\beta\,|z|\|_m\le C_m/J\)。对给定 \(z\)，取噪声输入 \(Q_b=e^{t z_b}\)，在 \(t=0\) 的期望导数为零，因为同时共轭不变且半单 Lie 代数无伴随不变线性泛函。二阶导数在 \(t\in[0,1]\) 的绝对值至多 \(2\kappa\sum_b|z_b|^2\)。对密度求两次导数，得对数导数平方与对数二次导数，前者的积分用 [PULLBACK (232)](PULLBACK.md) 的 Fisher 界，后者由价格冻结方向二阶导数上端直接得到。Taylor 和坏事件的 \(2\) 上界即证 (242)。断开的有限图可逐个分量用同一证明。

式 (242) 对最后一次推送的固定粗图成立。若固定物理层 \(k\) 后令 \(N\to\infty\)，真实 \(B_{N-1}\) 的图通常随 \(N\) 增大，不能将 (242) 的常量当成固定。对这类输入转用 [PULLBACK (233)–(237)](PULLBACK.md) 与 [RESPONSE](RESPONSE.md)。
