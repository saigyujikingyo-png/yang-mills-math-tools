# 裸磁面从未来一格解冻到整条时间列，外部预测方差还剩多少

在原四维各向同性纯 \(SU(2)\) Wilson 格上，固定一个 \(xy\) 磁面 \(p\)，记 \(f=\operatorname{ReTr}U_p/2\)。先积分它的四条边 \(D\)，再把右侧 \(y\) 边在未来一格的平行边 \(e\) 加入内部。写 \(R(S)=\operatorname{Var}\mathbb E[f\mid\text{\(S\) 以外的全部边}]\)。当 \(\beta\to\infty\)、四个周期均至少为 \(\beta^{1/20}\)，有
\[
 \beta^2R(D)\longrightarrow\frac1{216},\qquad
 \beta^2[R(D)-R(D\cup\{e\})]\longrightarrow\frac{1285}{216\cdot17161},
 \qquad
 \frac{R(D)-R(D\cup\{e\})}{R(D)}
       \longrightarrow\frac{1285}{17161}=0.0748790863\ldots .
 \tag{1}
\]
沿同一列继续解冻未来第二格的平行边，这一步只移除当时剩余方差的 \(0.23374855\ldots\%\)。所有极限使用真实周期平衡律。这里的解冻把新边连同此前内部一起作完整条件积分。一般有限块的 Maxwell 投影公式已在四面星工作稿给出，下面将它落实到实际观测的邻边，并给单面的一种核验途径。[此前固定裸耦合的方差下界和实测](wilson_exchange_parity.md) · [有限块外部预测方差公式 (5)](star_exterior_transfer.md#67-边条件积分及真实外壳平均)

## 用一个面的能量矩消去条件外场

令 \(Y=\beta(1-f)\)。原格上 \(\sup_{\beta,\Lambda}\mathbb E e^{Y/2}<\infty\) 对上述大 \(\beta\) 和周期成立。逐轴正转移给该期望上界 \([Z(\beta/2)/Z(\beta)]^{1/V}\)，其中 \(V\) 是站点数。已有的配分树计数把其对数界为 \(C+6\log\beta/V\)。于是 \(\operatorname{Var}(\mathbb E[f\mid\mathcal G])\le\operatorname{Var}(f)=O(\beta^{-2})\) 对任一外部信息 \(\mathcal G\) 成立。局域曲率的原格弱耦合比较还给 \(Y\Rightarrow\chi^2_3/4\)，指数矩使 \(\mathbb E Y\to3/4,\ \operatorname{Var}Y\to3/8\)。此处沿用工作区的全格平衡曲率推导。[单面指数矩与树计数](plaquette_spreading.md#单面稀疏面集及联合矩) · [单面 Maxwell 律和原格矩](equilibrium_curvature.md#局域标量的联合近似)

对固定内部边集 \(S\) 取所有与它相接的基本面，记 \(d_S\) 为这些有向面的边界对 \(S\) 的整数关联矩阵。写 \(g_p\) 为中心面对应的行向量，并置
\[
 H_S=d_S^\top d_S,\qquad \kappa_S=g_pH_S^{-1}g_p^\top,\qquad
 w_S=\tfrac12-\kappa_S .
\]
在本文各图形中，每条内部边可从其余三边已冻结或已控制的面依次控制。通常每条边各有一个只读该内边的面。一次加入五条邻边时，先用各自的面控制新增边和原来的另三边，再用一张共用面控制原右边。这样 \(H_S\) 正定，无额外的内部纯规范方向。中心能量的条件 Gaussian 形式为 \(|m+\sqrt{\kappa_S}Z|^2/2\)，其中 \(Z\) 是三维标准正态，\(m\) 随真实外部改变。对每个 \(m\) 都有
\[
 \operatorname{Var}(|m+\sqrt{\kappa_S}Z|^2/2)
 =2\kappa_S\,\mathbb E(|m+\sqrt{\kappa_S}Z|^2/2)-3\kappa_S^2/2 .
\]
因此单面有一个只需无条件一、二阶矩的公式
\[
 \beta^2 R(S)=\operatorname{Var}Y-2\kappa_S\,\mathbb E Y
          +3\kappa_S^2/2+o(1)
       \longrightarrow \tfrac32 w_S^2 .                         \tag{2}
\]

条件比较可在固定的小盒直接验证。在包含所有接触面的更大可缩格盒上用轴向生成树定规。一条弦的闭路只需有限个共轭面填充。对任意 \(M\)，由上述单面指数尾，除去概率 \(O_{M,S}(\beta^{-M})\) 的事件，可将所有参与的外边规范为 \(\exp(b_i/\sqrt\beta)\)，其中 \(\max|b_i|\le K=C_{M,S}\sqrt{\log\beta}\)。把“存在这样的外边规范”作为好外部事件，只依赖冻结变量。全场的树规范只用来证明此事件的概率。条件积分对所有固定的顶点规范变换协变。

在这种外部，内部链接采用 \(x_i=\sqrt\beta\log U_i\)。从前述逐边控制和双不变弦距的三角不等式，受影响面的缩放作用至少为 \(c_S\sum|x_i|^2-C_S K^2\)，用到了 \(|\exp(X)-1|\ge2|X|/\pi\) 对 \(|X|\le\pi\) 成立。所有内边限在 \(|x_i|\le1\) 给条件配分下界 \(c_S\beta^{-3|S|/2}e^{-C_S(1+K)^2}\)。仿射 Gaussian 有相同的尾型，故两种归一分布均可截到 \(\max |x_i|\le C'_{M,S}\sqrt{\log\beta}\)，以任意指定逆幂控制遗漏概率及所需能量矩。在截断内，每面缩放作用与有向线性和平方的一半相差 \(O_{M,S}((\log\beta)^{3/2}/\sqrt\beta)\)，Haar 对数 Jacobian 的误差为 \(O_{M,S}(\log\beta/\beta)\)。比较归一分布并保留一、二阶矩，误差是 \(O_{M,S}((\log\beta)^{7/2}/\sqrt\beta)\)。该 Gaussian 具有精度 \(H_S\) 的三个独立颜色副本，给出上式的 \(\kappa_S\)。坏外部以真实一致四阶矩和 Cauchy–Schwarz 控制。最后对条件方差取平均、用全方差公式即可得 (2)。此证明保留外部来源 \(m\) 的全部可能值。[非平壳的有限图条件高斯比较](star_exterior_transfer.md#67-边条件积分及真实外壳平均)

## 边的几何决定第一、第二个时间增量

沿中心面的边界统一定向其四条边，则 \(H_D=5I+\mathbf1\mathbf1^\top\)，\(g_p=\mathbf1^\top\)。每条边另有五个基本面，故 \(H_D^{-1}=I/5-\mathbf1\mathbf1^\top/45\)，\(\kappa_D=4/9,\ w_D=1/18\)。在原右边的五个平行邻居中取 \(m\) 条，它们可分别沿 \(\pm t,\pm z,+x\) 方向取得，两两不共面。每根新增边的对角项为 6，只同原右边有一个绝对值为一的非对角项。在 Schur 补中，沿新增边符号向量的本征值为 \(6-8m/45\)。得到
\[
 \kappa_{D\cup B_m}=\frac49+\frac{m/81}{6-8m/45},\qquad
 w_{D\cup B_m}=\frac{15-m}{270-8m}.
\]

| 扩入内部的邻边 | \(w_{D\cup B_m}\) | 相对 \(R(D)\) 的真实方差损失极限 |
|---|---:|---:|
| 未来一格 | \(7/131\) | \(1285/17161=7.48791\%\) |
| 过去和未来各一格 | \(13/254\) | \(2440/16129=15.12803\%\) |
| 五个共面平行邻居 | \(1/23\) | \(205/529=38.75236\%\) |

若沿同一时间方向继续，令 \(S_j=D\cup\{e_1,\ldots,e_j\}\)，\(e_i\) 为原右边的未来 \(i\) 格平移。取 \(\sigma_0=8/45,\ c_0=1/9\)，分别为 \(H_D^{-1}\) 的右边对角元及与中心面的耦合绝对值。每次只有最新的边与下一边共面，标量 Schur 补给
\[
 \sigma_{j+1}=(6-\sigma_j)^{-1},\qquad
 c_{j+1}=c_j\sigma_{j+1},\qquad
 \kappa_{S_{j+1}}-\kappa_{S_j}=c_j^2\sigma_{j+1}.
\]
故 \(w_{S_2}=163/3054\)，第二步相对损失极限为 \(1-(21353/21378)^2=0.0023374855\ldots\)。第三步仅为 \(0.0000689311\ldots\)。对每个固定 \(j\) 均先取原格弱耦合极限。因为 \(0<\sigma_i<1/5\)，可将 \(\kappa\) 的后继增量按几何级数求和，给所有 \(j\) 的 \(w_{S_j}\ge103/1944>0\)。用不同的原边坐标直接遍历所有被接触的四维 Wilson 面，脚本在 12 个深度逐项核对有理递推及五种横向增量。[有理数复算](plaquette_response_patch.py)

## 真实列长增长到物理时间

设时间周期为 \(N_t\)。对任意 \(J=J(\beta)\to\infty,\ J\le N_t-2\)，从第一格到第 \(J\) 格解冻同一列，仍有
\[
 \frac{R(S_J)}{R(D)}\ \longrightarrow\
 \left[\frac{1-(2/5)t_*}{1-(8/45)t_*}\right]^2
 =0.9228929069\ldots,\qquad t_*=3-2\sqrt2 .                     \tag{3}
\]
这包括 \(aJ\) 趋于固定正时间、且原右边的过去一格保持冻结的实际 Wilson 格序列。另取 \(S_{\rm per}=D\cup\{e_1,\ldots,e_{N_t-1}\}\)，使整条周期时间列都进入内部。对 \(R(S_{\rm per})/R(D)\) 的极限，(3) 中换用 \(2t_*\)，保留比例为 \(0.8441775674\ldots\)。当 \(J=N_t-2\) 时，\(S_{\rm per}\) 恰比 \(S_J\) 多过去一格的那条边。由单调性，任何 \(D\subseteq S\subseteq S_{\rm per}\) 在原限序中至少保留原四边外部方差的 **84.4177%**。两种单侧深度若都满足 (3) 并趋于不同的正物理时距，较远端和较近端的剩余方差之比趋于一。

取固定深度 \(j\)，用 \(S_{d,j}\) 表示从原右边起向 \(d=1\) 或 2 个时间方向各解冻 \(j\) 条边。对于 \(d=1\) 取向未来。为使替换外边后的条件均值有逐点定义，对任一含 \(D\) 的有限内部 \(B\) 和任一冻结构型 \(\omega\) 置
\[
 M_{B,\beta}(\omega)=
 \frac{\displaystyle\int_{SU(2)^B}Y_p(u,\omega)
       \exp[-\beta A_B(u,\omega)]\,du}
      {\displaystyle\int_{SU(2)^B}
       \exp[-\beta A_B(u,\omega)]\,du},\qquad
 A_B=\sum_{q:\,\partial q\cap B\ne\varnothing}
          (1-\operatorname{ReTr}U_q/2).
\]
这里 \(du\) 是乘积 Haar 概率。权重严格正且连续，紧致性给正分母 \(Z_B(\omega)\) 及两个积分对 \(\omega\) 的连续性。归一条件核 \(e^{-\beta A_B(u,\omega)}du/Z_B(\omega)\) 的密度在每个 \((u,\omega)\) 上严格正且连续。Fubini 给真实条件均值的这个连续版本。对所有 \(\omega\) 都有 \(0\le M_{B,\beta}(\omega)\le2\beta\)，同时变换各顶点的规范由内边 Haar 变量代换完全吸收。

记 \(\Phi_j=M_{S_{d,j},\beta}(\omega)\)。单侧时，在仍待解冻的长列中，有限图的接触面仅读未来的 \(e_{j+1}\)。过去一格的边在 (3) 的单侧假设下属于最终外部。双侧时，仅读未来和过去的两根末端 \(e_{\pm(j+1)}\)。把这些末端链接分别替换为先沿 \(+z\)、再沿 \(+y\)、最后沿 \(-z\) 的三边平行输运，保持原有向端点。沿改道后的外部求同一个 \(M_{S_{d,j},\beta}\)，记为 \(\Psi_j\)。三条路边都在完整窄列之外。故 \(\Psi_j\) 对实际长列外部可测，且此替换与每个顶点的规范变换对易。写 \(V(S)=\beta^2R(S)\)。正交投影和塔性质给实际长列 \(S_{\rm long}\) 的
\[
 0\le V(S_{d,j})-V(S_{\rm long})\le\mathbb E(\Phi_j-\Psi_j)^2 .
 \tag{4}
\]

先固定 \(j\)，把所有改道面也放入可缩小盒。由 (2) 的条件比较，在高概率的同一树规范中，
\(\Phi_j=3\kappa_j/2+|m_j|^2/2+o_{L^2}(1)\)，\(\Psi_j\) 则用改道后的外部来源 \(m'_j\)。两均值都以 \(Y\) 为被积量。可将 \(m_j,m'_j\) 在坏集定义为零，因为坏集可取任意逆 \(\beta\) 幂，两个真实条件均值在全格有界于 \(2\beta\)。改道边仍位于 \(O_j(\sqrt{\log\beta}/\sqrt\beta)\) 的主坐标球内。\(Y\) 的一致二阶矩和条件 Jensen 给 \(\limsup_\beta\|m_j\|_4\le C\)，右边与 \(j\) 无关。若用 \(\delta x\) 表示一条改道引起的缩放对数差，在好集上其模至多 \((1+o_j(1))\sqrt{2Y_{\rm 路面}}\)。这是主坐标球内对数的 Lipschitz 界，真链接与替代输运之间的弦距平方恰为该面缺额的两倍。故 \(\limsup_\beta\|\mathbf1_{\rm good}\delta x\|_4\le C\)，同样与 \(j\) 无关。

为计算 \(m'_j-m_j\)，写 \(\theta_0=0,\ \theta_j=(6-\theta_{j-1})^{-1}\)。长 \(j\) 的单支三对角矩阵对角为 6，邻项可定向为 \(-1\)，其近端逆矩阵对角元是 \(\theta_j\)。消掉 \(d\) 条支路，在原四边的 \(H_D\) 上减 \(d\theta_j e_re_r^\top\)，其中 \(e_r\) 指原右边坐标。于是
\[
 w_{d,j}=\frac1{18}\frac{1-(2/5)d\theta_j}{1-(8/45)d\theta_j}.
\]
每根待改道的末端边仅出现在一张与当前内部相接的面上。在 \(m_j=[(I-d_SH_S^{-1}d_S^\top)b]_p\) 中，该边的系数的绝对值等于 \(H_S^{-1}g_p^\top\) 在这条支路最远内边上的坐标。原右边的解为 \((1/9)/(1-(8/45)d\theta_j)<1\)，沿支路到最远内边需再乘 \(\prod_{i=1}^j\theta_i\le5^{-j}\)。因此 \(\limsup_\beta\|m'_j-m_j\|_4\le C5^{-j}\)。平方差的 Cauchy–Schwarz 界给 \(\limsup_\beta\mathbb E(\Phi_j-\Psi_j)^2\le C25^{-j}\)。这些常数在先取 \(\beta\to\infty\) 后对 \(j\) 一致。固定图的 Gaussian 近似误差本身可以依赖 \(j\)。

对固定 \(j\)，(2) 给 \(V(S_{d,j})\to3w_{d,j}^2/2\)。将 (4) 用于每个实际周期，再令 \(j\to\infty\)，由 \(\theta_j\uparrow t_*\) 得到 (3) 及整个周期列的结果。这里没有在 \(j\) 与 \(1/a\) 同阶的图上作小场展开。

## 同一磁面的四条边沿整个时间周期解冻

令 \(p_t\) 为同一 \(xy\) 磁面在第 \(t\) 个时间切片的平移，\(D_t=\partial p_t\) 为它的四个链接，\(\mathcal T=\bigcup_{t\in\mathbb Z/N_t}D_t\)。所有时间链接、沿 \(z\) 的链接及 \(z\) 平移一格后的 \(x,y\) 链接都在外部。对上述原格序列有
\[
 \lim_{\beta\to\infty}\beta^2R(\mathcal T)
 =\frac32\left(\frac12-\frac4{\sqrt{77}}\right)^2
 =0.00292485293048\ldots,\qquad
 \lim_{\beta\to\infty}\frac{R(\mathcal T)}{R(D)}
 =\left(9-\frac{72}{\sqrt{77}}\right)^2
 =0.63176823298454\ldots .                                      \tag{5}
\]
这次解冻移除了原四边外部预测方差的 **36.82318%**。对任意随格距变化的 \(D\subseteq S\subseteq\mathcal T\)，单调性给同一个 \(63.1768\%\) 的渐近保留下界。

用各坐标的正向边作变量，取中心面边界符号向量 \(s=(1,1,-1,-1)^\top\)，各层按同一顺序排列。每边接触六张面。同层不同边只共用 \(p_t\)，相邻时间层由四张电面分别连接对应边。故 \(N=N_t\ge3\) 时全周期 Gram 矩阵的对角块为 \(5I+ss^\top\)，相邻块含首尾绕接均为 \(-I\)，其余为零。中心面行是 \(\delta_0^\top\otimes s^\top\)，\(s^\top s=4\)。沿 \(s\) 的层内本征值为 9。记 \(\rho=(9-\sqrt{77})/2\)，直线算子 \(9I-\mathrm{adj}\) 的逆核为 \(\rho^{|t|}/\sqrt{77}\)，代回三项递推即可验证。将核按周期叠加，有限周期的精确条件 Gaussian 曲率方差为
\[
 \kappa_N^{\rm per}
 =\frac4N\sum_{k=0}^{N-1}\frac1{9-2\cos(2\pi k/N)}
 =\frac4{\sqrt{77}}\frac{1+\rho^N}{1-\rho^N}.
\]

为把这个数落实到真实 Wilson 外部，固定 \(j\)，取 \(B_j=\bigcup_{|t|\le j}D_t\)，令 \(N_t>2j+3\)。每条内边在 \(+z\) 方向有一张只含该内边的面，故可用 (2)。有限段的 Gram 保持相同的层内块与邻层块，两端接触冻结电面。解 \(H_{B_j}^{-1}g_p^\top\) 在第 \(t\) 层是 \(s\,h_j(t)\)，其中
\[
 h_j(t)=\frac{\rho^{|t|}-\rho^{\,2j+2-|t|}}
              {\sqrt{77}(1+\rho^{2j+2})},\qquad
 \kappa_{B_j}=4h_j(0),\qquad
 0<h_j(\pm j)\le\frac{\rho^j}{\sqrt{77}} .
\]
这是 \(9I-\mathrm{adj}\) 在 \([-j,j]\) 上对原点源的解，边值 \(h_j(\pm(j+1))=0\)。

有限段的条件均值 \(\Phi_j=M_{B_j,\beta}(\omega)\) 在 \(\mathcal T\setminus B_j\) 仅读 \(D_{j+1}\cup D_{-j-1}\) 共八条末端边。每条恰属一张接触 \(B_j\) 的电面。把每条末端正向 \(a\) 边（\(a=x,y\)）替换为走 \(+z,+a,-z\) 的输运，再取同一个核得 \(\Psi_j\)。八条改道所用的 \(z\) 边和移到 \(z+1\) 的空间边全部冻结，故 \(\Psi_j\) 对 \(\mathcal T^c\) 可测。

在包含所有改道面的固定盒上，前述树规范好事件和 \(M_{B_j,\beta}\) 的全域有界性给两个条件均值的 \(L^2\) 近似。坏事件概率可取 \(O_{M,j}(\beta^{-M})\)，对每个固定 \(j\) 取 \(M>2\) 即足以控制两均值的平方误差。原来源 \(m_j\) 在好集的 \(L^4\) 范数的上极限由条件 Jensen 和单面二阶矩界控制，与 \(j\) 无关。任一改道的缩放对数差 \(\delta x_e\) 在好集的 \(L^4\) 范数的上极限也由单一基本面 \(Y_q\) 的二阶矩界控制，与 \(j\) 及边的方向无关。在中心来源中，该差的系数绝对值为 \(h_j(j)\)，由其唯一接触电面的关联行与 \(s\,h_j(\pm j)\) 相乘得到。对八项直接使用三角不等式给 \(\limsup_\beta\|m'_j-m_j\|_4\le C\rho^j\)，这容许改道共享 \(z\) 边。继而平方差的 Cauchy–Schwarz 界给
\[
 0\le\limsup_{\beta\to\infty}\bigl[V(B_j)-V(\mathcal T)\bigr]
 \le\limsup_{\beta\to\infty}\mathbb E|\Phi_j-\Psi_j|^2
 \le C\rho^{2j}.
\]
由 (2) 先沿原格取 \(V(B_j)\to\tfrac32(1/2-4h_j(0))^2\)，再令 \(j\to\infty\) 即得 (5)。复算从四维周期格真实接触面的有向边界重建完整的 \(4N\times4N\) Gram 矩阵。在 \(N=3,4,5,8\) 的精确逆矩阵中，中心读数依次为 \(16/35,316/693,284/623,24956/54747\)，与周期公式逐项相符。另在 \(N=14,17\) 检查了有限段的接触面、八个末端各自的唯一电面及改道的外部可测性。[逐面核验](plaquette_response_patch.py)

## 单个可见方环的交叉验证，以及完整时间带

取 \(D\subseteq S\subseteq D\cup\{\text{原右边的整条周期时间列}\}\)，列长可随原格增长。令 \(p'\) 是 \(p\) 沿 \(+z\) 移一格的平行面。\(Y_{p'}\) 的四边始终可由外部读取。对任何这些 \(S\) 同时有
\[
 \beta^2R(S)\ \ge\
   \frac{\operatorname{Cov}(Y_p,Y_{p'})^2}{\operatorname{Var}Y_{p'}} .
\]
每色的整格曲率协方差 \(c\) 是这两个平行面的 Maxwell 投影元。置 \(s_i=2-2\cos k_i,\ s=\sum s_i,\ \tau=\tfrac12\mathbb E(s_x^2/s)\)，期望取 Brillouin 区归一均匀测度。因 \(\mathbb E(s_z)=2\) 及四轴置换对称，
\[
 c=\mathbb E\frac{(s_x+s_y)(1-s_z/2)}s=\frac{4\tau-1}{6}.
\]
原格局域联合矩给 \(\operatorname{Cov}(Y_p,Y_{p'})\to3c^2/2\)，故右端趋于 \(6c^4\)。用已认证的 \(\tau>0.35330586\)，得在任意这些列长上，外部保留的方差相对 \(R(D)\) 的下极限均超过 **2.9156%**。这个见证直接容许列长随 \(\beta\)、格距和周期变化。[全格局域联合矩](equilibrium_curvature.md#局域标量的联合近似) · [\(\tau\) 的有理区间](star_exterior_transfer.md#四面等权的常数)

物理半宽固定的完整四维内部或覆盖全空间的时间带包含 \(p'\)。沿原调谐轨迹取 \(w=\lfloor\beta^\alpha\rfloor,\ 0<\alpha<1/640\)，只要整个半宽 \(w\) 的小四维盒包含于内部，既有平衡壳定理便给 \(\beta^2R(S_{\rm far})\le C_\alpha w^{-8}\)。用 (1) 的严格正分母可得 \(R(S_{\rm far})/R(D)\le C'_\alpha\beta^{-8\alpha}\)。两端都是固定物理半宽时，需要对较近端的预测方差另作下界或直接估计两端之比。单个裸磁面的这个结论也仍需场匹配才可用于原重整化局域词。[真实平衡壳的公式 (9) 和增长范围](equilibrium_upper.md#从平均能量饱和恢复完整-maxwell-首项)

~~~sh
python3 -B -m scalar.plaquette_response_patch
~~~
