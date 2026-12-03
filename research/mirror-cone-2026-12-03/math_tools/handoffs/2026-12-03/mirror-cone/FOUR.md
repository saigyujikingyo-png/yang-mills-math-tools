# 四个径向试词覆盖任意多非负时间组合

## 1　范围与结论

下列推论依赖主控 [seed13-explore (5)–(15)](../corner-team/seed13-explore.md) 的小耦合低带、可和协方差和真空匹配，以及 [seed13-innovation (2)–(7)](../corner-team/seed13-innovation.md) 的转移归一。此处独立证明的是如何选词及如何一致控制时间表。未在此重新证明小耦合展开的解析性。

普通各向同性四维 SU(2)，格距固定，充分小的固定 \(\beta>0\)，\(T=2n,\ N\ge64T\)，偶周期 \(N^4\)。所有时间 \(r\in[n,2n]\cap\mathbb Z\) 共用一个空间中心。源为上游垂差磁面，也可同时加入在每个中心的 \((t,x)\) 平面绕一格轨道的四次旋转平均，定义见 [PLAN](PLAN.md)。在每个时间点内先组成完整的源。曲率 \(\kappa=\frac73(\beta/4)^4+O(\beta^5)>0\)，先用真 \(\kappa\)。

新带从 x=1 到 \(\lfloor14\sqrt{\kappa T}\rfloor\)，源中心在 \(\lfloor7\sqrt{\kappa T}\rfloor\)。旧信息取负半侧任意允许前缀。只读取近时间片内一方盒的四把共同试词。对任意非零逐元非负、实对称半正定的时间与源权表 W，均有
\[
 \boxed{\quad \liminf_{T\to\infty}\ \inf_{N,W,\mathrm{prefix}}
          \frac{\operatorname{tr}(WV)}{\operatorname{tr}(WD)}
          >0.99999.\quad}                                           \tag{8}
\]
W 可逐格选取，包括单个时间和任意非负系数组合的外积。旧前缀只在负侧。若另读入新带的一部分当作旧信息则不覆盖。宽度是固定的 \(14\sqrt\kappa\) 倍扩散尺度，非任意预给的窄系数。也可全程以 \(\kappa_0=\frac73(\beta/4)^4\) 替换试词和几何中的 \(\kappa\)，但需再缩小允许耦合盘。没有给出起效耦合或起效格数。这个常数绝不用于 \(\beta=2.299188\)。

## 2　为什么取所有三个朝向

用放缩坐标 \(u=(z-z_0)/\sqrt T\)，z₀ 为上述中心。归一后 \(t=r/n\in[1,2]\)，真空传播形状为 L² 单位向量
\[
 \phi_t(u)=c(\kappa t)^{-5/4} u_y e^{-|u|^2/(2\kappa t)},\qquad
 \langle\phi_t,\phi_v\rangle=(2\sqrt{tv}/(t+v))^{5/2}\ge
 \omega=(2\sqrt2/3)^{5/2}>.863 .
\]
上游 (13) 的共同符号乘到试词。低带场为 \(Z=3^{-1/2}\sum_{\alpha=1}^3 J\chi_\alpha\) 的中心化版本。近片实际用
\(Y=3^{-1/2}\sum_{\alpha=1}^3\chi_\alpha\)，三种空间基本面迹同点求和。其协方差和归一后，与 Z 的零动量相关
\(\tilde r_\beta=1+O(\beta)\to1\)。理由是上游第 3 节的可和界允许把一个 J 或两个 J 换成裸面，零阶三种 Haar 面迹正交且 \(J_0=I\)。取同一单位向量 \((1,1,1)/\sqrt3\) 的双线性型后，两个方差与交叉均趋一。只取 yz 单面会留下 \(1/\sqrt3\) 相关，不能用此常数。

令各列实际反射范数 \(d_i=\sqrt{D_{ii}}\)。固定有限个紧支撑、分片连续且关于 y 奇的权 a，写 \(Y_T(a)=T^{-3/4}\sum_z a(u)Y_z/\sigma_Y\)，\(\sigma_Y^2\) 为 Y 的真空零动量协方差和。系数和为零，无需知道片均值。记 \(m_i=E[F_i\mid\zeta]\)。按上游 (13)、(15) 的二阶部分和热圆两端核表示，
\[
 \begin{split}
 D_{ij}/(d_id_j)&=\langle\phi_{t_i},\phi_{t_j}\rangle+o(1),\\
 E[Y_T(a)m_i]/d_i&=\delta\tilde r_\beta\langle a,\phi_{t_i}\rangle+o(1),\\
 E[Y_T(a)Y_T(b)]&=\langle a,b\rangle+o(1).
 \end{split}                                                         \tag{9}
\]
所有误差对**单个表元**一致。若不一致，沿坏指标取子列，\(r_i/n,r_j/n\) 可各自趋于闭区间内一个数。对每列用自己的 \(2r_i\) 归一再缩放回 T，形状在 L² 中连续，Fourier 支配仍一致。热圆相对误差由 \(N\ge64T\) 对最长 \(2r_i\) 仍有指数裕量。若用四次旋转标签，其中时间前后一步的主带系数相对中心分别趋于 \(\lambda_*^{-1},\lambda_*\)，两空间一步同趋 1，故总因子 \((\lambda_*^{-1}+\lambda_*+2)/4>0\)。每个固定小 \(\beta>0\) 下分母除去该因子，归一形状与符号不变。端点 \(2r_i=2T\) 多一步时，热估计直接用 \(N-2T-2\) 仍有裕量。

## 3　径向坐标压缩

置 \(t_0=\sqrt2,\ x=|u|^2/(\kappa t_0),\ A_l=(5/2)_l/l!\)，
\[
 \psi_l(u)=\phi_{t_0}(u)L_l^{3/2}(x)/\sqrt{A_l},\qquad
 g_l=Y_T(\mathbf1_{\mathcal B}\psi_l),\quad 0\le l<4,
 \quad \mathcal B=\{|u|_\infty\le6\sqrt\kappa\}.
\]
这四把词只需在同一盒内作高斯权乘 y、再乘关于半径平方的零至三次多项式。x 向基本面最多伸出一格，离旧墙仍有 \(\sqrt{\kappa T}-O(1)\)。由上游空间连通界，任意两把试词的镜像 Gram 元为 \(O_\beta(T^{3/2}e^{-c_\beta\sqrt T})\)。端墙固定的是四维全部切向链接。

在 \(\phi_{t_0}^2du\) 下 x 服从 Gamma(5/2,1)。由 Rodrigues 式分部积分得到正交单位组与系数
\[
 b_l(t)=\langle\psi_l,\phi_t\rangle
  =(1-z^2)^{5/4}\sqrt{A_l}\,z^l,\qquad z=(t_0-t)/(t_0+t).
\]
平方和为一，由 \(\sum A_l y^l=(1-y)^{-5/2}\) 即可，不用另引完备性。令 \(h_t=\mathbf1_{\mathcal B}\sum_{l<4}b_l(t)\psi_l\)。有
\[
 \|\phi_t-h_t\|^2
 \le \Pr\{\Gamma(5/2,1)\ge18\}
   +\frac{A_4\,v^4}{1-13v/10},\qquad v=17-12\sqrt2<.02944 .            \tag{10}
\]
盒外只付 \(\phi_t\) 的尾，盒内只付四项以后的正交尾。盒外半径平方至少 \(36\kappa\)，且 \(t\le2\)。Gamma 尾用 \(x^{3/2}\le18^{3/2} e^{(x-18)/12}\) 积分，得 \(18^{3/2}e^{-18}/((11/12)\Gamma(5/2))<10^{-6}\)。后一项由相邻比值界给出。两项合计小于 \(8.06\,10^{-6}\)，有理余量见 [four.py](four.py)。

## 4　误差只按权重之和计一次

令 \(w_i=\delta d_i\sum_{l<4} b_l(t_i)g_l\)。由 (9)–(10)，
\[
 E|m_i-w_i|^2/d_i^2\le8.06\,10^{-6}+2(1-\tilde r_\beta)+o(1).
\]
因为 \(\|h_t\|\le1\)，未知符号误差不放大。用 \(\tau=T^{-1/4}\) 代入 [MIRROR (2)](../mirror-prefix/MIRROR.md) 的平方余项，得到
\[
 (1-\tau)\operatorname{tr}W(D-V)
 \le\operatorname{tr}W[(m-w)^*(m-w)+(\tau^{-1}-1)X^*HX].
\]
右边的每个表元绝对值至多 \(d_i d_j\) 乘上面同一误差加 \(o(1)\)，来自 Cauchy 与有限四词的镜像衰减。左边的原分母至少
\((\omega-o(1))\sum W_{ij}d_i d_j\)。只用 W 逐元非负与半正定，故 K 再大也不会乘入单元误差。取充分小的固定正耦合使 \(2(1-\tilde r_\beta)<3\,10^{-7}\)，便有 \(8.36\,10^{-6}/.863<10^{-5}\)，且有严格余量，证明 (8)。

若以 \(\kappa_0\) 选取全部试词和几何，改用 \(u/\sqrt{\kappa_0}\) 作为积分变量。真形状尺度乘 \(\sqrt{\kappa/\kappa_0}\to1\)，在 \(t\in[1,2]\) 上 L² 一致连续，盒固定，四个系数有界，故可用严格余量。若 W 有负元，只可再付 \(\sum|W_{ij}|d_i d_j/\operatorname{tr}(WD)\)。[所有时间表的反向限制](ALL_TABLES.md) 正是这种抵消可能无界的情形。常数依赖上游小耦合推导，并非完整 Wilson 间隙的独立证明。
