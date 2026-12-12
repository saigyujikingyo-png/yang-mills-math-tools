# 更长一段真实历史的统一微分

本页和 [BROAD](BROAD.md)、[INNOVATION](INNOVATION.md)、[SCORE](SCORE.md) 使用 [CALENDAR (333)](CALENDAR.md) 及 [TRAIN](TRAIN.md) 的符号，放宽总倍率到
\[
 \boxed{\quad T=T_r\le\sqrt\beta\,\ell^{-6} .\quad}                \tag{358}
\]
仍有 \(K\to\infty,\ K\le C\ell^{1/3},\ \beta_i/\beta\to1\) 一致成立。按 (358) 取最大 \(r\) 将有 \(\log T/\log\beta\to1/2\)，因为 (334) 可取每个固定 \(A<1/2\)。此时 \(\sqrt\beta\,T^2\alpha^2\) 可以很大，下面不用 (342) 的绝对余项。记
\[
 p_i=T/T_i,\quad 0\le i\le r,\qquad
             \alpha=C_0\ell^3/\sqrt\beta,\quad
       \rho=\ell/\sqrt\beta,\qquad \kappa=b_0\beta_{r-1}.
\]
此处 \(p_i\) 是剩余倍率，小写 \(p_s\) 在涉及站点时仍是 (313) 的实际群元，站点下标用 \(s,t\)。

## 1　一个输出区内的逐层局部代表

对输出格中半宽 \(C K\) 的指定区域，(336) 说明所需原输入、备选路径和标签的全部反向范围都在原格半宽 \(C' K T\) 内。允许固定倍扩大该范围。它是
\(o(\sqrt\beta\,\ell^{-21/4})\)，因为 \(K\le C\ell^{1/3}\)。由 [LOG (205)](../bulk-loop61/LOG.md)，原场以 \(1-Ce^{-c\ell^2}\) 以上的概率有 \(\alpha\) 小的共同原规。也可先在固定墙条件的 [SETUP §2](SETUP.md) 中使用整片 \(\alpha\) 小规。两种用途不需同时成立。

在每个已选代表内，先真正选择预测，再在输出站点使用
\[
                         g_s=p_s^{-1}
\]
重选规范。这里没有附加共同左乘，区别于 [TRAIN §1](TRAIN.md) 的保持根取法。最后的向量读数允许按根共轭，其模即为真轨道读数。给定本级预测，新噪声在当前框架抽取。要求所需每份噪声的原对数模至多 \(\rho\)，称为球限制。每次抽样都可用按原条件律独立的新噪声。其球限制在任意先选的顶点规范下不变。

在原规小且所用噪声在球内时，(337)–(338) 中最大角距的归纳仍成立，包括最后噪声也限制时的实际输出。确实只需
\(K^2T\alpha=o(1)\)。因而逐级有
\[
 a_i\le2T_i\alpha,\qquad d_i=H_i a_{i-1},\qquad
  \sum_{i=1}^r J_i d_i + r\rho \le C K^2 T\alpha=:\delta_N,
                     \qquad \delta_N\le C'K^{-7}.                  \tag{359}
\]
用 (336) 求和，另用 \(r\le\log_3 T\le T\)。当前代表中实际站点和键全在平滑优分支。球限制只用到固定多项式个噪声，全体失败概率至多 \(Ce^{-c\ell^2}\)。覆盖某一个输出区时，各步可逐级缩小所需好区域，只需使目标站点的所有输入补丁有裕量。其他站点可任意补成规范变换。后续真核保持等变。

## 2　平坦线性算子的相对误差

记 \(D_i\) 为从第 \(i-1\) 层输入的左速度到第 \(i\) 层重选规预测的左速度算子。若有噪声，则再乘上同一已抽噪声，求导时保持它在当前代表内固定。对当前局部区的所需行和所读列有
\[
     \|D_i-{\cal A}_i\|_{2\to2}
                       \le\frac{C J_i d_i+C\rho}{L_i}.             \tag{360}
\]
证明先对无噪声的 (313) 使用 [FRAME (222)–(223)](../bulk-loop61/FRAME.md)。直段中每一项的伴随旋转、右乘 \(\Omega_x\)、\(\mathsf H_b^{-1}\) 和最后的 \(\operatorname{Ad}_{p_s^{-1}}\) 都只与恒等相差 \(C d_i\) 以内。故路径主项的逐键误差由
\(C d_i({\cal A}_i|u|)_b\) 上控。两站点修正误差及 (223) 由
\(C d_i(T_s(u)+T_t(u))\) 上控，按 [DIRECTION §1](DIRECTION.md) 和 [REPLICA §1](../bulk-loop61/REPLICA.md) 其二范数至多 \(C d_i J_i\|u\|_2/L_i\)。由 (352) 前的均匀剩余类计算，\(\|{\cal A}_i\|_{2\to2}\le L_i^{-1}\)。最后乘噪声对速度作伴随旋转，误差为 \(O(\rho)\) 乘同一范数。求和即证。在仅对局部行使用该式时，可延零方向，并取包含这些行全部输入的前级区域。逐层对固定末行反向扩大，平坦算子合成的这几行没有缺失项。

对 \(i=1,\ldots,r\)，以 \(X_i=\sqrt\kappa\log n^{(i)}\) 为该层噪声对数坐标。对原场切片 \(U=e^A\) 则用 \(X_0=\sqrt\kappa\,A\)。当 \(i=0\) 时导数限制在允许的切片方向，平坦表达也限制到同一方向。令 \(F\) 表当前代表的最终真实表 \(W\) 或给定最后一步标签后的预测表 \(P\)。对于 \(P\) 仅取 \(i<r\)。记
\({\cal A}_{r:r+1}=I\)。用左速度记表的导数，则
\[
 \begin{split}
 \left\|\sqrt\kappa\,D_{X_i} F
                    -{\cal A}_{r:i+1}\right\|_{2\to2}
                                 &\le C\delta_N/p_i,\\
   \max_e\|\sqrt\kappa\,D_{X_i} F_e\|_{2\to2}
                                 &\le C/(Kp_i)\quad(i<r).
 \end{split}                                                       \tag{361}
\]
对第一式，源坐标的指数微分乘 \(\sqrt\kappa\) 后与恒等相差至多 \(C(\alpha+\rho)\)，后来各步用 (360)。把每步提取 \(1/L_j\)，乘积误差由
\(\exp(C\sum_j(J_jd_j+\rho)+C\alpha)-1\le C'\delta_N\)
统一控制。第二式再用 [DIRECT (352)](DIRECT.md) 中一行平坦尾段的范数 \(C/(Kp_i)\)，及 (359)。若求实际输入表 \(U^{(i)}\) 的左速度传递，删掉源坐标的指数微分和 \(\sqrt\kappa\) 即可。

## 3　树规范观测的微分

在输出盒 \(\Lambda_w\) 内取 [THRESHOLD (293)](../bulk-loop61/THRESHOLD.md) 的 \(12\) 向 \(B_w=d^* C_w\)，
\(m_w=\|B_w\|_2\asymp w^3,\ b_w=B_w/m_w,\ \gamma_w=C_w/m_w^2\)，
\(\gamma_w\) 是面概率。以角点到各点的轴序积为 \(R_x\)。定义
\[
 {\cal Y}(W)=\sqrt\kappa\sum_{e=(x,y)} b_w(e)\,
           \Pi\big(R_x(W)W_e R_y(W)^{-1}-I\big).
\]
在当前代表中计算它。取模后是原输出盒轨道的函数。对 \(1\le w\le C\sqrt K\)，由 (361) 有
\[
 \boxed{\quad
 \left\|D_{X_i}{\cal Y}
               -(b_w^*{\cal A}_{r:i+1})\otimes I_g\right\|_{2\to2}
                           \le C\delta_N/p_i .
 \quad}                                                            \tag{362}
\]
这里以及其后约定，平坦算子本身按坐标作用于各颜色，单独写出 \(\otimes I_g\) 时只将左边的行视为实系数。证明对表中一条长 \(O(w)\) 的树闭路求导。每次插入速度时，将前后缀及本边换成恒等所付的总额至多
\(Cw^2 T\alpha\|u\|_\infty\)。
树增量与 \(b_w\) 以 \(d_0^*b_w=0\) 精确相消，余项乘
\(\sum_e|b_w(e)|\le Cw^2\)。故未乘 \(\sqrt\kappa\) 的树读数导数与 \(b_w^*\) 之差至多
\(C w^4T\alpha\le C'\delta_N\)。
乘 (361) 即证。特别地，在任意既定早层和合格小规给定后，对其余噪声按球限制独立抽取时，各 \(X_i\) 的乘积律有统一强凸下界，见 [NOISE §1](NOISE.md)。由 (362) 和 \(\sum_i p_i^{-2}\le C\)，该读数向量距条件均值有
\[
      \Pr\{|{\cal Y}-E{\cal Y}|>u\}\le C e^{-c u^2}                \tag{363}
\]
的一致条件上界。此式需要在计算向量时使用上述逐级选规。它不主张在任意预先取定的粗格框架中向量的条件方差皆小。

## 4　末步前任一层的可检测方向

取 \(w=\lfloor c_0\sqrt K\rfloor\)，\(c_0>0\) 固定。对 \(i<r\) 定义实行的转置
\[
                     a^{(i)}={\cal A}_{r:i+1}^*b_w .
\]
在第 \(i\) 层以该测试根的提升点为中心，令 \(D_i^*(D)\) 为半宽 \(\lceil D p_i\sqrt K\rceil\) 盒内起步的全部正边。则对足够大的固定 \(D\) 有
\[
  \|a^{(i)}\|_2\le p_i^{-1},\qquad
           \|{\bf1}_{D_i^*(D)}a^{(i)}\|_2\ge c/p_i .               \tag{364}
\]
第一项由 (352) 前的 Jensen 计算。对下端先取全表。用无绕圈的局部提升，记 \(p=p_i\)，\(v=p\theta\)，尾段偏移权为 \(\omega\)。其 Fourier 变换分量为
\[
      \widehat a_l(\theta)=
         \widehat\omega(\theta)D_p(\theta_l)\widehat b_{w,l}(v),
           \qquad D_p(t)=\sum_{j=0}^{p-1}e^{ijt},
\]
至多相差整体相位或一致反号。\(b_w=m_w d^*\gamma_w\) 仅在方向 \(1,2\) 有分量。取 \(\sqrt K\,v_1\in[\epsilon,2\epsilon]\)，其余 \(\sqrt K\,v_l\in[-\epsilon,\epsilon]\)，固定小 \(\epsilon>0\)。由面概率的支撑，\(|\widehat\gamma_w(v)|\ge1/2\)，故
\(\sum_l|\widehat b_{w,l}(v)|^2\ge c m_w^2/K\)。该盒内 \(|D_p|\ge c p\)，由 (339) 的尾段版本和余偏移支撑，
\(|\widehat\omega|\ge c>0\)。在体积 \(c/(p^4 K^2)\) 的频率盒上积分给
\(c m_w^2/(p^2 K^3)\ge c'/p^2\)。

若输出的 \(b_w\) 所在盒可通过某项直段读取 \(D_i^*(D)\) 外的输入边，则其偏移模至少
\((D-c_0-3)p\sqrt K\)。
由 (339) 的方差和支撑，这种偏移的总质量至多 \(C/(D-c_0-3)^2\)。对该受限偏移的正向算子作 Jensen 时，先抽出这份质量，模 \(p\) 的剩余类质量仍至多 \(p^{-4}\)。故其算子范数至多 \(C/((D-c_0-3)p)\)。作用于 \(b_w\) 的转置给尾部同一上端，取 \(D\) 充分大即证 (364)。这些方向属于真实噪声源空间，彼此独立的组将在 [SCORE](SCORE.md) 中按不交盒选择。
