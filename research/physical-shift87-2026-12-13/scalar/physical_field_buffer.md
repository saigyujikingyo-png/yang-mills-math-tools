# 横向空间反射给真实 Wilson 场词的普通方差界

对十月构造的真实重整化场，空间反射可以给出支撑在有限时间带、普通 Gibbs \(L^2\) 一致有界的条件均值。它与原场的相关相差多少，可由同一有限 Wilson 测度中的一个非负差直接检验。本稿给出这个差的时间衰减与原相质量谱的关系，以及一个无条件限制。即使把应力张量迹在三个空间方向光滑涂抹到固定物理尺度，保持单个时间切片的代表仍有发散的普通方差。[固定提交的 Wilson 极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36) · [全钉端桥的时间带界](bridge_recursion.md)

## 原相、混合表与单片迹的短距离

令 \(g=\dim G\)，\(\Theta\) 取指定纯相中中心化的四阶物理应力迹，以同一固定标签在所有相及混合表中读取。记 \(W_s(x)\) 为其两点，每个读者 \(s\) 可再减本相的一点函数平方。各读者共同满足
\[
 \lim_{r\downarrow0}r^8\log^2(1/r)\,W_s(r e)
       =C_\Theta=\frac{3g}{\pi^4},\qquad |e|=1,                         \tag{1}
\]
收敛对 \(s,e\) 一致。源码直接陈述指定相的时间轴极限，并在该相证明迹为标量。把它传到其他读者只需共同的零阶 OPE。对两个四阶槽用空旁观者、截断 \(D=0\)，簇中心取其中一点，间距为 \(r\)，因而可取 \(M=\eta=1\)。每个读者与同一零级系数和之间的误差至多 \(r^{-7-\epsilon}\)，其中 \(0<\epsilon<1\) 可固定。每个 jet 坐标的工程度都是 \(j+2\ge2\)，故零级规范多项式空间仅含常数。原始零级及其物理商由活的单位场张成，所有读者对它的一点读数同为 1。于是任意两读者的未扣除两点沿任意方向之差至多 \(2r^{-7-\epsilon}\)。固定一点读数随相连续，扣除的常数一致有界。结合指定相的 \(O(4)\) 标量性即得 (1)。[指定迹与首项](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/TraceBridge.lean#L24-L40) · [OPE 的统一余项与读者量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L22-L38) · [jet 权与次数截断](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Polynomial.lean#L54-L65) · [物理商的单位及非零性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Null.lean#L100-L109) · [混合与逐相读者](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Eye/Views.lean#L7-L27)

对紧连通非阿贝尔单群，取 \(D=3\) 可将任意两读者之差进一步界为 \(2r^{-4-\epsilon}\)（各自中心化只另加有界常数）。至工程度 3，除常数外只可能有工程度 2、3 的线性 jet 项。径向条件只约束空间张量指标，每个 jet 空间在颜色作用下是若干伴随表示的直和。伴随表示的一次不变量消失，因为 \([\mathfrak g,\mathfrak g]=\mathfrak g\)。所以第 0 至 3 级的每个参考空间均由本级单位张成。正的单位归一因子保留此性质。OPE 中这四级的一点读数都与相无关。[径向约束及颜色作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Jet.lean#L17-L63) · [规范不变多项式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Polynomial.lean#L97-L112) · [逐级单位归一化](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Register.lean#L17-L28)

取任意非零 \(f\in C_c^\infty(\mathbb R^3)\)。写 \(A_f(z)=\int\overline{f(x)}f(x+z)\,d^3x\)，则在正时间隔 \(\tau\) 的单片空间涂抹迹相关为
\[
 C_{s,f}(\tau)=\int A_f(z)\,W_s((\tau,z))\,d^3z,\qquad
 \lim_{\tau\downarrow0}\tau^5\log^2(1/\tau)\, C_{s,f}(\tau)
      =\frac{3g}{8\pi^2}\|f\|_2^2 .                               \tag{2}
\]
在 \(|z|\le\sqrt{\tau}\) 作 \(z=\tau y\) 换元。短距对数倒数相对于 \(\log(1/\tau)^{-1}\) 一致有界，支配函数可取 \(C(1+|y|^2)^{-4}\)。中间部分 \(\sqrt{\tau}<|z|<r_0\) 的积分绝对值为 \(O(\tau^{-5/2})\)，其余是固定分离紧集的有界积分。\(\int_{\mathbb R^3}(1+|y|^2)^{-4}d^3y=\pi^2/8\) 给出常数。

在原周期格上，用 \(a^3\sum_z f(az)O_a(0,z)\) 表示这个单片涂抹，允许原本固定有限格步的时间支架。对每个先固定的 \(\tau>0\)，两组格点的时间分离，真实两点在紧集上一致收敛，因而上述三维 Riemann 和也有原定次序下的混合极限。反射平移不改有限格普通方差，Cauchy–Schwarz 将反射连通两点的绝对值界在该方差之下。先取每个原周期的格距极限，再沿指定周期子列取下极限，最后令 \(\tau\downarrow0\)，便得普通方差的迭代下极限为 \(+\infty\)。同一论证适用于具有相同全部固定正时距平移反射配对的单片代表。式 (2) 中的 \(\tau\) 是物理分离。该论证没有给出方差随格距的发散速率。[实际截断的分离点及共同差分界](wall_fields.md) · [原家族的逐周期点核](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36)

式 (2) 还给出可辨认的高能谱权。令 \(\nu_{s,f}\) 为这个空间涂抹厄米标量在正能表象的能量测度，取其正时拉普拉斯变换为 \(C_{s,f}(\tau)\)。可由固定正缓冲的 OS 向量谱去除缓冲因子得到此局部有限测度。任意真空零原子的选择不影响下式。
\[
 \nu_{s,f}([0,E])\sim \frac{g\|f\|_2^2}{320\pi^2}
                     \frac{E^5}{\log^2 E}\qquad (E\to\infty).
\]
证明可将能量按 \(E\) 缩放，测度乘以 \(E^{-5}\log^2 E\)。所得正测度在每个 \(t>0\) 的拉普拉斯变换趋向 \(c_f t^{-5}\)，其中 \(c_f=3g\|f\|_2^2/(8\pi^2)\)。乘以 \(e^{-y}\) 后，由 \(t=1/2\) 的界得到紧性。变换唯一确定原极限为 \(c_f y^4\,dy/24\)。它在 0 和 1 无原子，故可直接在 \([0,1]\) 上取极限。应力迹的实性与旋转不变性是同一物理标签的等式。[真实标签的实性和标量性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Centered.lean#L64-L75)

再假定一个代表确为单个时间切片上的乘法 \(Y_a\)，并在每个固定的正时间分离紧区间上再现 (2) 的实际极限。有限 Wilson 时间圆的一切中心化协方差均非负，因为其分子为 \(\|T^{k/2}(Y_a-\langle Y_a\rangle)T^{(N-k)/2}\|_{\rm HS}^2\)。取任何非零非负 \(h\in C_c^\infty(\mathbb R)\)，则时间涂抹 \(a\sum_n h(an)Y_a(n)\) 的普通方差至少包含 \(\epsilon\le|a(n-m)|\le\delta\) 上的双和。先取原迭代极限，再令 \(\epsilon\downarrow0\)，其下界至少为 \(\int_\epsilon^\delta (h*\check h)(t)C_{s,f}(t)\,dt\)，其中读者取原混合表。因 \((h*\check h)(0)>0\) 和 (2)，普通方差仍发散。原多时支架在重叠区的普通协方差可能带符号，故该时间涂抹推论须逐个核实严格单片乘法条件。[实际 Wilson 正转移与热圆正谱权](thermal_spectral.md)

对十月实际跨时场还可以作一个固定格步的检验。取真实迹代表，按锚点时间反射和复共轭平均，仍是同一物理商类，且每个配置上的新代表均为实、时间反射偶。设其微观时间半宽为 \(s\) 格，取固定偶数 \(q>2s+2\)。把四维光滑涂抹的时间和改成在单个 \(q\) 格等差数列上取值，权重改为 \(qa\,h(qan)\)。每个较大周期都能容纳固定测试支撑及其两端余量。两个不同的取样锚点之间有一张正中的站点反射面，另一张反射面也避开两份支架。站点反射正性给每一对中心化插入的普通协方差以非负号，对角项也是方差。因此上述舍弃小于 \(\epsilon\) 时距的下界适用于这个**真实固定微观支架**上的时间采样。每个固定物理分离紧集的 Riemann 极限仍是原表，故其普通方差发散。全格时间和把多支彼此错开的采样列叠加，列之间相邻支架的普通协方差需要另控。[真实场的固定微观支架](wall_fields.md) · [逐配置的反射作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L15-L19)

### 真迹的不变质量谱与一个随机正的二点延拓

采用 \(\Delta_s(r)=\sqrt{s}\,K_1(\sqrt{s}r)/(4\pi^2r)\) 归一，写去除真空常数后的标量正谱为 \(W_s(x)=\int\Delta_\sigma(|x|)\,d\rho_s(\sigma)\)。则每个上述读者都有
\[
       \rho_s([0,S])\sim \frac{g}{48\pi^2}\frac{S^3}{\log^2 S}
                   \qquad(S\to\infty).                                      \tag{2a}
\]
为证此式，取 \(\widehat f\in C_c^\infty(\{|\mathbf p|\le P_0\})\) 非零。(2) 的推导同样适用于此 Schwartz 空间测试，因 \(W_s(r)\) 在任意 \(r\ge r_0>0\) 上按正质量壳表示单调有界。取 \(\|f\|_2^2=\int |\widehat f(\mathbf p)|^2d^3p/(2\pi)^3\)。单片能量测度累积正是将 \(d\rho_s(\sigma)|\widehat f(\mathbf p)|^2d^3p/(2\pi)^3\) 乘以 \(\mathbf1_{\sigma+|\mathbf p|^2\le E^2}/(2\sqrt{\sigma+|\mathbf p|^2})\) 后积分，低质量固定紧集的贡献一致有界。定义 \(K(S)=\int_1^S\sigma^{-1/2}d\rho_s(\sigma)\)。在 \(\sigma\ge A\) 上，动量分母与 \(\sigma^{-1/2}/2\) 的比在 \([(1+P_0^2/A)^{-1/2},1]\)。故用 \(E^2=S\) 及 \(E^2=S+P_0^2\) 两个能量端点夹住 \(K(S)\)，再令 \(A\to\infty\)，得到 \(K(S)\sim g S^{5/2}/(40\pi^2\log^2S)\)。最后 \(\int_1^S\sqrt{\sigma}\,dK(\sigma)\sim(5/6)\sqrt S K(S)\)，由分部积分以及 \(\int_2^S u^2/\log^2u\,du\sim S^3/(3\log^2S)\) 得证。(2a) 适用于原谱可能有原子或奇异连续部分的情形。[选定迹的规范及独立核积分](ward_audit.md)

这还精确说明全时空光滑涂抹能与哪种普通随机场相容。由 (2a)，\(\int_1^\infty (1+\sigma)^{-3}d\rho_s(\sigma)<\infty\)，而 \(\int_1^\infty(1+\sigma)^{-2}d\rho_s(\sigma)=\infty\)。给定 \(\mu>0\)，取四维欧氏高斯场 \(\xi\) 的谱为 \(d\rho_s(\sigma)/(\sigma+\mu^2)^2\)。其动量协方差为对该测度积分 \(1/(p^2+\sigma)\)，高质量端由前三次逆矩控制，低质量端以局部可积的 \(1/p^2\) 为界。故 \(\Xi=(\Delta_{\rm E}+\mu^2)\xi\) 是正路径测度上普通方差有限的紧支撑光滑测试场，并保留反射正性及四维欧氏对称。离重合点有 \(\Delta_{\rm E}\Delta_\sigma=\sigma\Delta_\sigma\)，所以 \(\Xi\) 的全部单场分离二点与**真实**中心化迹完全相同。一般读者剩余的零动量真空方差可独立加入一个高斯常数。这个实现确定了真实迹所生的线性二点平移表示。其高点为 Wick 矩，未给出原 Wilson 测度上的代理或 (6) 的估计。它也说明仅凭全部分离二点，无法判定全格光滑时间和中局部接触项如何抵消。[广义自由场的局部表象](https://arxiv.org/abs/math-ph/0209035) · [应力迹的四阶位置矩](https://doi.org/10.1103/PhysRevD.96.045011)

## 一次真实空间切割与可在有限时间带内读取的函数

取空间坐标 \(x_1\)，在 \(x_1=0,P/2\) 的两个超平面上记录全部切向细链接，记其 \(\sigma\)-代数为 \(\mathcal S\)。两个超平面的切向方向包括物理时间。十月实际每个格的边数均被 4 整除，故此处每个周期都有两张站点反射面。固定这两张墙，Wilson 最近邻方格作用将两半的内部精确分离，关于 \(x_1=0\) 的反射互换两半并逐边固定墙。把含全部微观支架的一个真实词 \(F\) 放在正空间半边，与两墙都有正物理距离。可先取时间差以使 \(\mathbb EF=0\)。定义
\[
 QF=\mathbb E[F\mid\mathcal S],\qquad
 A_F=\mathbb E|QF|^2=\mathbb E[(\Theta_1 F)F],                  \tag{3}
\]
其中 \(\Theta_1\) 同时取复共轭和空间反射。等号是条件独立和实际 Wilson 反射不变性的结果。对固定分离场词，右边是原始表上的普通分离矩。因而 \(A_F\le C_F\) 对所有充分细格距及足够容纳该词的周期一致，包括真正的四阶迹或任意固定标签的多时词。[实际边数及 side_four](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L67-L76) · [有限格反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Slice/Reflection.lean#L98-L114) · [场词反射的逐配置等式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L15-L19)

在两张墙上只保留时间窗 \(I_j\) 内的切向细链接，取端点均在窗口内，记为 \(\mathcal S_j\)。窗口取成嵌套，在包含词的固定初始时间带两头各扩展 \(jL\)，其中 \(j\) 为非负整数、\(L>0\) 为固定物理尺度。对每个有限格边界作一致取整。可再限制平行于墙的两个空间坐标，公式仍成立，覆盖范围须写入所检验的损失。定义
\[
 B_{F,j}=\mathbb E[F\mid\mathcal S_j]
          =\mathbb E[QF\mid\mathcal S_j],\qquad
 R_{F,j}=A_F-\mathbb E|B_{F,j}|^2=\|QF-B_{F,j}\|_2^2 .          \tag{4}
\]
故每个 \(B_{F,j}\) 均是当前真实 Wilson 数据中的普通 \(L^2\) 时间带函数，且 \(\|B_{F,j}\|_2^2\le A_F\) 与窗口长短无关。如须四个方向的有限物理支架，\(\mathcal S_j\) 只读取临近的 \(x_1=0\) 墙上有限空间方框和有限时间窗。此时 (4) 把省略的另一堵墙与方框外数据的影响一并记入损失。给定左右半边任意两词 \(F,H\)，条件独立还给 \(\mathbb E[\overline H F]=\langle QH,QF\rangle\)。两词分别使用自己的窗口，替换两个因子的绝对误差至多 \(\sqrt{A_H R_{F,j}}+\sqrt{A_F R_{H,k}}\)。这些恒等式对有限周期成立，完全使用同一份路径测度。

损失可以从下界证书反推。选墙窗内的任意有限字典 \(\varphi_1,\ldots,\varphi_n\)，记 \(K_{ij}=\mathbb E[\overline{\varphi_i}\varphi_j]\)，\(v_i=\mathbb E[\overline{\varphi_i}F]\)，则
\[
              0\le R_{F,j}\le A_F-v^*K^\dagger v .                \tag{5}
\]
\(K^\dagger\) 是 Moore–Penrose 逆，所有项在一个实际周期内可读取。把有限字典取遍，右端的下确界恰为 (4)。采用任意一个拟合函数 \(\varphi\) 时，\(A_F-2\operatorname{Re}\mathbb E[\bar\varphi F]+\mathbb E|\varphi|^2\) 也是有效上界。这些公式控制的目标量在格距上有界。用有限样本认证需要另计矩估计误差。原词规范不变，墙链接生成的 \(\sigma\)-代数在各顶点规范作用下不变，故可将 \(B_{F,j}\) 取成规范不变版本。有限格上对矩阵系数乘积逐顶点作 Haar 平均可产生在不变子空间稠密的字典，这一步只用紧群的 Peter–Weyl 定理。

## 时间相关传递到指定相的条件

假设实际时间周期和所选粗化满足两带 HGR 上界，空弧的较短物理长度为 \(d\) 时上界为 \(C e^{-g_{\rm br} d}\)，其中 \(g_{\rm br}>0\) 对格距和体积一致。三段桥给 \(g_{\rm br}=\operatorname{arcosh}(1/(2c))/\ell\) 的情形须满足相应的时间格适配条件。固定一个小的正时间盒，空间坐标 \(x_1\) 落在 \((0,D)\)，并为各词的固定微观边保留余量。给任意词先取时间差 \(Y=\tau_hF-F\)，\(h>0\) 固定。另一份词取时间反射 \(\Theta_4Y\) 后向 \(x_1\) 负向平移 \(D\)，故其完整支架落在空间负半边。这样可以使用 (3)–(4) 同时控制原目标两端，词本身无需具有空间反射宇称。

对这两个固定模板分别设
\[
 \mathcal R_{Y,j}=\limsup_{p\to\infty}\limsup_{a\to0}R_{Y,j}(a,P_p).
\]
外层沿原体积提取。若每个模板均有
\[
                  \sum_{j\ge0} e^{m j L}\sqrt{\mathcal R_{Y,j}}<\infty       \tag{6}
\]
且 \(0<m<g_{\rm br}\)，则平移相距 \(t\) 的上述两词配对在混合极限中绝对值至多 \(C_{F,m}e^{-mt}\)。特别地，若 \(\sqrt{\mathcal R_{Y,j}}\le C_F e^{-\gamma jL}\) 对这族模板有共同的 \(\gamma>0\)，可取每个 \(m<\min(g_{\rm br},\gamma)\)。

证明时将 \(QY\) 截断为 \(B_{Y,0}+\sum_{j=0}^{J-1}(B_{Y,j+1}-B_{Y,j})\)。第 \(j\) 个差的平方范数至多 \(R_{Y,j}\)，而可读时间带向两侧扩展了 \((j+1)L\)。层 \(i,j\) 的 HGR 上界及重叠时的 Cauchy–Schwarz 给出范数之积乘 \(C\exp[-g_{\rm br}(t-iL-jL-O_F(1))_+]\)。因所有项中心化，此式适用于双线性及复配对。给定 \(J,t\) 后先完成两个原极限，此时另一条热弧自动足够长。未保留的两侧余项至多由 (4) 的平方根乘固定短时范数控制。最后令 \(J\to\infty\)，用 (6) 求双和。这个次序无需在固定周期上把两个窗口扩张到无穷。

写 \(\mu_F(dE,d\mathbf p)\) 为混合正时间向量的联合平移谱，零能已由时间差去掉。原平移反射自配对这时只多了一个空间平移相位，实部为
\[
 \int e^{-tE}\cos(Dp_1)\,d\mu_Y(E,\mathbf p),\qquad
 d\mu_Y=(1-e^{-hE})^2d\mu_F .                                    \tag{7}
\]
实时间谱条件给 \(|p_1|\le E\)。任取 \(u<v<\min(m,\pi/(2D))\)。若 \((0,u]\) 上有质量，(7) 来自 \(E\le v\) 的部分至少为 \(\cos(Dv)e^{-ut}\mu_Y((0,u])\)。高能尾的绝对值至多 \(e^{-vt}\|\mu_Y\|\)。这与上面的指数界矛盾。固定正时间使 \(\mu_F\) 是有限测度。于是每个可用词在 \((0,\min(m,\pi/(2D)))\) 有空窗。可预先把盒选得足够窄以使 \(\pi/(2D)>g_{\rm br}\)。若 (6) 对这个盒中逐相稠密的词有共同 \(m\)，由混合正谱、相读数连续及相测度满支撑，可把同一空窗传到指定纯相的全部正能谱。[谱锥与所有字符](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L63-L81) · [局部物理盒的逐相稠密](local_word_density.md) · [连续谱滤波的逐相传递](phase_support.md)

## 源导数、接触处方及一个有隙模型的核对

原代码中的一阶系数由实际密度的线性化给出。混合源沿不同标记作乘积和逐级传播。`Mixed.lean` 中构造的滚动多源历程使用 `Spaced` 的原周期中心间距。输出 `FixedBounds` 先固定标签、差分列表以及物理间距 \(r>0\)，再给对充分细格距和所有周期成立的界。完整接触处方另以局部 Taylor 减法定义连续分布，公开桥在离碰撞对角的测试上识别其与同一场表相等。这些对象的量词没有给 (6) 中的条件估计。式 (2) 直接说明单片原始方差与接触延拓在这里须分别检验。[实际一阶密度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/MULTISOURCE/First.lean#L95-L101) · [混合源的选距和传播](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/MULTISOURCE/Mixed.lean#L57-L115) · [全周期分离差分界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) · [接触 Taylor 减法](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Contacts/Score/Formula.lean#L37-L56) · [接触分布的识别范围](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ContactBridge.lean#L13-L19)

在四维自由质量 \(M>0\) 标量中，用光滑测试逼近距空间平面 \(r>0\) 的点，先对每个测试场取条件均值，再让测试趋于点。所得极限在普通 \(L^2\) 中存在，是平面迹场与 Poisson 核的卷积。切向 Fourier 乘子为 \(e^{-r\sqrt{M^2+|k|^2}}\)，由半空间 Dirichlet 方程或协方差的联合高斯回归直接得到。其普通平方范数正是 \(\Delta_M(2r)=M K_1(2Mr)/(8\pi^2r)\)。边界是一个时间加两个空间维度，令 \(z\) 为这三个坐标，\(s=\sqrt{r^2+|z|^2}\)，则卷积核为 \(rM^2K_2(Ms)/(2\pi^2s^2)\)。只取 \(|z_t|\le w\) 得到一个可读窗口的试探函数。边界协方差乘子 \(1/(2\sqrt{M^2+|k|^2})\le1/(2M)\)，因此 (4) 的损失至多为核在 \(|z_t|>w\) 的平方积分除以 \(2M\)，对每个 \(\gamma<M\) 为 \(O(e^{-2\gamma w})\)。这是 (6) 在有隙且具有四维旋转对称模型中的可复算例。真实 Wilson 的 (3)–(5) 和短距障碍 (1)–(2) 都已由原家族推出，真实横墙时间尾 (6) 的速率仍待动力学估计。[自由核的物理归一化](ward_audit.md) · [Bessel 积分表示](https://dlmf.nist.gov/10.32#E10) · [独立复算程序](physical_field_buffer.py)
