# 在十月构造选定的 Wilson 格上检验短圆谱界

已有 \(3^3\) 与 \(6^3\) 数据使用的四维 \(SU(2)\) 作用、基本表示及 Haar 归一与公开构造一致。两盒按退禁闭温度匹配。**固定提交中用于存在性证明的具体 Wilson 格族不含这两个点**。从固定物理空间的一层走到另一层，格数比为奇数。实际构造还有可从源码证明的更强预算下限。本文给出一项可在原格族直接提出的量，只需一个空间轴向移位。它的数值及所需的两次极限仍然未知。[公开 \(SU(2)\) 入口，固定提交 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ConcreteSU2.lean#L7-L18) · [两种实测温标和三阶空间移位](mixed_wilson_refinement.md) · [六格普通十步纯度](mixed_paired_sewn.md)

## 公开定理与选定的运行

公开的有限格是 \((\mathbb Z/L)^4\)，每条正链接取独立概率 Haar，Wilson 密度为 \(\exp[-\beta\sum_p(1-\tfrac12\operatorname{ReTr}U_p)]/Z\)。对任意指定的 \(L,\beta\)，这个有限维积分都有意义。公开定理另行选择一族参数、插入和极限。它的 \(SU(2)\) 实例采用定义复二维表示。公开定理中的正斜率只约束足够细的裸耦合，并未列出各层数值。[有限格与 Haar 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L10-L57) · [公开的运行耦合条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L11-L22)

下面指名源码在证明中使用的见证 \(C_*=(\mathtt{fundedRun}\;h_G\;h_b).\mathtt{family}\)，并用 \(\mathtt{wilsonFamily}\ C_*\) 映到公开接口。证明先选 \(C_*\)，随后选择体积子列和相。公开 \(SU(2)\) 入口把阻塞核罚参数取作 \(b=1\)。裸作用中的 \(\beta\) 是另一字段。这一实现的预算约束适用于这个指名见证。公开存在命题本身并未要求所有满足其结论的格族遵守这些预算。[公共入口的 \(b=1\)](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/Solution.lean#L3-L10) · [选择运行及其内部收据](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L12-L31) · [存在性证明使用的同一族](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L17-L25) · [四个参数向公开格的映射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L19-L45)

## 格距、预算和裸耦合

记 \(p\) 为物理体积索引，\(m\) 为格距索引，\(n\) 专指辅助热圆的格步数。设 \(P_p\) 是原空间和原时间的公共物理周期，\(r_i\) 是从第 \(i\) 层到下一层的细化倍数。日程正好给出

\[
 4\mid P_p,\quad P_p\uparrow\infty,\qquad
 D_0=1,\quad D_{m+1}=r_mD_m,\quad r_m\ge3\text{ 为奇数},\qquad
 a_m=D_m^{-1},\quad L_{m,p}=P_pD_m .
 \tag{1}
\]

例如令 \(P_p=4(p+1)\)、\(r_i=3\)，就得到了一个形式上的 \(\mathtt{Schedule}\)，其中 \(4\to12\) 确实成立，且 \(\log r_m/\log D_m\to0\)。实现中 \(\mathtt{Levels}\) 同时要求 \(\mathtt{Fits}\)。其 \(\widehat\beta_m>1\)、\(\mathrm{cover}_m=\lceil(\log\widehat\beta_m)^2\rceil\) 与 \(100(\mathrm{cover}_m+1)\le L_{m,p}\) 已给 \(P_p\ge200\)。各步还有

\[
 r_i\ \ge\
 (1+\mathrm{paths}+\mathrm{width}^{-1}+\mathrm{columns}
          +\mathrm{relaxation}+\mathrm{supportExponent})^{J(i+1)^2}
 > 2^{16},\qquad r_i\ge65537.                                 \tag{2}
\]

这里 \(J\ge4,\ \mathrm{columns}\ge1\)，路径、宽度和支撑指数为正，\(\mathrm{relaxation}\cdot\mathrm{width}\ge12\)。已知这些条件就足以排除 \(4\to12\) 作为实际运行的两层。更换到任一细化子列只会将若干 \(r_i\) 相乘。[日程递推](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L79) · [格距与对数尺度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99-L130) · [正性及 \(\widehat\beta\)](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L45-L85) · [Fits 的四项数值条件与 Levels](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L97-L139)

真实裸端点是 \(\beta_{m,p}=C_*.\mathtt{path}.\beta(m,p,m)\)。固定顶层 \(m\) 和体积 \(p\)，令 \(b_i=C_*.\mathtt{path}.\beta(m,p,i)\)。该条历史的 \(b_0=\bar\beta\)，且

\[
 |b_{i+1}-b_i-c\log r_i|\le d_{i+1}
 \le \frac{\log r_i}{J(i+1)^2},\qquad
 \left|\beta_{m,p}-\bar\beta-c\log D_m\right|
 \le\sum_{i<m}d_{i+1}\le\frac{\log D_m}{16}.                 \tag{3}
\]

式中 \(d_{i+1}\) 是该层允许的漂移。特别地，\(\beta_{0,p}=\bar\beta\) 对所有体积精确相等。式 (3) 在同一条历史内求和，允许独立顶层和体积对应不同的细端点。参考值 \(\widehat\beta_m=\bar\beta+c\log D_m\) 和裸端点之间只给出了误差界。[真实裸端点与原 Wilson 权](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L24-L46) · [运行、逐步漂移与两端条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L201-L240)

对本例，\(-\operatorname{ReTr}(XY)/2\) 归一下的三个 Pauli 生成元满足 \([A,B]=2C\) 及循环式。每个 \(\operatorname{ad}(A)^2\) 的迹为 \(-8\)，故源码定义的 \(C_A=8\)、\(c=11C_A/(24\pi^2)=11/(3\pi^2)\)。由 (2)–(3) 和 \(\bar\beta>1\)，即使只用 \(\mathtt{Fits}\)，全部 \(m\ge1\) 的 \(SU(2)\) 裸耦合也大于 \(1+(c-1/16)\log65537=4.42704644\ldots\)。对数首项的精确结论是对每个 \(\epsilon>0\)，当内部层 \(i\) 充分大，对所有 \(m\ge i\) 和所有 \(p\)，\(\lvert b_i/\log D_i-c\rvert<\epsilon\)。这些结论未给能以特定十进制数代入的调谐表。[表示内积与斜率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L179-L184) · [基本表示的三个括号](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Examples/SU2.lean#L48-L52) · [实际运行的统一首项](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L30)

### 指定见证上的更强数值排除

对上述 \(\mathtt{fundedRun}\)，还可沿源码逐字段核实两条较强的数值限制。写 \(R=\mathtt{fundedRun}\)。\(R.\mathtt{family.path}\) 采用 \(\mathtt{Issue.trail}\ R.T\)，即 \(\mathtt{Recipe.make}\) 的首分量 \(R.\mathtt{alloy.B.a}\)。\(\mathtt{alloy}\) 保存了 \(Y:\mathtt{Bar}\)、\(\mathtt{Wait}\ Y\) 和 \(\mathtt{Directed}\)。后者的 \(\mathtt{valid}\) 给出对这些同一参数的 \(\mathtt{Paid}\)，其中 \(\mathtt{Paid.bar}\) 断言 \(\bar\beta=Y.\mathtt{value}\)。[Run 与 family](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L30-L53) · [Alloy 与 Bolt](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Org/Input.lean#L47-L62) · [trail 的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/SOURCE_HISTORIES/Issue.lean#L97-L104) · [make 的首分量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shoot/Race.lean#L54-L56) · [Directed.valid](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PCalc/Band.lean#L24-L35) · [Paid.bar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Price/Intent.lean#L145-L152)

1. \(\mathtt{Bar.threshold}\) 要求对**每个实数** \(x\ge\bar\beta\) 都有 \(\exp[(\log\log x)^2]/\sqrt{x}\le1\)。取 \(x=\exp(13.7)\)，有 \((\log13.7)^2>13.7/2\)，故 \(\bar\beta>\exp(13.7)>890911\)。更精确地，设 \(y_+\) 是 \((\log y)^2=y/2\) 在 \([13.7,16]\) 上的唯一根。其左侧邻域仍违反该条件，故 \(\bar\beta\ge e^{y_+}\simeq896677.20\)。由 (3) 的 \(c>1/16\)，各层各体积的裸端点均至少为 \(\bar\beta\)。又因 \((\log\bar\beta)^2>13.7^2>187\)，\(\mathtt{sizeT}\) 给 \(P_p\ge18900\)。源码对另一个未公开数值的门槛 \(\mathtt{betaEntry}\) 还取最大值，以上只给下界。[Bar.threshold](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Price/Intent.lean#L122-L127) · [选取一个可用门槛的存在性证明](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Price/Length.lean#L19-L36)
2. 同一 \(R\) 持有 \(\mathtt{R2I.Funded.fixed}\)，给出每层 \(\mathrm{supportExponent}=100\)。因而 (2) 直接增强为 \(r_i>102^{J(i+1)^2}\ge102^{16}=137278570509061218398719233294336\)。筛选体积或细化子列都不会改变这些底层参数。这里的巨大常数是这一份存在性证明选择的预算。[实际运行具备 Funded](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L26-L44) · [Funded.fixed 在第 68 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L72)

第一个排除可用纯有理数复核。取 \(z=127/147=(13.7-1)/(13.7+1)\)，则 \(\log(13.7)>2\sum_{i=0}^{27}z^{2i+1}/(2i+1)>0\)。下面的断言验证其平方已超过 \(13.7/2\)。精确根的十进制近似仅供阅读。

~~~python
from fractions import Fraction
z = Fraction(127, 147)
lower = 2 * sum(z ** (2*i + 1) / (2*i + 1) for i in range(28))
assert lower**2 > Fraction(137, 20)
~~~

## 一个真正兼容的首对，以及一个标量输入

固定上述 \(R\) 和任一 \(p\)，查询 \(P=P_p\)、\(r=r_0\) 及真实裸端点。下面两行都是构造的确定参数公式。空间平移的物理距离取原始坐标单位 \(1\)，短圆物理周长取 \(P/2\)。因此 \(h\) 个格步的平移始终为 \(P\) 阶，而 \(2n=L\) 的长圆正好是公开构造使用的四维周期立方。

| 网格层 \(m\) | \(a\) | 空间边 \(L\) | 辅助时间步 \(n\) | 轴向平移格步 \(h\) | 计算两种圆所用的同一裸耦合 |
|---|---:|---:|---:|---:|---|
| \(0\) | \(1\) | \(P\) | \(P/2\) | \(1\) | \(\bar\beta\) |
| \(1\) | \(1/r\) | \(rP\) | \(rP/2\) | \(r\) | \(C_*.\mathtt{beta}(1,p)\in\bar\beta+c\log r+[-d_1,d_1]\) |
| \(m\) | \(1/D_m\) | \(P D_m\) | \(P D_m/2\) | \(D_m\) | \(C_*.\mathtt{beta}(m,p)\) |

在每行原空间上取完整 Gauss 投影的 Wilson 正转移 \(T\)，\(Z(j)=\operatorname{Tr}T^j\)。缩短时间的 \(L^3\times n\) 是用同一 \(T\) 定义的辅助积分。该矩形与其轴向移位迹可用原 Wilson 面作用定义。\(Z(2n)=Z(L)\) 就是原立方配分。记 \(U_x\) 为上述 \(h\) 格平移，\(M\) 为向两个指定空间轴字符均非平凡的联合子空间的正交投影，\(K=T^{n/2}\)，\(c_P=1-\cos(2\pi/P)\)。由 \(4\mid P\) 可知 \(n\) 为偶数。只需考虑一个非负标量

\[
 V_{m,p}
 =\frac{Z(n)\,[Z(n)-\operatorname{ReTr}(U_xT^n)]}{Z(L)}
 =\frac{Z(n)}{2Z(L)}\,\|K-U_xK\|_{\rm HS}^2 .                 \tag{4}
\]

每个 \(M\) 内的能量本征态对 \(I-\operatorname{Re}U_x\) 的贡献至少为 \(c_P\)，其余态贡献非负。令 \(\lambda_0=\|T\|\)，由 \(Z(2n)\le\lambda_0^n Z(n)\) 得到

\[
 \frac{\operatorname{Tr}(M T^n)}{\lambda_0^n}
 \le \frac{\operatorname{Tr}(M T^n) Z(n)}{Z(2n)}
 \le \frac{V_{m,p}}{c_P}.                                      \tag{5}
\]

式 (4) 等于一个短圆轴移亏量 \(1-\operatorname{ReTr}(U_xT^n)/Z(n)\) 除以同空间同耦合的普通热纯度 \(Z(2n)/Z(n)^2\)。可估计这一个组合，也可分别估计两个因素并保留联合误差。单一轴移已覆盖所有混合字符。以往三阶平移四个等重字符和 \(27/64\) 的特殊乘子不进入 (5)。这项条件会连同部分纯轴向激发一起估计，可能比直接检验混合投影更严格。[原短圆谱不等式与谱传递条件](mixed_paired_short_circles.md) · [Giusti 与 Meyer 的移位热圆](https://arxiv.org/abs/1011.2727)

令 \(p(k)\) 为指定相所沿的最终体积序列。一个足够的真实输入是存在 \(\eta>0\)，使所有充分大的 \(k\) 各有 \(m_0(k)\)，对所有 \(m\ge m_0(k)\) 都有 \(V_{m,p(k)}\le\exp[-\eta P_{p(k)}/2]\)。因为 \(a_m n=P_{p(k)}/2\) 而 \(\log(c_P^{-1})=O(\log P)\)，(5) 给混合扇区的双极限指数至少为 \(\eta\)。这一定量假设有待证明。若没有指名体积序列，可对所有充分大的 \(p\) 提出同一要求，从而覆盖任何允许的进一步抽取。指定相的连续谱结论还使用原先从周期热矩到支撑相的传递。公开源码先在每个适合的固定 \(p\) 取完整网格极限，再沿指定体积子列取极限。进一步抽取同一条已收敛的列保留其值，任意另选的网格和裸耦合没有这项结论。[公开限序](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L75-L90) · [子列的合成、限序与保留](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Orders.lean#L20-L68) · [热动量到指定相的步骤](thermal_momentum_transport.md)

若希望沿用三阶移位，日程构造器另有一个存在性收据 \(\mathtt{AsDivisors}\)，可确保对任一指定正整数 \(c\)，任意体积起点后仍有 \(p\) 满足 \(c\mid P_p\)。在保留此收据的运行上可先选 \(3\mid P_p\) 的体积子列。此时 \(h=L/3\) 在每个盒内确为三阶，但其物理移距是随 \(p\) 增大的 \(P_p/3\)。上表与式 (4) 在每个 \(P_p\) 都保持物理移距为一，直接适用于原先指定的体积序列。[构造器的整除量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Divisors.lean#L19-L26) · [可选日程的体积公式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Price/Waits.lean#L86-L104)

## 旧两格的读数可以用于哪一步

Berg 与 Clarke 表 I 在热力学极限报告 \(\beta_c(4)=2.299188(61)\)、\(\beta_c(8)=2.510363(71)\)。由此取 \(a_c T_c=1/4\)、\(a_f T_c=1/8\)，让 \(3a_c=6a_f\)。这给出了同一经验温标下的两次可复算有限格检验。它们的格数、格距比及裸耦合都与上文指名见证的行参数不同。即使裸耦合的首项对数斜率相同，也还需要证明两条路径给出相同连续层级的普适性，和所需长度单位的换算，才能将这两个点同该见证联系起来。数字 \(T_c\) 未作为换算常数进入 (1)–(5)。[临界耦合及外推，表 I](https://arxiv.org/pdf/1612.07347#page=2) · [原数据的具体尺度与误差](mixed_wilson_refinement.md) · [十步普通热纯度的联合区间](mixed_paired_sewn_data/combined.json)

要在一行用数值替换符号，所需的是该运行的 \(P_p,D_m\) 和实际 \(\beta_{m,p}\) 的精确值或有保证的区间，以及该区间上相应有限格量的控制。源码给出的 \(\mathtt{choose}\)、带宽、漂移及渐近等式足以推出上述排除，没有交付这些参数的小数表。一个数学上的替代途径是直接证明 (4) 在涵盖选定运行的参数区间、空间盒及嵌套限序上一致衰减。现有小盒数据保留为归一、接缝、谱不等式及统计实现的独立实测对照。这次审计只核查了源码定义与数学推论，没有进行新采样或重新编译整个上游工程。

### 公共接口容许显式添入两个实测点

还可给出一个有限前缀的例子，准确描述公开存在命题对实验数据的约束力。从上面的指名见证出发，另造一族 \(\widetilde C\)，令 \(\widetilde P_0=3,\ \widetilde P_{p+1}=P_p\)，\(\widetilde D_0=1,\ \widetilde D_1=2,\ \widetilde D_{m+2}=D_{m+1}\)。两列都严格增加。在所有 \(p\) 的两个新网格层分别设置 \(\widetilde\beta=2.299188,2.510363\)。于是 \(\widetilde p=0\) 的两行恰含已实测的 \(3^3,6^3\) 空间和它们的真实 Wilson 转移。对 \(m\ge2,p\ge1\)，逐项复制原 \((m-1,p-1)\) 的耦合与插入。对 \(m\ge2,p=0\)，取原 \(\beta_{m-1,0}\)。所有额外行的公开插入取零，原标签与概率 Haar 照用。这些额外行只用于将实测的**有限作用与转移**纳入一族。如需读取实测方环，可在两个有限盒仍直接对同一原 Wilson 测度积分。[公共族中可指定的字段](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L57)

\(\mathtt{WilsonRegularity}\) 的统一斜率在新族仍成立，因为充分细的所有裸端点都来自同格距的原表。零插入也满足原有局域、连续和规范不变要求。新体积 \(\widetilde p=0\) 的非空涂抹词为零，空词在每格相同，故该体积有完整网格极限。其余每个体积的网格极限逐字等于原体积。对任意严格递增体积索引 \(\sigma\)，\(\sigma(k+1)-1\) 是原表的一条严格递增索引。原定理给这条索引的子列 \(q\) 后，新表用 \(k\mapsto q(k)+1\) 即读到完全相同的连续层级、相和场。公理、OPE 与迹条件因而继承。由此也可见，换成任意两个正裸耦合能够作同样构造。单靠有限前缀的数值无法决定周期格的双极限衰减率。此处显式添点的新族与前文具有 \(\mathtt{Fits}\) 收据的 \(C_*\) 是两个不同的对象。[有限插入与连续层级的接口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L11-L46) · [Properties 与 JointExistence 的完整量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L177-L188) · [须在每个适合体积存在网格极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L75-L90)
