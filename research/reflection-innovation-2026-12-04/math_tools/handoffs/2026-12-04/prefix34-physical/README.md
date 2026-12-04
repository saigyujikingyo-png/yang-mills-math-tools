# 十月立方热圆上的裸磁剪切与同盒时间真空

在十月选定的四维普通各向同性 SU(2) Wilson 格族上，\(a=a_N\)，空间和时间各有 \(L=D/a\) 格，\(D\) 是运行允许的固定物理周期，\(V=L^3\)。取同起点空间基本面半迹 \(B\)，写

\[
 g_x=(B_{xz,x}-B_{yz,x})/\sqrt2,\qquad h=V^{-1/2}\sum_{\mathbf x}g_{\mathbf x}.
\]

对任意事先固定的槽数 \(k\ge1\) 和物理间距 \(r>0\)，充分细的原格上，只要所有锚点两两的周期距离至少为 \(r\)，就有

\[
 \boxed{\quad \beta^k\left|\mathbb E_{\rm cub}\prod_{j=1}^k g_{x_j}\right|
       \le (2a^{3+1/16})^k .\quad}                                  \tag{1}
\]

细化起点可依赖 \(k,r\)，对位置及运行的全部周期一致。这里调用十月固定源码中的通用裸插入比较定理。下文给出针对这一剪切的纸面推论，未重编译上游 Lean 库。[十月固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)

在同一立方热圆，令 \(W^{\rm cub}_n=\mathbb E_{\rm cub}[h(0)h(n)]\)。当 \(\min(n,L-n)a\) 有固定正下端时，按位置取和给出

\[
 0\le \beta^2 W^{\rm cub}_n\le4V a^{6+1/8}
       =4D^3 a^{3+1/8}.                                              \tag{2}
\]

左端由普通时间正转移给出。升能谱的非负部分同受此上端。应用于连续相还须匹配同一目标词、缓冲及归一化。对于先在这个空间盒取无限时间的 \(W_n=\langle h\Omega,P^n h\Omega\rangle\)，第三节给出只需一项热纯度增长条件的传递。另有不经过热迹的[同盒局部测量与量词反例](BLOCK.md)。

## 1　把裸基本面放进十月的通用估计

以下论证也给出保守幂次 \(d=1\) 的版本。令 \(F_x=\beta a^{-d}g_x\)。原定义 `Tucked F d` 先乘回 \(a^d\)，检查的是 \(\beta g\) 的局域性、规范不变性、全配置上界、方向左导数和这些费用的增长率。\(F\) 的平移支架固定，裸面半迹为真实链接矩阵及其共轭的多项式，连续且规范不变。对每个配置，左乘 \(\exp(tA_e)\) 后矩阵元实解析，逆边取逆序右乘。用乘法求导，\(j\) 次左导至多生成 \(4^j\) 个有序项，每次把该方向的生成元放在四根链接之一的相应侧。此前放入的矩阵不随新的链接变化。各链接酉，归一迹绝对值至多为各因子的算子范数之积。用固定 \(c\ge1\) 支配颜色表示范数，取固定 \(R\) 覆盖各读取边起点到锚的距离。当预算的空间幂和导数阶为 \(s_N,t_N\) 时，

\[
 \left|D_{A_1}\cdots D_{A_j}(\beta g)\right|
 \le \sqrt2\,\beta\,[4c(1+R)^{s_N}]^j,\qquad 0\le j\le t_N .
\]

这是全配置上界，含健康区域边界处所要求的原解析函数。方向代价只用原阈值至多 1。\(\|\beta g\|_\infty\le\sqrt2\,\beta\)。真实运行给 \(s_N\ge2\) 且 \(J_N=2^{s_Nt_N}\) 对每个 \(\epsilon>0\) 最终至多 \(a^{-\epsilon}\)。所列导数代价被固定常数乘 \(\beta J_N^b\) 支配，\(b\) 只依赖固定支架和表示。原裸端 \(\beta=O(1+\log(1/a))\) 对周期一致，故两项费用均满足亚幂预算。这就验证了 `Tucked`，无须指定裸面等于某个参考场。[原预算与解析条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L120-L167) · [乘回格距幂及方向费用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/RawTop.lean#L24-L55) · [Tucked 的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Hits.lean#L47-L51) · [同一次运行的亚幂费用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L24-L32) · [原裸端斜率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L29)

原定理 `prepared_rows` 在实际 `Run` 的 `Makes`、`Tabs`、`Scrim`、简单群及 `Fridge` 数据下接受任何满足连续、固定支架和上述费用的 \(F\)。它在本运行的 \(d\) 级参考空间找到一个可随 \((N,p)\) 改变的行，使相应插入与 \(F\) 的差在中心棋盘复制后的每格费用至多 \(\varepsilon_N=a^{1/16}\)。原定义 `Owed` 的先后次序是先选充分细的固定比较层，再选充分细的紫外格，并对全部周期同时成立。[实际运行的数据](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L64-L76) · [通用裸插入定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Paid.lean#L39-L50) · [棋盘费用的量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rent.lean#L16-L28) · [格距与对数尺度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99-L117)

## 2　低阶标签与逐槽相乘

每个颜色喷射坐标的权为 \(j+2\)，\(j\ge0\)。到 \(d=1\) 只出现恒等元。到 \(d=3\)，除常数外只可能有色张量的线性项。在基本表示 SU(2) 下，单位四元数 \(1,i,j,k\) 的四个伴随作用平均为零。该平均逐颜色输出作用于所有径向 Taylor 张量，也在其约束子空间内为零。因此任一颜色不变线性泛函都为零，\(d=3\) 的参考标签也全为常数。\(d=4\) 已含颜色不变二次式。原截断插入对恒等方向是配置上的常数，允许其系数取决于 \((N,p)\)。[标签权及颜色不变子空间](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Polynomial.lean#L50-L111) · [颜色作用于每个张量输出](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Jet.lean#L55-L67) · [局部支架的恒等元](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L139-L148) · [柱函数的线性变换](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L76-L90)

记这个常数为 \(c_{N,p}\)，\(R_x=c_{N,p}-F_x\)。对于每个固定有限 \(S\) 和固定 \(r>0\)，原文的 `cohort` 在同一归一化立方 Wilson 律上给

\[
 \left|\mathbb E_{\rm cub}\prod_{j\in S}R_{x_j}\right|
 \le\varepsilon_N^{|S|}
\]

并对所有满足间距的位置一致。首先取一槽。坐标交换 \(x\leftrightarrow y\) 和平移使 \(\mathbb E_{\rm cub}F_x=0\)，故 \(|c_{N,p}|\le\varepsilon_N\)。对指定的 \(k\) 个分离点，同时选好全部有限个子集的细化起点，展开 \(\prod(c_{N,p}-R_{x_j})\) 得 \(|\mathbb E_{\rm cub}\prod F_{x_j}|\le(2\varepsilon_N)^k\)。乘回 \(a^{dk}\)，取 \(d=3\) 即得 (1)。仅用 \(d=1\) 时右侧是 \((2a^{1+1/16})^k\)，也已给 \(\beta^2a W^{\rm cub}_n=O_D(a^{1/8})\)。空间求和在逐点一致估计后进行，支付 \(V^{k/2}\)。各时间槽分开时，同一空间位置可任意重用。[分离词棋盘不等式及时间、空间量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L30-L66) · [全部周期的细化滤子](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L12-L21)

### 同一立方热圆上的整张空间面表

令 \(F_{o,x}=\beta a^{-3}(B_{o,x}-\mathbb E_{\rm cub}B_o)\)，\(o\) 遍历三个空间面向。实际均值只是一项有界的 \((N,p)\) 依赖常数，平移、方向导数、固定支架及亚幂费用保持成立。各槽可取不同面向。对任意复系数表 \(b\) 以及 \(H_b=\sum_{o,\mathbf x}b_{o,\mathbf x}(B_{o,\mathbf x}-\mathbb E_{\rm cub}B_o)\)，于是有

\[
 0\le \beta^2\mathbb E_{\rm cub}[\overline{H_b(0)}H_b(n)]
 \le 4a^{6+1/8}\|b\|_1^2
 \le 12V a^{6+1/8}\|b\|_2^2 .                                    \tag{2a}
\]

左端用热迹本征基逐项平方。三个源类型固定，逐位置上界统一，因此 \(b\) 可以随格距变化。(2a) 同时覆盖全部动量、两种无迹极化和标量方向的升能部分，对 \(P\) 的严格升能矩阵元减恒等元无影响。如果必须在真空上分析标量等时平台，还要使用同一真空的中心化。

## 3　从立方圆到相同空间的时间真空

写 \(P=T/\|T\|\)，\(p_0=(\operatorname{Tr}P^L)^{-1}\)，\(\Omega\) 为单位真空。对 \(m\ge1\) 固定，置 \(l=\lfloor L/(2m)\rfloor\)，\(s=L-2ml\)，在中央片上取自伴乘法 \(M=\beta h\)，置 \(A=P^{l/2}MP^{l/2}\)。这样即使 \(2m\) 不整除 \(L\)，原立方热圆上仍恰有

\[
 \mathbb E_{\rm cub}\prod_{j=0}^{2m-1}M(jl)
 =p_0\,\operatorname{Tr}(P^s A^{2m})
 \ \ge\ p_0\langle\Omega,A^{2m}\Omega\rangle
 \ \ge\ p_0(\beta^2W_l)^m .                                        \tag{3}
\]

第一项不等式在正算子 \(A^{2m}\) 两侧使用 \(P^s\succeq|\Omega\rangle\langle\Omega|\)，第二项是对 \(A^2\) 在 \(\Omega\) 上作 Jensen。所有实际时间缝都是整格，分数次幂只参与记账。最小物理时距趋于 \(D/(2m)>0\)。逐个展开空间和，用 (1) 提供上端 \(V^m(2a^{3+1/16})^{2m}\)。对任意 \(na\to\tau>0\)，选 \(D/(2m)<\tau\)，最终 \(l\le n\) 且 \(W_n\le W_l\)。得到

\[
 \boxed{\quad \beta^2 a W_n\le4D^3 a^{33/8}p_0^{-1/m}.\quad}       \tag{4}
\]

在每个固定 \(D\)，若 \(-\log p_0=O_D(\log(1/a))\)，对每个 \(0<\epsilon<33/8\) 可事先取固定的足够大 \(m\)，得到 \(\beta^2aW_n=O_{D,\tau,\epsilon}(a^{33/8-\epsilon})\)。单个可用原场配分比测的条件是

\[
 -\log u_L=O_D(\log(1/a)),\qquad
 u_L=\frac{Z_{2L}}{Z_L^2},\qquad p_0^2\le u_L\le p_0 .
\]

这里仅加倍时间，保持同空间及同一裸耦合。左右不等式来自对热概率平方求和，故两项对数增长条件等价。固定 \(m=1\) 的等距布局用于 \(\tau>D/2\)，也可直接在任一分离正圆弧应用 (2) 并支付 \(p_0^{-1}\)。全阶固定矩使任何有限的多项式损失都可接受。原运行的分离场估计给了 (1)，本次核读没有取得固定物理体积纯度所需的下端。[Wilson 正转移](https://doi.org/10.1007/BF01614090) · [同空间时间纯度的原配分定义](../../../../scalar/thermal_purity_transfer.md)

**热迹量词对照。** 取 \(D=1,a=L^{-1}\)，\(\Omega,e\) 本征值 \(1,s=1-1/L\)。其余 \(2^L\) 个本征值均取 \(s\)。令自伴观测 \(M=\sqrt L(|e\rangle\langle\Omega|+|\Omega\rangle\langle e|)\)。则真空唯一，\(a\langle M\Omega,P^nM\Omega\rangle=s^n\to e^{-\tau}\)，两步损失 \(L(1-s^2)\to2\)。任意固定 \(k\) 个 \(M\) 的归一化热矩绝对值至多 \(2L^{k/2}p_0\)，小于格距的每个固定正幂。此例检验正转移、任意固定阶分离矩和真空提取的逻辑关系。它是谱模型，未赋予它 Wilson 局域作用。

## 4　文献边界与复算

Faria da Veiga 与 O'Carroll 的式 (30)、(32) 取缩放插入 \(\operatorname{ImTr}(U_p-I)\)，并给它的有源生成函数上界。基本表示 SU(2) 的本征值是 \(e^{\pm i\theta}\)，所以该虚迹逐配置为零，本文的实半迹则为 \(\cos\theta\)。十月的棋盘费用本身是原立方 Wilson 期望的根；同空间真空的额外费用在 (3) 中单列。[原论文第 11 页及式 (30)–(32)](https://arxiv.org/pdf/2205.07376#page=11) · [棋盘根的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Tiling.lean#L219-L228)

从仓根运行标准库命令。程序使用有理数，在非对易矩阵和非整除的时间圆上核对 (3)，检查颜色平均、位置和的幂次、纯度两侧及两种量词反例。它只读文件。2026 年 12 月 4 日另从公开固定提交逐件读回了所列的 16 个原始源码文件，SHA-256 均与本地副本相同。

~~~sh
python3 -B math_tools/handoffs/2026-12-04/prefix34-physical/verify.py
~~~

~~~sh
d=math_tools/handoffs/2026-12-04/prefix34-physical
python3 -B "$d/verify.py" --source /path/to/OpenAI-YM-20261028
~~~
