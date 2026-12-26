# 更大的等价类，近单位匹配到四阶，远处只需线性代价

这里保持十月实际群、表示、历史、裸网格、粗化核和时钟；
[BARRIER](BARRIER.md) 的顶层读数可再放宽。
所用上游纸面结论同 [HARD](HARD.md)。
关键是启动预算的最高阶和方向增长可以直接用**常数截面**控制。
本页为 [有限型正定面权](FINITE.md) 提供格上证明。

## 1　可换的面势

写 \(b=b_N,\ M=e^{(\log\log b)^2},\ t=M/\sqrt b\)，
\(\beta=B^0_{N,p}+s\) 在任意固定实位移紧段。允许把下式的 \(\beta\)
改为 \(\beta'=\beta+o(1)\)，只须所有形状共用且小量一致。
为简记下文把这个新的数仍写作 \(\beta\)。
给各面同一可测、取逆不变类函数势 \(v=v_N\)，\(v(1)=0\)。
要求

1. 在 \(q\le t\)，\(v=\beta s(g)+D_N(g)\)。
   \(D_N\) 在该闭集邻域光滑，在单位的零、一、二阶导数为零。
   对任意单位面及锚在它任一角的原正则活动测试，
   从零阶至 \({\rm order}_N\) 阶有
   \[
                 |\mathcal D (D_N(U_P))|\le b^{-6/5}
                           \qquad(q(U_P)\le t).                           \tag{1}
   \]
   方向取原 BudgetPoint.dirBound 的全体。面本身够小即可。
2. 在 \(q>t\)，只要求
   \[
                      v(g)\ \ge\ \beta t q(g)/8.                          \tag{2}
   \]
   允许 \(v=+\infty\)。

则 [HARD (2)–(3)](HARD.md) 中 \(Z^0\) 可以全换成
\[
                 Z_T^v=\int\exp[-\sum_P v(U_P)]\,dU .                     \tag{3}
\]
结论在所有满足 (1)–(2) 的选择上一致。若沿裸位移改变 \(v\)，
积分导数读的是新势本身的导数。只有在特殊的线性选择中才直接读原 \(S\)。
\(o(1)\) 位移利用 [OFFSET](../physical-infra90/OFFSET.md)
和 [WINDOW](../physical-real89/WINDOW.md) 在固定层及归一矩形差上的连续性处理。

## 2　同时控制最高阶和方向增长

设 \(k={\rm order}_N,\ P_0={\rm power}_N,\ A=\max(k,P_0)\)。
十月实际时钟满足
\[
                     A=O((\log b)^{1/3}).                                 \tag{4}
\]
核对这个上端不依赖人工选择更慢的一套层系。

* [FullVolume/Cross.lean 30–48](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L30-L48)
  的 Run.b 是 [Bandage](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Stage/Iris.lean#L21-L35)。
  其 clock 由
  [Extra/SOURCE_HISTORIES/Reserve.lean 66–74](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/SOURCE_HISTORIES/Reserve.lean#L66-L74)
  的 sectionBudget 给
  \({\rm price}(G,A)\le{\rm columns}_N\le C\log b\)，
  末式见 [Poetry](../../2026-12-12/physical-rg83/INPUT.md)。
* [Next/FOUNDATIONS/Primary.lean 90–142](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L90-L142)
  的 price 是一加所有三元组 \(0\le d,j,P\le A\) 上 basePrice 的正部之和。
  对每个 \(j\ge6,\ P\ge2\)，这个 basePrice 至少为一。事实上
  [Bid/Source.lean 63–74](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Source.lean#L63-L74)
  的 Credit 量化任意该阶、该幂的预算点，可以取阈值一。
  取零号基向量、平坦场、零阶测试。
  [Labels/Reference.lean 22–31](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L22-L31)
  将它写成 \(e_0\)，
  [Source/Local.lean 140–147](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L140-L147)
  的 Sound.unit 令其值恰为一。这给
  \({\rm price}(G,A)\ge1+(A+1)(A-5)(A-1)\)，即 (4)。

因而任一次数 \(j\le k\) 的面导数，测试方向的最大总增长
\((3^{P_0})^j\) 与组合损失 \((Cj)^{Cj}\) 同乘仍是 \(b^{o(1)}\)。
这里仅用单位面所有边起点距所取角至多二。

特别地，设 \(u(g)=s(g)+O(q^6)\) 在单位附近解析，并固定不依赖 \(N,p\)。
则 \(v=\beta u\) 自动满足近场 (1)。在 \(q\le t\)，
\(j\le6\) 阶单位颜色左导数至多 \(C\beta t^{6-j}\)，
更高阶由解析性至多 \(\beta(Cj)^{Cj}\)。
这些估计对四条任意面边给出同样界，因为可将各左增量移到面积的左端，
只留下原边的等距共轭、取逆符号和固定乘积。
也可逐条在复半径 \(c/j\) 上对有序增量用 Cauchy，
积的零阶至五阶消失由面在单位时的六阶消失给出。
乘方向后统一为 \(b^{1+o(1)}t^6=b^{-2+o(1)}\)。
在指数坐标，这恰允许把近场面势替成
\[
       \beta\left(\|X\|^2/2-
                      \Re{\rm Tr}(\rho_*(X)^4)/(24\dim\rho)\right),
                         \qquad g=\exp X,                                 \tag{5}
\]
并在 \(q>t\) 任取满足 (2) 的延拓。取逆不变时奇次项消失。
本结果没有证明可以删去四次项。

## 3　正则空槽和带旗面的共同记账

先设 \(v\le H b\)，\(H\) 固定且充分大。保持
[BARRIER 第 2 节](BARRIER.md) 的实际顶启动。

**无旗面。** 取 [Progress/DIRECTED_RECIPE/Pellets.lean 171–227](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Progress/DIRECTED_RECIPE/Pellets.lean#L171-L227)
的 blankRow，对每张面每个角各取一槽，原支持取四角，锚点取该角。
由 spare、recorded，地址正好如此，HasSlots.regular 说原值恒零。
放入 \(D_N(U_P)/4\)，健康域外取任一规不变 Borel 延拓，
在 \(q=t\) 处仍用光滑芽。支集、规变、平坦值、仿射 Hessian 均合格。
每锚至多二十四项。支集覆盖数一，支持指数在实际
[Funded.fixed](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73)
恰为 100，新增总费用 \(O(b^{-6/5})=o(b^{-11/10})\)。
如需改原指标置换，对每个带符号平移，交换该槽原目标与指定目标即可。
两者有相同正则地址，且在全部原启动上值都为零。
不同地址的交换不相干，原强制指标置换不动。由
[RESTART 第 1–2 节](../physical-real89/RESTART.md) 的同一理由，可为这组
置换取共同向下队伍，原单步 moment 和原活动范数均不变。
原启动留有严格余量，见
[bootN、Plato.gate](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Gain/Motion.lean#L26-L61)
给出的 \(4a\le{\rm glint}/2<1/8\)。

**带旗面。** 把每个非零强制活动乘以
\[
              \prod_{P:\ {\rm corners}(P)\cap I_i\ne\varnothing}
                           \exp[\beta s(U_P)-v(U_P)].                     \tag{6}
\]
(6) 与 BARRIER 的 (4) 区别在于，这里任何触旗的面都缺正则项，
即使该面本身不大。由该文 (3) 及相容标签支集不交，
每个这种面只由一个标签支付，全部读取在该标签支集内。
无旗时掩膜正则项恰好补齐。于是逐场新密度正好是 (3) 中被积函数。

**强制预算。** 顶层原载荷的 logarithm 恒零，
故在 [Ovens/Coffee.lean 49–78](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Ovens/Coffee.lean#L49-L78)
的 solid 中没有非零右标签。左标签支集两两不交而须按交叠连通，
非零项只剩一个原左标签。按 [Padded.fixed](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Padded.lean#L20-L40)
及 lives 和 widen 的单射，每个非空库存 \(I\) 最多一个可能的非零活动，
支集恰是库存的 \(2B\) 邻域并。
其原值非零时恰为 \(\exp[-\beta\,{\rm charge}(I,U)]\)。

由 [Packets.charge](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Packets.lean#L46-L65)
和 [Ownership.due](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/WILSON_STARTUP/Ownership.lean#L33-L72)，
一张 \(q>t\) 且触及 \(I\) 的面，四角均在 \(I\)，
在每个带符号方向中其对应 Key 的 native 都在 \(I\)。
因此所有方向加总后，charge 至少含每张这种面的**整项**
\(s(g)-\lambda t q(g)\)，\(\lambda={\rm clip.linear}<1/16\)。
未用的各项非负。
这是按每个方向到无向面的双射及 share 为方向数倒数得到的，
仅取一个方向的较弱下端在 (6) 中不够用。
乘 (6) 后，超阈面的剩余代价至少是 \(\beta t q/16\)。
每个库存点都须由这种面见证，故至少 \(|I|/4\) 张。
其余触旗面至多 \(24|I|\) 张，由 (1) 仅损失 \(24 b^{-6/5}|I|\)。
新强制项上确界至多 \(e^{-cM^2|I|}\)。

库存按相距至多 \(4B\) 连通，\(B=\lceil(\log b)^2\rceil\)。
对一指定支集点，根可取在它的 \(2B\) 邻域，对树作往返行走，
大小 \(l\) 的库存至多 \((CB)^{8l+4}\) 种。
每个 \(2B\) 邻域由至多 \(5^4\) 个 \(B\) 球覆盖，
并可使覆盖的并连通，故带质量因子后总费用仍至多
\(e^{-c'M^2}=o(e^{-M^{1/5}})\)。没有把 (6) 误作处处不超过一的乘子。

## 4　逐层及矩形

现在两输入在同一队伍中仍满足 [HARD (5)](HARD.md)。
在原方体上按相同的单步推前取得各固定高层的同一归一极限。
下面核实相对 HARD 和 BARRIER 的区别。

* 顶层单边对数比为 \(O_H(b)\)，所有层仍逐点严格正。
  好区内新增项满足完整的正则测试和预算，
  其余只需强制预算及单边对数比。因而
  [GAS (P11)–(P13)](../../2026-12-12/physical-rg83/GAS.md)、
  好区 Hessian 和标记论证都不变。
* 顶层面权仍满足过站点平面的镜像独立。
  [CELLS (P14)–(P16)](../../2026-12-12/physical-rg83/CELLS.md)
  正好只用 \(\min(q^2,tq)\) 的代价。(1)–(2) 给
  \(v\ge\beta\min(q^2,tq)/8-b^{-6/5}\)，
  分母仍可用原小球。对 [ALL (A23)](../../2026-12-12/physical-audit84/ALL.md)
  和 [TOPOLOGY 第 4 节](../../2026-12-12/physical-axis84/TOPOLOGY.md)
  的任意短矩形，棋盘只改用
  \(\exp(c\beta\min(q^2,tq))\) 的小固定 \(c\)。
  所检阈值 \(C_0M^{7/10}/\sqrt b<t\)，因此见证的指数费用仍是
  \(c M^{7/5}\)。延拓过接缝的选择和损失不变。
* 余下的转移、熵与粗带比较同 HARD 第 4–5 节，无额外比特。
  若面权为正定函数，则全部负根的修改也省去。

最后去掉 \(v\le Hb\) 的附加条件。取 \(v_\star=\min(v,Hb)\)，
\(Hc_G>20\)，上面的证明对 \(v_\star\) 一致。
[WARD (1)](WARD.md) 的整次分摊仍成立，因面权至多 \(e^{b^{-6/5}}\)，
饱和分子中多出的 \(e^{O(V b^{-6/5})}\) 只改固定常数，
且分母有同样的小球下端。对单面取 \(f=1-e^{v_\star-v}\)，
单面积分至多 \(e^{-Hb}\)，并集界与 BARRIER 第 3 节相同，得到结论。
