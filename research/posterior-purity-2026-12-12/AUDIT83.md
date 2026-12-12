# 第 83 轮独立核对和一个可复用的双带比较

对象是[固定提交的主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/README.md)、[物理粗化稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/THEOREM.md)与[十月框架](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean)。我逐段核查了 P4 的条件律、坏胞、自由区、交换和 CONE 的限序，未在这些步骤中发现足以否定结论的错误。结论仍以本节列明的分析输入为前提。没有编译全套 Lean，也没有独立重证十月构造或所有前置谱论。下文第 3 节另给原报告没有要求的定量推论。

## 1　锁定同一个原作用

[32 个源码散列](october.tsv)按 UTF-8 原文逐项与第 83 轮源码表比对，相符。关键是 [constructionRun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean) 选取一个对象，由 [Funded](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean) 的 stoves 拿到 [Poetry](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Therm/Request.lean)，同时由 [Run.makes](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean) 和 [Makes.wilson](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean) 拿到 [Selected](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean)。用后者单独替代前者会漏掉路径长度和分支参数随层的上界。

固定物理周期 $R$ 和历史内的细化指标 $N$，三种时长的空间、Haar、投影和裸耦合均用本方体的。只有原方体通过历史产生各层。长方体的热迹用同一个转移复乘，未在另一周期重选历史。这里 $a=1/d_N$。设 $F(v)=\log\operatorname{Tr}T^{v/a}$。$J_R(t)=F(t)+F(2R-t)-2F(R)$ 消去任意仿射项，$S_2(R)=2F(R)-F(2R)$ 只自动消去线性项。对径片核逐点开方须保留 Gauss 约束。用边缘平方根作左右向量，Jensen 给
$$
 S(R)=-2\log\|T^{R/(2a)}/\sqrt{Z_R}\|\le I(X:Y),\qquad S_2(R)\le2 I(X:Y).
$$
这里 $S(v)=F(v)-(v/a)\log\|T\|$。常数二不能直接删去，见 [P3 的二态例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/THEOREM.md)。

## 2　逐关核算 P4

记细带为 $A,B$，其粗保护带为 $C,D$，第一遍的远侧读数为 $Y=(B,D)$，第二遍在 $D$ 上复制、远端只读 $C$。以下 $b=\bar\beta+c_G\log d_j,\ x=b+\log(2R),\ M=\exp((\log\log b)^2)$。$B_0=\lceil\log^2 b\rceil$ 表覆盖球半径，与带 $B$ 分开。先固定 $K$，用 $\log(2R)\le b^K$，不要求小层立即满足。

### 真密度与有符号分解

* [INPUT P7–P9](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md) 和 [Block](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean) 给有标签的条件核，标签先按站点抽，再按边抽，最后加独立边噪声。上一步固定输入和标签，改变输出 $l$ 根边的代价至多 $2\kappa\beta_{j+1}l$。对同一正权积分，才得到 $\log\rho_j$ 的逐边费用。这一事实先于气体因子的下界，避免相互依赖。
* [GAS P10–P13](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/GAS.md) 的单边截断用 [PathActions](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean) 的长度指数吸收起点数、导数和两槽长度。正则项的可达锚点半径是 $3+(2B_0+1)m$，旗掩膜读取另留外层。逐边对数费用 $2b^3$ 够用。只对气体总和取对数。[Activities](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Activities.lean) 中强制标签支架两两不交、非空清单恰覆盖全部旗，不能对每项取对数。
* [FILL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/FILL.md) 与 [LIFT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/LIFT.md) 用完整立方体外皮。其同胚于 $S^3$，有限中心提升障碍在 $H^2$ 消失。非连通群先沿边消去分支群的平坦部分。此处无需消去整个周期格的中心通量。沿径向把边对数衰减到零，差分与交换子都是 $O(k^{-2})$，才使新面小于真正的阈值。
* 只留一个分支，其余全修。再修最后一支时至多改 $x^{16}$ 根边，$2b^3x^{16}\le x^{21}$，故余下分支有分母 $e^{-x^{21}}$。每个长支架至少耗 $m\ge x^{35}/(2B_0+1)$ 个覆盖球，只碰 $1+O((B_0+1)m/x^{60})$ 个分支。相对代价 $3x^{21}$ 乘该数可由 $s_0m/2$ 支付。留下的指数尾仍压过 $n_j^4\le e^{O(x)}$。若把所有未碰分支的下端也相乘计入分母，这一步会失效。

### 坏胞究竟按哪个概率收取

[CELLS P14–P18](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/CELLS.md) 只在最细原方体反射。站点读数沿 [History 的精确对称](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean) 回拉，读锥不交才可给定顶场相乘。取过去奇块长的积为 $u$，首次越过所需半径只多至多 $\log b$ 倍。$n_j/(2u)$ 是偶数，因为 $4\mid R$ 且 $u\mid d_j$。每张面最多被四角读取，P14 的 $1/4$ 与单点的 $1/16$ 相符。$\lambda_j b r_0^2\gtrsim M^{6/5}/\log b$ 可抵消剩余类、见证位置和噪声的多对数损失。

先按 $P_C(dc)$ 取真实粗带，再分别按 $P(d\omega\mid c)$ 取两份独立的细粗历史。联合权中条件分母是两份，每份都有 $p_C(c)$，外层只乘回一次。任一副本去条件后仍为原律。因此 $l$ 个指定胞在两份坏集的并中时，至少一份坏掉其中半数，代价上端 $2^{l+1}e^{-Ml/2}$。连通分支取 $Q=\lceil x^2\rceil$ 个胞，树往返编码的费用 $O(x+Q\log x)$ 相对于 $M Q$ 可忽略。得到的例外质量 $\rho\le e^{-2x^2}$ 只对真实粗带平均成立。

**反查。** 两种粗带上的二元联合表各为 $[u,v;v,u]$ 除以 $2(u+v)$，$(u,v)$ 取 $(200001,200000)$ 与 $(31,1)$，粗带概率正比于 $u+v$。总变差取两密度差的 $L^1$。真实平均为 $0.0000774936\ldots$，稀有带上为 $0.9375$。若取两条独立路径并筛成粗带相同，权重变为平方，读数只有 $0.00000250599\ldots$。[程序](check.mjs) 枚举每一对表的 16 种记录，核对交换后边缘和全部交比。此例单独检验复制顺序。

### 钉住粗带后还能作哪些变分

[PIN P19–P23](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/PIN.md) 的自由区是树规后非树边的直积坐标盒，联合密度仍有相互作用。真粗边与原规变的根一致。固定一次规变后再求导，在同一小盒用 $m$ 个点的全对平均给钉根 Hessian 下端 $2/m^2$。[Patch](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean) 的 frame 评分是全点对平均，连接器用的是另一套概率权，不能用最小卷滚权替代 $m^{-2}$。纯梯度在跨胞短路上的变分由预测器的规变协变性识别。胞内剩余由面和控制，再按局部盒叠加。这正是 P20 需要保留预测器一项的理由。

令 $P_b$ 为固定多对数，$r=M^{7/10}/\sqrt b,\ t_*=M/\sqrt b$。可能为负的行和上界
$$
 b P_b r+P_b\Lambda+C b^{-11/10}t_*^{-2}(B_0+1)^8+O(1)=o(b/P_b)
$$
能由直接面和预测器正项吸收。余弦有限截断在每面使梯度分量或法向导数为零，故 Neumann 分部不留下边界代价。权共轭误差 $b^3(\cosh(10\lceil x^5\rceil/x^{11})-1)=O(x^{-9})$。冻结孔两组的自由梯度支撑至少相距 $x^{60}/5$，混合项至多 $Cb^6 n_j^4\exp(-x^{49}/5)$。这里仅在冻结值的好坐标上插值，不能沿接触坏区的标签切换求导。

### 交换、边缘化和迭代

[SWAP P24–P25](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/SWAP.md) 中按两份的坏胞并集选分支，孔缓冲 $x^{40}\ll x^{60}$，分支直径 $O(x^{62})\ll x^{66}$。近孔和全部远孔只需一次混合差。**先把自由盒积掉，再交换外层近孔。** 孔组内的标签、还原原始边所需的树变量与冻结作用要一起处理。未钉粗边只由远组读取，分割事件由并集决定。在交换前后都用相同的 $p_C(c)^2$。单个副本的坏胞表不必保持。此时两份交换得到的好部分测度比在 $[e^{-\kappa},e^\kappa]$ 内，$\kappa=O(e^{-x^4})$。符号试验上界为 $2\rho+2(1-\rho)\tanh(\kappa/2)$，与 P24 一致。联合密度对数的粗界 $O(b n_j^4)$ 足以把例外质量换成条件 KL。第二次只须 $I(B:C\mid D)$。由链式法则
$$
 I(A:B)\le I(C:D)+I(A:B,D\mid C)+I(B:C\mid D).
$$
层与层之间系数为一。厚度 $\sum_{j>m}O(x_j^{66}/d_{j-1})$ 和信息误差均可求和。最小停止层 $d_m=R^{o(1)}$，另在 $N<m$ 时直接算最细原薄片。得到 P1 的 $S_2(R)\le C_\epsilon R^{3+\epsilon}$，没有把上端改成 $o(R^3)$。

## 3　衍生。双向事件界和两侧独立重生

沿用 P25 给出的好部分乘法比较。下面的概率引理不需要群结构。写 $p=P_{C,A,Y}$，$q=P_C P_{A|C}P_{Y|C}$。交换后投到第一份恰得 $q$，原来投影得 $p$。好部分的乘法界保留，坏部分各至多 $\rho$。故
$$
 \int(p-e^\kappa q)_+\le\rho,\qquad \int(q-e^\kappa p)_+\le\rho.                \tag{A1}
$$
这是对读数测度的陈述，已把 $C$ 连同结果一起读出。若 $|\log(p/q)|\le L$，则
$$
 D(p\Vert q)+D(q\Vert p)\le 2\kappa\tanh(\kappa/2)+2(L+1)\rho .               \tag{A2}
$$
证明只需在 $u=p/q\ge1$ 取 $f(u)=(u-1)\log u$。$f(u)/(1+u)$ 随 $u$ 递增，到 $e^\kappa$ 为 $\kappa\tanh(\kappa/2)$。其后 $f'(u)\le L+1$。于是 $q f(u)$ 至多是 $(p+q)\kappa\tanh(\kappa/2)+(L+1)(p-e^\kappa q)_+$。在 $u<1$ 交换两律后相加。这样只有例外部分按全场对数上端支付，常规部分至多 $\kappa^2$。

在第一遍中 $Y=(B,D)$，故 (A1) 可把 $P_{A,B,C,D}$ 换为 $P_{A|C}P_{B,C,D}$。第二遍将后者换为
$$
                 P_{C,D}\,P_{A|C}\,P_{B|D}.                                      \tag{A3}
$$
两次使用时，两侧的粗边缘都是原律。比较在接同一 Markov 核和边缘化后仍有效。若若干步的参数为 $(\kappa_i,\rho_i)$，最终任一事件 $E$ 都有
$$
 p(E)\le e^{\sum_i\kappa_i}\left(q_{\rm sim}(E)+\sum_i\rho_i\right),
 \qquad q_{\rm sim}(E)\le e^{\sum_i\kappa_i}\left(p(E)+\sum_i\rho_i\right).
$$
这里 $q_{\rm sim}$ 按最粗保留的两带真联合律开始，往细处逐层分开抽两臂。每层用该层原律下的边缘条件核，不把它声称为给定整段粗历史的真实逆核。结论对固定有限层严格成立。对有界非负函数可用水平集积分。对比第 83 轮主稿，这增加了对罕见事件的双向控制，但只有当待测概率超过总加性误差时才有相对意义。它不会自动控制 [同圆二阶费用](ORIGINAL.md) 中的任意细分稀有箱。

## 4　从 P1 到各支撑相

[第 62 轮 WINDOW](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/arc-pressure62/WINDOW.md) 在带内用同号差商。正、反跃迁均贡献非负，在 $[e_0,g_1]\subset(0,g)$ 内取共同正下端，再用[第 61 轮反射矩](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/MIRROR.md)。在需要反证的格上若 $J_R(t)\le R^3$，则同格斜项
$$
 \Gamma\le S_2(R/2)\le 2S(t)\le 2J_R(t)+4S_2(R)=O(R^{7/2})
$$
取 P1 的 $\epsilon=1/2$ 即可。因此 $\log(1+\Gamma)=o(R/\log R)$，满足几何条件。若 $J_R(t)>R^3$，结论直接成立。在 $1\le t\le K\log R$ 的多簇结果中，以 $g-g_1>0$ 吸收 $(1+t)^3$。$K>3/(g-g_1)$ 后单个见证足以抵消 $R^3$，$0<t<1$ 用单调性。由此得到 [CONE (7)–(9)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)。常数允许依赖相和见证，只在得到共同指数时才消掉。对给定相内低窗成立的下端是对原提取的每个充分大盒及每盒所有充分细格。反向只须在无界盒子列、逐盒任意深处有相反上端，不把各盒的细化阈值取成同一个数。

**还差哪一步。** 同盒 $t_R\sim C\log R$，需要 $J_R(t_R)\le R^{\delta+o(1)}$ 且 $\delta<3$。在 $R$ 时刻只知所有固定阶，仍可取一个零能和 $\lfloor\exp(m-(\log m)^3)\rfloor$ 条 $RE=m$ 的级，令 $m\to\infty$。所有固定阶矩都受控，$t<R$ 的热迹仍可无界。见 [TAIL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/TAIL.md)。这个例子只检验从长圆外推短圆的逻辑。第 83 轮与本次审阅均未证明实际四维 Wilson 的物理短圆上端。

[入口](README.md) · [同圆的两种间距](ORIGINAL.md) · [复算](check.mjs)
