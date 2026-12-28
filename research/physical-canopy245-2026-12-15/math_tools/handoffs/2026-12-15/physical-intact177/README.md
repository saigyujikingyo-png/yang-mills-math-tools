# 第 177 轮 EX　原厚管的短回路、跨轴重抽和分离数

2026-12-17，XI1–107。基本表示四维 \(SU(2)\) 普通 Wilson 律，保留每条正边、每面一次、原闭合和 Gauss 迹。读数可以随格变。下列前三项先在有限格证明，取 \(\beta=O(\log L)\) 才读表中的渐近量。普通 S1 无界支只在接回号表时使用。

| 原报告 | 新上端 | 保留的限制 |
|---|---|---|
| 一根绕整轴的直管，横截面为边长至多 \(r=o((\log L)^{1/6})\) 个顶点的三维格盒。可读**整管全部原边**，含任意多短横回路 | 对不碰活动段的管外点规不变资料，联合律到只翻管内绕行中心位的 TV 至多 \(\exp(-L^{1-o(1)})\)。任意中心奇读数的物理半周相关除以方差至多 \(L^{-1+o(1)}\) | 中性资料仍可能有信息。允许一、二个横向宽度为一。仅一横向加宽时可取 \(r=o((\log L)^{1/4})\) |
| 同管内逐段构造规协变的 \(SU(2)\) 输运，再按原序相乘，可按格和段改变构造 | 乘积在给段外资料和段内不变资料后，以平均 TV \(\le\exp(-L^{1-o(1)})\) 接近独立 Haar。只读该乘积的所有非线性测试都失去分辨力 | 端层横边另给，段内协变须对规定的端点规变成立。合读不变资料时，失去的是乘积的新增信息 |
| 若干根有互不干扰长段的管，允许有公共结点和在别处任意加粗 | 各条管可**分别**消去中心位。全图报告在给外部规不变资料后的分辨力可由固定短圈表复现至小误差 | 被消去的切口须生成图上剩余的平坦符号。短圈表本身可以很长 |
| 同史普通号及 [XD104–114](../physical-diagonal176/DLR.md) 的两种原场重抽 | 单管或满足本文切口条件的管网看不见中心轨道内位置。全号及单个中心商号的插入损失分别至少为 \(7m/X-o(1)\)、\(3m/X-o(1)\)。纯分段乘积的两种损失均为 \(1-o(1)\) | \(m\) 是一个非零横向电角色的原热窗重数。未证明 \(m/X\) 有正下端 |

[XD159–187](../physical-diagonal176/LINES.md) 及 [N20–23](../physical-noether168/LOOPS.md) 靠图内私有长链。这里允许每根长边都在所报四步圈上。核心是保积 Haar 的三角换元。它把一次翻号分散到许多层，整管内的面权精确保持，代价只来自侧边及两端。再用真实反射和多个时隔排除靠极罕见管内读数放大归一相关的办法。没有建立固定物理宽度的管上界，也没有控制全体中性读数，更没有从单面正性推出辅助混合速度或物理正隙。

**跨轴检验在第 7–9、11–13 节，适用的管更厚。** 在真物理圆闭合内保留两端同号限制，XI50、75 将 \(q\) 列付的迹范数从逐列相乘的 \((CX)^q\) 压至常数，斜向半移仍在原核内。XI79–83 按两轴原重抽的实际重叠计价。XI86 只数彼此分开的号，入选者可以任意靠近其他未选者。XI96、101、104–107 最后去掉识号步骤，三带和四带交均可只用一次 O1 的平面外交叉距离。

例如普通量 \(c=O(X^{-\alpha})\)、\(\ell=\log X\)，保留 XI34、XD7、11–13 和 [CT31、55](../physical-contact176/README.md) 的同史前提，取三条带的交，绕第四轴，\((w+4)/L=o(\ell^{-5/3})\)。只读**单根原管**。两次冻结后的输出管律按 \(h\asymp\ell^{-1/3}\) 检查近邻，具体用 XI94 的折线；两条横轴各付一次全中心重抽距离 \(\bar D\)。若辅助首达时长 \(m_A=O(XL^2\ell)\)，则近邻概率乘 \(X\) 至少为 \(1+2(1/4-\sum\bar D)_+-o(1)\)。在四带交可把 \(h\) 改至 \(\ell^{-1/2}\)，宽度允许为足够小常数倍的 \(L\ell^{-4/3}\)。未证明真史上的近邻概率和重抽距离落在哪一侧。几何较细、用 XI18 时，XI37、41 还给出短圈表和中心轨道内的精确费用。

## 1　有限格与指定的开段

在四边 \(L\)、\(8\mid L\) 的普通周期格上令
\[
 \rho(dU)=Z^{-1}e^{-\sum_p Z_p}dU,\qquad
 Z_p=\beta(1-\Re P_p)=\tfrac{\beta}2|1-P_p|^2,\qquad
 \Re P=\tfrac12\operatorname{tr} P .
 \tag{XI1}
\]
负边取逆，单位四元数的弦距左右不变。\(dU\) 为各正边的积概率 Haar。用 [FI93](../physical-field129/README.md) 或 [U72](../physical-uniform147/README.md) 普通圆上的多面矩
\[
 E_\rho e^{\sum_p u_p Z_p}\le e^{C_{\rm H}\sum_p u_p},
        \qquad 0\le u_p\le 1/6 .
 \tag{XI2}
\]
例如沿某普通轴把同时降系数的电面单边卷积与原卷积作正算子序比较，在每个表示上用归一 Bessel 系数的单调性。乘上片权并作 Gauss 投影后每步最多付各边 Haar 质量之比。各步用相同整圈指数作 Schatten Hölder，按三根轴分组再用普通 Hölder。所用比值为 \(c((1-u)\beta)/c(\beta)\)，\(c(v)=\int e^{-v(1-\Re g)}dg\)。球角元 \(2\sin^2 t\,dt/\pi\) 给 \(\sup_{v>0}(-v c'(v)/c(v))<\infty\)。这里只在原平衡律用 XI2，后面给定边的地方均另作比较。

沿一根普通轴 \(x\) 取直管 \(\Gamma=(\mathbb Z/L)\times B\)，读两端都在内的全部正边。\(B=\prod_{a=1}^3[0,r_a-1]\) 可平移，设
\[
 1\le r_a\le r=\max_a r_a<L/8,\quad V=|B|,\quad
 A=\#\{z\in B:\text{有横向最近邻不在 } B\},\quad
 V\le r A,\quad A\le 6 r^2 .
 \tag{XI3}
\]
这里 \(A\) 在 §§1–5 只记截面边界点数，后文原号另写 \(A_d\)。选 \(N\) 个纵长 \(s\) 的闭顶点区间，\(r\le s<L/4\)，按原周向相邻两区间至少隔一格步，即末点和下一首点不同。每段各取局部坐标 \(0,\ldots,s\)。记 \(D_i\) 为该段的全部纵边和第 \(1,\ldots,s-1\) 层的全部横边。给定其余全部正边 \(W\)，各 \(D_i\) **严格条件独立**。一个面沿纵坐标至多跨一步，不能同时碰两段的活动边。每段原条件权为
\[
 \exp\Big(-\sum_{p\subset D_i} Z_p-
                  \sum_{p\in\mathcal P_i} Z_p\Big),\qquad
 \mathcal P_i=\{p:0<\#(p\cap D_i)<4\},\qquad
 \#\mathcal P_i\le108s A .
 \tag{XI4}
\]
确实穿侧面的活动边有一个端点在横向边界，按每点至多八边、每边六面计至多 \(48(s+1)A\) 张。未穿侧面的例外面只在两个端层，各至多按 \(6V\) 张计。没有给内部面重复计权。可在别处有额外读数，甚至把 \(W\) 全给出，只要后文指明的群作用和可测性仍成立。

## 2　端点可任转，作用只在边界上改变

省略段标。以 \(z=0\) 为横向根，\(T_{j,z}\) 为本层根沿三个坐标依次正走到 \(z\) 的树路积，首末两层也用，后两者由 \(W\) 给定。令 \(A_j\) 为第零层根到第 \(j\) 层根的纵向直路积，\(A_0=1\)。这里下标 \(j\) 表纵位置。记
\[
  R_{j,z}=A_j T_{j,z},\quad
  \hat U_{e}=R_v U_e R_{v'}^{-1}\quad(e=(v,v')),\qquad
  g_{j,z}=R_{j,z}^{-1} h^{j/s} R_{j,z},\quad h\in SU(2).
 \tag{XI5}
\]
取一条到 \(h\) 的最短大圆弧，\(h=-1\) 时事先选固定单位虚轴。变换 \(F_h\) 只在 \(D_i\) 上置 \(U_e\mapsto g_v U_e g_{v'}^{-1}\)。它保持给 \(W\) 后 \(D_i\) 上的**积 Haar 底测度**。验证时先看横树边全不动。第 \(j\) 根纵向基边的变化为
\[
       U_{j,0}\mapsto A_j^{-1}h^{-1/s}A_j U_{j,0},
       \qquad A'_j=h^{-j/s}A_j .
 \tag{XI6}
\]
每次左因子只用以前的基边。给原树边和原基边，其余每边各做固定的左右乘。按此顺序可逆，逐项 Haar 不变。随场选择规变通常没有这个结论。这里的 \(g\) 只是换元用的参照，不引入新的动力学坐标。

对任一活动边，\(\hat U_e\) 的闭路可在段内用至多 \(3r\) 张面填平，记带重数的名单为 \(\mathcal T_e\)。横边在本层把最后一步换到有序树路中的正确位置，只越过其后面的坐标步。纵边则顺次越过横路各步回到根的纵边。剩余反向边相消。每次换步只差一张基本面的有序边积或其逆的共轭，故
\[
 \beta |1-\hat U_e|^2\le 2|\mathcal T_e|\sum_{p\in\mathcal T_e} Z_p ,
 \qquad
 |U'_e-U_e|^2\le 8|1-\hat U_e|^2+2\pi^2/s^2 .
 \tag{XI7}
\]
后式在原 \(R\) 坐标中以 \(1\) 代 \(\hat U_e\) 两次，中间只余一步弧差。特别，非交换的共轭差没有设成零。

内部每一张面只被共轭。对 \(p\in\mathcal P_i\)，用四边乘积的弦距三角得
\[
   Z'_p\le 2Z_p+4\beta\sum_{e\in p\cap D_i}|U'_e-U_e|^2 .
 \tag{XI8}
\]
置 \(C_2=2^{20},\ H=C_2 s A r^2\)。从 XI7–8 逐项收集确定的非负权
\[
 \begin{split}
 a_{ip}&=2\mathbf1_{p\in\mathcal P_i}
   +64\sum_{q\in\mathcal P_i}\sum_{e\in q\cap D_i}
            |\mathcal T_e|\,\mathrm{mult}_p(\mathcal T_e),
 \qquad \sum_p a_{ip}\le H, \\
 R_i^*&=H^{-1}\sum_p a_{ip}Z_p,\quad
 B_i=C_2\beta A/s+H R_i^*,\qquad
 \boxed{\quad \Delta_i(h):=\sum_p(Z'_p-Z_p)\le B_i .\quad}
 \end{split}
 \tag{XI9}
\]
确实 \(108[2+4\cdot64\cdot9]<C_2\)、\(108\cdot4\cdot8\pi^2<C_2\)。另有 \(|\Delta_i(h)|\le 2\beta\#\mathcal P_i\)。权所用的面全在纵向闭区间内，几何上不同区间的名单不交。\(B_i\) 只读 \(W,D_i\)。给 \(W\) 不需要任何低温或小曲率条件。

## 3　一次原条件积分同时处理连续乘积和整管奇读数

以下两行分别用不同的资料。每个 \(C_i\) 都可依赖 \(W,D_i\)，并须在本行的全部换元下保持不变。给 \(\mathcal W=(W,C_1,\ldots,C_N)\) 后，各活动段仍条件独立。

1. 连续行取 \(G=SU(2)\) 和任意段输运 \(V_i\in G\)。在活动边上对全部顶点施规变，要求 \(V_i\mapsto g_{0,0}V_i g_{s,0}^{-1}\)，外部 \(W\) 固定。只须对 XI5 那一族满足这个关系。例子是任意多条段内路径从首根到末根，按内部圈迹的任意实函数加权，把四元数和除以其模。和为零时用纵基路。权可随格改换，段长内横纵短圈可密排。此时可把全部段内规不变资料并入 \(C_i\)。由 XI5，
\[
           V_i(F_h U)= V_i(U) A_s^{-1} h^{-1} A_s .
 \tag{XI10}
\]
   每个固定 \(U\) 上，\(h\) 按 Haar 平均后右端恰是 Haar。
2. 二元行取 \(G=\{1,-1\}\)，用 \(F_1,F_{-1}\)。此时 \(g_{0,z}=1,g_{s,z}=\pm1\) 同时作用于所有末层点。取 \(V_i=\operatorname{sgn}\Re A_s\)，零点在有限格正密度下是零测集。允许把整个 \(D_i\) 在内部顶点规变及末层共同中心号下的轨道给 \(C_i\)。在每个固定 \(U\) 上，\(V_i(F_h U)=hV_i(U)\)。这里的轨道是紧群轨道，可用可数个连续不变量分开。所用 \(F_h\) 只须按点留在轨道中，无需组成群作用。

记 \(\pi\) 为对应概率 Haar。对非负有界 \(f\)，按 XI6 在真条件积分里换元并平均 \(h\)，得到
\[
 \begin{aligned}
 E[f(V_i)\mid\mathcal W]
  &=E\bigg[\int_G f(V_i(F_h U))e^{-\Delta_i(h)}d\pi(h)
                         \,\bigg|\mathcal W\bigg],\\
 \eta_i\pi &\le \mathcal L(V_i\mid\mathcal W)
      \le e^{2\beta\#\mathcal P_i}\pi,\qquad
                \eta_i=E[e^{-B_i}\mid\mathcal W].
 \end{aligned}
 \tag{XI11}
\]
第一行可先乘任意有界 \(\mathcal W\) 测试再积分。此写法容许给定值是零概率的连续资料，结论按边缘几乎处处理解。

取全部 \(V_i\) 依序相乘，段间和两端可以插入任意由 \(\mathcal W\) 确定的群元，也可反行，但每个 \(V_i\) 恰用一次。记乘积为 \(Y\)。每个因子以 \(\eta_i\) 分出 Haar，乘积中只要一次命中就是 Haar。由条件独立，
\[
 \boxed{\quad \mathcal L(Y\mid\mathcal W)
   \ge(1-d)\pi,\qquad
 d=\prod_i(1-\eta_i)
   =E\bigg[\prod_i(1-e^{-B_i})\bigg|\mathcal W\bigg].\quad}
 \tag{XI12}
\]
设 \(K=C_{\rm H}+12\)。置
\[
 \mathcal B=\{\sum_i R_i^*>K N\},\quad
 D=C_2\beta A/s+KH,\quad
 \delta_N=e^{-N e^{-D}},\qquad \epsilon_N=\delta_N+e^{-2N}.
 \tag{XI13}
\]
由 XI2 对 \(u_p=\sum_i a_{ip}/(6H)\) 使用，\(\rho(\mathcal B)\le e^{-2N}\)。对任何面名单互不重叠的 \(k\) 份同形试验，同一个计算给
\[
 \rho\bigg(\bigcap_{j\in J}\mathcal B_j\bigg)
                   \le e^{-2N|J|},\qquad J\subseteq\{1,\ldots,k\}.
 \tag{XI14}
\]
不是把不同位置的原面当成独立。好事件上，\(\sum_i e^{-B_i}\ge N e^{-D}\) 由 Jensen。故
\[
 \begin{gathered}
 \prod_i(1-e^{-B_i})\le\delta_N+\mathbf1_\mathcal B,
 \qquad E d\le\epsilon_N,\\
 \boxed{\quad
 \mathrm{TV}\big(\mathcal L(\mathcal W,Y),
                \mathcal L(\mathcal W)\otimes\pi\big)
                  \le\epsilon_N .\quad}
 \end{gathered}
 \tag{XI15}
\]
若 \(N\ge2\)，保留第一个因子的 XI11 密度上端，另 \(N-1\) 段用 XI12。与任何概率的左右卷积不增加密度上端。因而
\[
 E\left\|\frac{d\mathcal L(Y\mid\mathcal W)}{d\pi}-1\right\|_\infty^2
       \le e^{4\beta\#\mathcal P_1}\epsilon_{N-1}
       =:\rho_*^2 .
 \tag{XI16}
\]
这里 \(\epsilon_{N-1}\) 以相同 \(D\) 计算。只给事件 \(E\in\sigma(\mathcal W)\)，\(\rho(E)>0\)，则该密度偏差的无条件于其余资料的上端为 \(\rho_*/\sqrt{\rho(E)}\)。对仅依 \(Y\) 的实读数 \(f\) 和任意外部平方可积 \(Z\)，若 \(\rho_*<1\)，则
\[
       |\operatorname{Cov}(f(Y),Z)|\le
       \frac{\rho_*}{\sqrt{1-\rho_*}}\,
             \sqrt{\operatorname{Var}f(Y)\operatorname{Var}Z}.
 \tag{XI17}
\]
减 Haar 均值后，条件均值二范数至多 \(\rho_*\) 乘 Haar 二范数。无条件边缘密度至少 \(1-\rho_*\)，对常数取下确界即得。这里 \(Z\) 只须对 \(\mathcal W\) 可测。

取一条有 \(L^\nu\) 格以上可用直段的厚管，\(\nu>0\) 固定，选
\[
 s=\max(r,\lceil\sqrt{\beta}/r\rceil),\qquad
 D\le C A r(\sqrt{\beta}+r^2),\qquad
 \boxed{\quad A r(\sqrt{\beta}+r^2)=o(\log L)
 \quad\Longrightarrow\quad
   \epsilon_N+\rho_*\le\exp(-L^{\nu-o(1)}).\quad}
 \tag{XI18}
\]
这里 \(\beta=O(\log L)\)，按 \(s+1\) 的节距尽量多取段，\(N\ge L^{\nu-o(1)}\)。XI16 中的附加指数至多为 \(\log L\) 的固定次幂。更宽的有限格也可直接代 XI13、16，渐近式的 \(o(\log L)\) 可放宽到 \(D\le(\nu-\kappa)\log L\)，此时指数相应改成 \(L^{\kappa-o(1)}\)。上表取 \(\nu=1\)。凡有固定正比例可用直段均同阶。

## 4　哪些支架可以只留局部回路

令 \(\Lambda\) 是所报的原边图。在一段指定的直路中，从首端到末端读到的是 XI3 的整根管，开段内各层的管顶点没有伸向所报图其余部分的支边。其他处的图可以任意加厚、分叉、闭合。称把这一段某层全体管内纵边乘 \(-1\) 为切口 \(z\)。在该段不同位置切，差在两处之间所有管顶点各作一次中心规变。可以在段中间取 XI4 的 \(N\) 个区间。令 \(J\) 为任一全格点规不变的附加资料，**不读这些 \(D_i\)**。其余原边只要满足此条件均可使用。则
\[
 \boxed{\quad
 \mathrm{TV}\big(\mathcal L(J,U_\Lambda),
                 \mathcal L(J,zU_\Lambda)\big)\le\epsilon_N .
 \quad} \tag{XI19}
\]
这里 \(J\) 在两份律中取同一值，未将只在所报图上翻号说成原作用的对称。

对 \([0,1]\) 值联合测试先作图上全部顶点规平均。它可以从全格规变得到，因为 \(J\) 保持，且 \(z\) 与点规交换。记平均后为 \(f\)，取差 \(f-f\circ z\)，绝对值至多一。每个 \(D_i\) 中的内部顶点规变都保持此差，在其末层各点同时施中心负号则将此差反号，理由是作用在 \(D_i\) 上的这次翻号恰是本段最后一格的切口。因此
\[
            (f-f\circ z)\prod_i V_i
          \quad\text{对 XI11 二元行的 }\mathcal W\text{ 可测}.
 \tag{XI20}
\]
按 XI12，给 \(\mathcal W\) 后剩余符号乘积的条件均值绝对值至多 \(d\)，再用 XI15。此证保留所报**全部原边**。它没有对给定不动的其余原边直接作全图规平均。

有 \(b\) 个这样的切口 \(z_a\) 时，记 \(\mathcal Z_\Lambda=\langle z_a\rangle\)，\(\varepsilon=\sum_a\epsilon_{N_a}\)。对各切口可选择不同区间，只要 \(J\) 各次均可用。每个固定乘积的 TV 至多 \(\varepsilon\)，由保距离的推前和三角不等式，因而
\[
  \mathrm{TV}\big(\mathcal L(J,U_\Lambda),
                      \mathcal L(J,\zeta U_\Lambda)\big)
           \le\varepsilon,\qquad
             \zeta\text{ 独立均匀取自 }\mathcal Z_\Lambda .
 \tag{XI21}
\]
即使切口不独立生成，均匀的二元幂次也给均匀推前。这里可有多项式个切口，若各自有共同固定 \(\nu>0\) 的 XI18 预算，误差仍小。对于一根整轴直管，一次切口就表示全格沿该轴的中心在管上的限制，横向三个中心均可移到管外。

### 4.1　把剩余资料明确写成固定长度圈

下述条件只涉及所报图。沿 [P45–47](../physical-wall120/README.md) 的局部标架思路，另给一个容许窄条边界顶点的版本。选图内一组基本面 \(\mathcal F\)。要求每个顶点 \(v\) 有三条以此点为根的短闭路 \(L_{v,a}\)，长度至多 \(l\)，它们都是某张 \(\mathcal F\) 面以短路搬回的圈，并且三个虚部几乎处处张成三维。还要求在 \(\mathcal F\) 各面符号乘积为一的全部边符号，模点规后，由上述切口生成。每个切口在 \(\mathcal F\) 上平坦。给出下列圈的实部半迹表 \(T_\Lambda\)，所有次序预先固定，
\[
 \begin{array}{ll}
   p\in\mathcal F,& L_{v,a},\quad L_{v,a}L_{v,b},\quad
                               L_{v,1}L_{v,2}L_{v,3},\\
   e=(v,v')\in\Lambda,&
         L_{v,a}\,e\,L_{v',b}\,e^{-1}\qquad(1\le a,b\le3).
 \end{array} \tag{XI22}
\]
只给这些标量就能在原律的全测集上确定 \(\Lambda\) 的全部边到点规和 \(\mathcal Z_\Lambda\)。确实，对 \(u=a+\mathbf x,\ v=b+\mathbf y,\ w=c+\mathbf z\)，
\[
 \Re(uv)=ab-\mathbf x\cdot\mathbf y,\qquad
 \Re(uvw)=abc-a\mathbf y\cdot\mathbf z-b\mathbf x\cdot\mathbf z
                -c\mathbf x\cdot\mathbf y-(\mathbf x\times\mathbf y)\cdot\mathbf z .
 \tag{XI23}
\]
两张场的同点三向量因而有同 Gram 和同定向，可用 \(SU(2)\) 共轭对齐。跨边九项给齐两个标架之间的 \(\operatorname{Ad}U_e\)，每边只余独立中心号。各面半迹非零几乎处处，故同表下边符号在 \(\mathcal F\) 上平坦，按假设即可。可在紧群轨道上作 Haar 平均来重建数据。这一核是可测的，例如由三向量的有向正交化、逐边二选一提升、按固定次序解有限符号方程选代表，再平均点规和切口。没有要求求逆对噪声稳定。

对直管只要横截面有一条横边，即可在各点沿任一可走的横向，在纵向位置 \(0,1,2\) 取三张相邻面，沿纵路搬回，\(l=8\) 足够。它们各有相异私有的对侧纵边，给其他边后由积 Haar 可依次得到三个任意群元。故张成条件几乎处处成立，正的 Wilson 密度保持此性质。将横向三个坐标依次缩回零点，路径变换只需图内基本面和折返，平坦边符号的剩余量恰为绕纵轴一位。于是取全部基本面时
\[
                 \max_{C\in T_\Lambda}|C|\le24
                 \qquad\text{对含横边的整根直管}.
 \tag{XI24}
\]
这包括只有两排纵边、每格有一张方形短回路的带。一个完全无横边的裸圈仍可直接用 XD159–169。

还有一类同时绕三根空间轴的例子。在固定窄时间带内，以一个四维小方块为公共结点，沿三根空间轴分别放相同截面的整轴直管，交集恰为公共方块。也可使时间厚度为一而保留三维空间方块。图取三份管的边并，\(\mathcal F\) 取三份管的面并。每点可在含它的一根管里选标架。把三个绕向逐一扣掉后，每管的符号都能单独解作点规，三份在公共方块上只差常号，可选成相同，因而确实合成一份点规。各管离开公共块的长段满足 XI19。这样单张图允许全部七个非平凡横向电角色，管与管之间的任意联合函数也在 XI21 内。

由 XI21–23，令 \(K\) 为给 \(T_\Lambda\) 后从其纤维按点规及切口独立均匀补回的核，则
\[
    \mathrm{TV}\big(\mathcal L(J,U_\Lambda),
                   \mathcal L(J,T_\Lambda) K\big)\le\varepsilon .
 \tag{XI25}
\]
特别任意猜测、有限名单及其他收益在 \([0,1]\) 内的决策，其最佳期望之差在 \([0,\varepsilon]\)。这只缩短每一个圈。短圈的数目可随管体积增长，并未把所有这些读数替换为彼此独立的单面律。

## 5　归一相关不受稀有读数放大

这里不使用普通 S1 或任何硬号。取普通时间 \(t\) 与直管纵轴 \(x\) 不同。报告及其全部活动段在时间带 \([0,b]\) 内，\(0\le b\le L/32\)，XI9 的面可向两端各多一格。令实读数 \(f\) 对本带内某个边集 \(\Lambda\) 可测且平方可积。考虑两类函数。

* 整图上的点规不变函数，对一处 XI19 切口为奇。由 XI20 的同一论证，\(f\) 是 \(\mathcal W\) 的函数乘上符号积。
* XI12 连续乘积的函数，形如 \(f=\varphi(\mathcal W,Y)\)，要求对几乎每个所用 \(\mathcal W\) 有 \(\int\varphi(\mathcal W,y)d\pi(y)=0\)。它只使用带内给定的资料，亦可依赖全部段内规不变资料。用于反射时取点规不变函数。

两类都满足
\[
    |E(f\mid\mathcal W)|^2\le d\,E(f^2\mid\mathcal W),\qquad
    |E f|^2\le \epsilon_N E f^2 .
 \tag{XI26}
\]
由 XI12 写成 \((1-d)\pi+d Q\)，均值仅由第二项给出，Cauchy 即得。对平方可积读数可直接用条件积分。每个固定格的 XI11 也给严格正的统一下端。只用 XI15 的 TV 并不能对任意平方可积 \(f\) 得到以下结论。

### 5.1　同时对两端消去活动段

取 \(f_1=f\)，\(f_2\) 为相隔至少四格的另一带内同类读数，允许物理时间反射。令 \(M_i=E f_i^2>0\)，各用同一个 \(N,D\)。给两端活动段的共同外部和各自不变资料后，两端严格独立，各端都可用 XI26。因两端不共享任何活动段或相邻面，条件化可先只给公共外部再分别给每段记录。两端的记录、段输运及所有插入因子均限本带，不能依赖另一端活动段。以 \(d_i\) 表 XI12 相应条件量。于是
\[
 \begin{split}
 |E f_1 f_2|^2
    &\le E(f_1^2 d_2)\ E(f_2^2 d_1)\\
    &\le \big(\delta_N M_1+E f_1^2\mathbf1_{\mathcal B_2}\big)
         \big(\delta_N M_2+E f_2^2\mathbf1_{\mathcal B_1}\big).
 \end{split} \tag{XI27}
\]
第一行将 \(\sqrt{E(f_i^2\mid\cdot)}\) 与另一端的 \(\sqrt{d_{3-i}}\) 配在一起再作 Cauchy。第二行用塔式期望和 XI12–15。不能把极小的无条件坏事件概率直接放到括号里。

现把一端按 \(f^2/M\) 倾斜，记为 \(\nu\)。令 \(p_\partial\) 为同时碰到 \(\Lambda\) 及其外边的面数。只看 \(\Lambda\) 外部，
\[
                  \frac{d\nu_{\rm out}}{d\rho_{\rm out}}
                        \le e^{4\beta p_\partial}.
 \tag{XI28}
\]
给定外部，内部条件密度与只用全内面所得的固定概率密度之比在 \(e^{\pm2\beta p_\partial}\) 内。以同一个 \(f^2\) 积分，上下界相除即得。该步不需要 \(f\) 有任何一致的四阶矩，也没有修改给定值的外边。

对在此端之外、面名单两两不交的 \(k\) 个目标试验，令 \(n=\sum_{j=1}^k\mathbf1_{\mathcal B_j}\)。XI14 的子集展开给
\[
 E_\rho e^{N n}
  \le \big(1+(e^N-1)e^{-2N}\big)^k\le e^{k e^{-N}},\qquad
 \boxed{\quad
 \frac1{kM}\sum_j E_\rho[f^2\mathbf1_{\mathcal B_j}]
        \le \frac{4\beta p_\partial}{k N}+\frac{e^{-N}}{N}.
 \quad} \tag{XI29}
\]
最后在 \(\nu\) 下用 Jensen 及 XI28。每个目标的全部面都须只用倾斜端的外边。这里可对相邻多份报告的并集按实际过界面数付费。

### 5.2　用正传递把半周读数移到多个真实时隔

先令 \(f\) 有界。以普通物理整步正传递 \(T\)，把本带所有边和时间键都按原权积分，在带核 \(T^b\) 中插入 \(f\)，记结果为 \(Q\)，反射带插入为 \(Q^*\)。两端的磁面按半权切分。若 \(b=0\)，\(Q\) 是单片乘法。传播时只保留完整 Gauss 空间，全部核使用同一体积标量。令 \(R=L-2b\)，对 \(0<j<R\)，
\[
   C(j)=\frac{\operatorname{Tr}(Q T^j Q^* T^{R-j})}
                    {\operatorname{Tr}T^L}
       =\frac{\sum_{a,c}|Q_{ac}|^2\lambda_c^j\lambda_a^{R-j}}
                    {\operatorname{Tr}T^L}\ge0 .
 \tag{XI30}
\]
\(\lambda\) 为 \(T\) 的根，式中用正整步，故无需在零根上取负次幂。该式对应第一带和起点在 \(b+j\) 的反射第二带。设 \(\tau\) 为半周时间平移再接任意空间平移，相应空间酉 \(V\) 与 \(T\) 对易。则
\[
    |E[f(f\circ\tau)]|
       =\frac{|\operatorname{Tr}(Q T^{R/2}V Q V^* T^{R/2})|}
                   {\operatorname{Tr}T^L}
       \le C(R/2)\le \tfrac12[C(j)+C(R-j)] .
 \tag{XI31}
\]
前一上端用两份 \(T^{R/4} Q T^{R/4}\) 的 HS 范数，分数次幂只在二次型证明中使用。后一上端逐对根以算术几何平均得到。原积分从未删除整圈的周期闭合，也未将带核本身假设为自伴。

取 \(j\in[L/4,L/3]\) 的整数，每隔 \(b+4\) 取一个，共 \(k\ge c L/(b+4)\) 个，大格上均有足够余量。在 \(C(j)\) 各项，第一带不动时，第二带所有 XI9 面名单互不交。在各项将原场反平移使第二带固定时，第一带的名单也互不交。\(C(R-j)\) 一列另做同一计算。由 XI27 后对 \(j\) 作一次 Cauchy、两端各用 XI29，
\[
 \boxed{\quad
   \sup_\tau\frac{|E[f(f\circ\tau)]|}{E f^2}
       \le \delta_N+\frac{4\beta p_\partial}{k N}+\frac{e^{-N}}N .
 \quad} \tag{XI32}
\]
只要 \(\epsilon_N<1\)，将右端加 \(\epsilon_N\) 后除以 \(1-\epsilon_N\) 即给协方差与方差之比。奇读数的无条件均值在翻号由全格中心实现时精确为零。对任一平方可积读数，先仅在 XI30–31 对截断读数使用传递，以原场两端 Cauchy 在有限个时隔取极限。XI26–29 直接用于原读数，截断无需保留条件零均值。对中心奇的任意原边读数，可先对两张互不共点的图分别作点规平均，交乘期望不变，单端二范数只会减小，奇性保留；全格中心给原均值零。此处需要的是对取定截面的奇性。

在一根轴向厚管上 \(p_\partial\le 6\#\Lambda\le24 L V\)，\(b\le r\)，\(N\gtrsim L/(s+1)\)。故 XI18 下
\[
 \sup_{\substack{f\ {\rm 中心奇}\\ E f^2>0}}\
 \sup_\tau\frac{|E[f(f\circ\tau)]|}{E f^2}
 \le \delta_N+C\frac{\beta V(r+4)(s+1)}L+\frac{e^{-N}}N
            \le L^{-1+o(1)} .
 \tag{XI33}
\]
也适用于 XI24 之后的三轴相交例子，每个非平凡角色只需取其一个奇轴。所有这些读数乘任意格依赖标量仍然无效，包含 [XD148–158](../physical-diagonal176/REFLECT.md) 的半周空间平均。对更大的共同结点可直接查 XI32。若非平凡角色没有一根允许切口，不能引用此式。

## 6　原四维同一历史上的逐号版本

从此另用 [原尺度](../physical-stride168/INPUT.md)、[XD1–9](../physical-diagonal176/CUTS.md)、[O1–3](../physical-orbit141/README.md)、[XD45–52](../physical-diagonal176/CROSS.md)。\(u_n=2^nu_0\)，在空间 \(u_n(4,8,32)\) 读普通 S1 无界支
\[
 X=K_n(1)^2/K_n(2)\longrightarrow\infty,\qquad
 X[K_n(1)K_n(3)/K_n(2)^2-1]=O(1),\qquad \ell=\log X .
 \tag{XI34}
\]
工作方盒四边 \(La_{\rm lat}=16u_n\)，\(8\mid L\)，使用斜号时取 \(64\mid L\)。保留同一支撑相、共同四体积减法、全 Gauss 迹、标记及重数。按指定提取先固定有限物理前缀、几何和精度，在充分晚参考外盒上取相容的充分细原格，再扩外盒，最后才增长物理层。按 [XD187](../physical-diagonal176/ONLINE.md) 的裸史带宽 \(\beta=O(\log L)\)。下文使用 XI18 时，对每个固定前缀均可把误差小于任何预定 \(X\) 负幂。没有任取裸格与谱秩的联合极限。

法向取四根普通轴及十二根 \(e_i\pm e_j\) 斜轴。\(A_d\) 为两片原号，普通两片在 \(\pm L/8\)，斜轴用 XD5 真高斯分面后给原场的众数。仅在原传递核中插入这种高斯，不给辅助扩散增加坐标。斜缝只按 XD8 在有固定空弧的比较中移动；以下有限格 XI1–33 全用原边，XI30–33 的反射只沿普通轴。设 \(F_d\) 是 O2 的精确等变号，字母已对齐，\(V_2=\mathbb F_2^4\) 作用于号表。令
\[
 M_d=X+O(1),\quad p_j=\Pr(F_d=j),\quad
 \Pr(F_d\ne A_d)\le C/X,\quad
 \sum_j(Xp_j-1)^2\le C,\quad
 O_d=V_2 F_d .
 \tag{XI35}
\]
\(O_d\) 表轨道编号。下文 \(J=(F_d)_{d\in I}\)，\(I\) 是任意非空法向子集，\(\widetilde J=(A_d)_{d\in I}\)。设 \(\tau\) 遍历四轴偶平移。由 XD9、29，
\[
 \sum_b\sup_{\tau}\Pr\big(\{J=b\}\triangle
                      \{\widetilde J\circ\tau=b\}\big)\le C/X .
 \tag{XI36}
\]
将 \(\widetilde J\circ\tau\) 先改成 \(J\circ\tau\)，每个格 \(b\) 受影响概率与 \(\tau\) 无关。后者与 \(J\) 的指标差在中间插入独立均匀平移，按 \(b\) 求和即可。附加的法向个数最多十六。

### 6.1　连纵轴号沿管绕完整圈也能处理

设 \(\mathscr L\) 为 XI18–25 一致适用的图族，含管内全部原边。先取固定上限的切口个数，各切口都有 \(L^\nu\) 长的可用直段。对每一图及每一切口，有一份**共同平移**使所有 \(\widetilde J\) 所需原边都不碰本次 XI4 各段。确实，先把可用直段缩成固定充分小比例，给选定的组留位置。每个普通或斜坐标在这些小段及横截面上的值均落在长度至多 \(cL+4r+O(1)\) 的圆弧。均匀偶平移把每个坐标移成同一奇偶类上均匀。对各法向的两处切片加厚至四格后求并，\(c\) 充分小即可。可对不同切口分别作这一步，图的位置、方向、宽度均可依赖待比较的字母。想一次处理固定多份连续乘积，先把各自的活动段都放在足够短的指定部分。纯乘积版本要求 \(\widetilde J\circ\tau\) 避开实际用来积分的全部 \(D_i\)，其他段的输运可以作为段间给定的因子。

设 \(P_b^\Lambda=\mathcal L(U_\Lambda\mid J=b)\)，\(S_b^\Lambda=\mathcal L(T_\Lambda\mid J=b)\)。用 \(\varepsilon_*\) 表统一切口误差和的上端。则
\[
 \boxed{\quad
 \sum_b \Pr(J=b)\sup_{\Lambda\in\mathscr L}
         \mathrm{TV}(P_b^\Lambda,S_b^\Lambda K_\Lambda)
       \le C/X+C X^{|I|}\varepsilon_* =:\xi_I .
 \quad} \tag{XI37}
\]
固定 \(b\)，按 XI19 试验 \(\{\widetilde J\circ\tau=b\}\) 上的未归一子质量，其切口 TV 至多 \(\epsilon_N\)。换回 \(\{J=b\}\) 时只需多付这两事件的对称差概率。按切口求和并按 XI21–25 作群平均，最后用 XI36。\(K_\Lambda\) 是 XI25 的固定核。保留 \(X^{|I|}\) 因子是因为每一格内位置都可另挑；事前固定一图时可直接用联合律，免此因子。若只需一个切口的奇性，去掉 XI22 的标架条件，XI37 中改比较 \(P_b^\Lambda\) 与 \(z_*P_b^\Lambda\) 也成立。

所有 XI22 读数都在全格平坦中心下不变。因此 \(S_b^\Lambda\) 在 \(V_2\) 的同一个联合轨道上完全相同。特别，单法向下令 \(o(j)=V_2 j\)，记 \(S_{o(j)}^\Lambda=S_j^\Lambda\)。给任何两端边缘均为 \(p\) 的表 \(w\)，用 \(h^2=2-2\mathrm{Aff}\)，有
\[
 \begin{split}
 0&\le
 \left(\sum_{j,k}w_{jk}\sup_\Lambda h^2(P_j^\Lambda,P_k^\Lambda)\right)^{1/2}
 -
 \left(\sum_{j,k}w_{jk}\sup_\Lambda
                 h^2(S_{o(j)}^\Lambda,S_{o(k)}^\Lambda)\right)^{1/2}
 \le 2\sqrt{2\xi_{\{d\}}}.
 \end{split} \tag{XI38}
\]
左端是数据处理，右端经 \(S^\Lambda K_\Lambda\) 插两次三角，再用 \(h^2\le2\mathrm{TV}\) 和两边缘。因而逐对最优的全管检验可完全缩到局部圈表和轨道号，误差在规定限序下趋零。XI38 不要求 \(w\) 是某一条路径的表。

### 6.2　两种重抽的实际费用

令 \(R_d\) 为 O1 的两次原条件重抽，先冻 \(\pm L/8\) 邻层再冻 \(3L/8,5L/8\) 邻层，\(T_{d|e}=R_d(I+C_{\bar e})/2\)。记 \(K_E\) 为冻结整图或给定指定报告后的条件重抽，\([\rho R]\) 保留初末两场联合律。用 [XD105–108](../physical-diagonal176/DLR.md) 在这一原场上定义
\[
       \epsilon(R,E)=\mathrm{TV}([\rho R],[\rho R K_E R]).
 \tag{XI39}
\]
原牌 \(B=F_d\) 或 \(B=F_d/\langle C_{\bar e}\rangle\) 分别配这两行 \(R\)。由 O2，XI39 等于 \(1-E\|\Pr(B=\cdot\mid E)\|_2^2+O(1/X)\)。把 \(E=U_\Lambda\) 换成 \(T_\Lambda\) 的碰撞率损失至多 \(2\xi_{\{d\}}\)。因为碰撞率等于在报告可测的概率向量 \(q\) 上取
\[
                   \sup_q E[2q_B-\|q\|_2^2] .
 \tag{XI40}
\]
方括号在 \([-1,1]\) 内，XI37 给模拟报告的差，反向由取边缘。给轨道 \(o\) 和 \(T_\Lambda\) 后，轨道内各点严格均匀。记
\(a_o=\Pr(O_d=o\mid T_\Lambda)\)，\(q_o=|o|\)，
\(u_o=|\langle C_{\bar e}\rangle j|\) 于 \(j\in o\)，它在全轨道内恒为一或恒为二。于是
\[
 \boxed{\begin{aligned}
  \epsilon(R_d,U_\Lambda)
       &=1-E\sum_o a_o^2/q_o+O(X^{-1}+\xi_{\{d\}}),\\
  \epsilon(T_{d|e},U_\Lambda)
       &=1-E\sum_o u_o a_o^2/q_o+O(X^{-1}+\xi_{\{d\}}).
 \end{aligned}} \tag{XI41}
\]
这两式还保留了没读出轨道的实际损失。用 \(a_o^2\le a_o\)，XI35 的一范误差 \(O(X^{-1/2})\) 后只须计算 \(\sum_o1,\sum_o u_o\)。

由 O3 在 \(V_2/\langle\bar d\rangle\) 的每个非零元上有 \(M_d-8m+O(1)\) 个不动字母，其中 \(m\) 是普通非零电角色在原固定热窗的重数。按八元群平均得
\[
 \#\{o\}=M_d-7m+O(1),\qquad
 \#\{o:u_o=2\}\le
       \min(4m,\ 3M_d/4-5m)+O(1)\quad(\bar e\ne\bar d).
 \tag{XI42}
\]
第一上端把 \(8m+O(1)\) 个被移动的字母至少两两分组。第二上端因所有固定字母所在轨道大小至多四，须扣掉至少 \((M_d-8m)/4+O(1)\) 条固定轨道。由此
\[
 \boxed{\quad
 \epsilon(R_d,U_\Lambda)\ge 7m/X-o(1),\qquad
 \epsilon(T_{d|e},U_\Lambda)
        \ge \max(3m/X,\,12m/X-3/4)-o(1).
 \quad} \tag{XI43}
\]
若 \(\bar e=\bar d\)，直接用第一式。例如 \(\liminf m/X\ge1/28\) 时，这类原图不可能给 XD111 所需严格余量。对 XD113 的 \(1/20,1/12\) 两阈值，分别以 \(1/60,1/36\) 为充分排除线。无须线图收缩 XD164。这里未断定这些比值在真史上达到。

**有限轨道反查。** 固定非零 \(\bar e\) 在三位群中的像为 \(v\)。对 \(\chi(v)=1\) 的四个角色，各放一个由 \(\chi\) 翻转的二点轨道。另放一个四点轨道 \(\mathbb F_2^3/\langle v\rangle\)。共十二点，每个非平凡角色恰一次，\(u_o=2\) 的轨道恰四个。此表同时取到 XI42 的两个上端。另取一个八点正则轨道或一个单点，按等质量字母拼接，给 XI43 两段计数的端点。它们只检验有限作用及轨道全可读的碰撞代数，未给同一 Wilson 物理史。

### 6.3　不留中性资料的连续乘积

若报告只给 XI12 连续行的乘积 \(Y\)，即使在其上取任意非线性函数，XI15、36 在相同可避开条件下给
\[
 \sum_b\Pr(J=b)\sup_Y
       \mathrm{TV}(\mathcal L(Y\mid J=b),\pi)
       \le C/X+C X^{|I|}\sup_Y\epsilon_N .
 \tag{XI44}
\]
这里上确界写的是未作非线性处理的群元；若处理后，比较律也作相同推前。可合读多份乘积，各自活动段无共面，每一份只用自己的段和公共外部，给外部后各段不变资料只用本段。此时用积 Haar 及各份的 \(\epsilon_N\) 之和。共同外部可在各份的插入群元中使用，但不另报给用户；若另报，XI15 只消去新增部分。给轨道外的附加号也已包含在 \(J\) 中。特别取单一普通法向，并记 \(\mu_j^Y=\mathcal L(Y\mid F_d=j)\)。由 XI40 和 \(p_j\le C/X\)，
\[
 \begin{split}
 \epsilon(R_d,Y),\ \epsilon(T_{d|e},Y)&\ge 1-O(1/X)-O(X\sup_Y\epsilon_N),\\
 \sum_{j,k}w_{jk}\sup_Y h^2(\mu_j^Y,\mu_k^Y)
                 &\le C/X+C X\sup_Y\epsilon_N .
 \end{split} \tag{XI45}
\]
这里 \(K_Y\) 是给乘积后的重抽，冻结所有读入原边时须回到 XI41。纯乘积版本不需要 \(m/X\) 有下端，也允许横轴贯穿报告的整个物理时间圆，只须满足 XI44 的避开条件。

## 7　跨轴时，多条空隙可用同一个号的迹

这一节独立于 XI3–33 的细管几何。沿 XI34、35 并另加 [B1](../physical-bands140/README.md) 和 [XD7、10–13](../physical-diagonal176/CUTS.md) 的定量短时热尾。本节先取普通法向 \(e\)。第 11 节再以保留斜缝的形式推广。首根归零的物理传递写 \(T_t\)，一周为一，\(W_t=e^{ct}T_t\)，\(c=\log(\operatorname{Tr}T_1/\operatorname{Tr}T_2)=O(1)\)，\(\operatorname{Tr} W_1=X+O(1)\)。以下 \(t\) 只用真实整数格步所对应的长度。令
\[
  \ell=\log X,\quad g_*\sim B_*\ell^{-1/3},\qquad
  b_*=\frac{8\lfloor D_* L/(8\ell^{4/3})\rfloor}{L}.
 \tag{XI46}
\]
此页 \(B_*,D_*\) 为充分大的固定常数，\(D_*\) 只在本节表示步长系数。先按 XD10–13 取 \(D_*\)，再增大 \(B_*\)，使 \(g_*\) 可用且 \(B_*\gg D_*\)，此处只需固定足够大的倍数。取 \(g_*\) 邻近实际整步。不会在长度 \(b_*\) 要求热迹包络。

### 7.1　给两端同一号后再求迹范数

按 XD11，切片分组的乘法投影为 \(R_j\)，\(P\) 为 XD7 的低热窗投影，\(\operatorname{Tr}(R_j P R_j)=1\)。若低窗另剔了 \(O(1)\) 个非零动量根，将它们也归入余窗。由 XD7 小时长的 HS 界用于 \(g_*/2\)，可令
\[
   \sum_j\operatorname{Tr}\big(R_j(I-P) W_{g_*} R_j\big)
       =\|(I-P)W_{g_*/2}\|_{\rm HS}^2\le C X^{1/4}.
 \tag{XI47}
\]
删去单项超过 \(\ell^{-2}\) 的号，再删 XD13 在步长 \(b_*\) 的坏号。删去质量合计 \(O(\ell^{-4/3})\)，用 XI35 和 \(C\ell^2 X^{1/4}\) 的个数。对其余每个号及任意实际 \(g\in[g_*,1]\)，
\[
  \operatorname{Tr}(R_j W_g R_j)
       \le e^{cg}(1+\ell^{-2}) .
 \tag{XI48}
\]
在 \(P\) 上用谱上端，在余窗上比较 \(g\) 与 \(g_*\) 的同根幂，允许已移出的有限个根也以 \(e^{cg}\) 支付。

取 \(q\) 条 \(e\) 法向的带，中心间最小环距至少 \(g\)，
\[
    4g_*\le g\le1/q,\quad
    w+8\le b_* L/16,\qquad r_0=\lfloor g/(8 b_*)\rfloor .
 \tag{XI49}
\]
单带可取 \(g=1\)。以下每条带可给半宽 \(w\) 内全部原边。按 [XD61–64](../physical-diagonal176/MULTI.md)，每条带所在列放 \(r_0\) 个等步长 \(b_*\) 的平移副本，各列同时移动。报告在步中央，位置取实际偶平移，中心对齐容许八格余量。各列余隙 \(g_l\ge g_*\)，\(\sum_l g_l=1-q r_0 b_*\)。用 XD12–13 行截面和 [XD16–20](../physical-diagonal176/REPORTS.md) 的中心律，记同排任意联合测试为 \(f\)，\(|f|\le1\)，\(\zeta_j^{[q]}=\bigotimes_l\zeta_{jl}\)。两端 \(R_j^{\otimes q}\) 放回闭合算子，循环置换与这个投影对易。于是受限闭合算子的迹范数为
\[
 \prod_{l=1}^q\|R_j W_{g_l}R_j\|_1
      \le e^{c\sum_l g_l}(1+\ell^{-2})^q .
 \tag{XI50}
\]
这是在 XD63 的端点限制内使用谱的迹范数。每个 \(R_j W_{g_l}R_j\) 正半定，张量积后再乘循环酉不改奇异值。闭合算子本身无需正半定。

令 \(G_j^0\) 为每列首末切口全在 \(R_j\) 的事件，\(N_j\) 为所有列内部切口不在 \(R_j\) 的总数。写 \(Y_i\) 为第 \(i\) 排的 \(q\) 份记录。\(0<\theta\le1/64\)。按 XD17 的张量版本，
\[
 \boxed{\quad E\left[\mathbf1_{G_j^0}64^{-N_j}
 e^{\theta\sum_i(f(Y_i)-\zeta_j^{[q]} f)
       -17r_0\theta^2\operatorname{Var}_{\zeta_j^{[q]}} f}\right]
                      \le C/X .\quad}
 \tag{XI51}
\]
确实，归一的一步张量的主根为一、余根仍至多 \(1/2\)，XD18–19 的证明允许任意非乘积测试。每个实际步的积分核非负。放回的主根因子至多 \(e^{c q r_0 b_*}\)。与 XI50 相乘只有 \(e^c(1+\ell^{-2})^q\le C\)，再除真实圈迹。这样去掉 XD64 的 \(X^{q-1}\) 上端。只对同一行的全部列同时成功时使用 XI50。

### 7.2　把另给的横轴号按其条件熵计价

取 \(J=F_e\)。给联合平移保律的附加有限字母 \(Z\)，记 \(\epsilon_Z=\sup_{\tau\ {\rm 偶}}\Pr(Z\ne Z\circ\tau)\)。原报告为 \({\bf Y}=(Y^{(1)},\ldots,Y^{(q)})\)，分别在 XI49 的各带，记 \(\mu_{e,j}^{(l)}=\mathcal L(Y^{(l)}\mid J=j)\)。则
\[
 \boxed{\quad
 E h^2\left(\mathcal L({\bf Y}\mid J,Z),
                       \bigotimes_{l=1}^q\mu_{e,J}^{(l)}\right)
 \le C\left[q\ell^{-4/3}
       +\frac{1+H(Z\mid J)}{g\ell^{4/3}}+\epsilon_Z\right].
 \quad} \tag{XI52}
\]
常数对上述增长的 \(q\) 及缩小的 \(g\) 一致。先固定相对位置。\(Z\) 可取同场另一法向 \(F_d\)，也可取全体十六号及固定数目辅助时刻的号。后一情形用平稳原辅助半群与平移对易，\(H(Z\mid J)=O(\ell)\)，\(\epsilon_Z=O(1/X)\)。

给出误差的细节。保留 \(J\) 是好号且 \(G_J^0\) 成立的事件 \(G_0\)。由 XD11 和 XI35，
\[
     \Pr(G_0^c)+r_0^{-1}E[\mathbf1_{G_0}N_J]\le C q\ell^{-4/3}.
 \tag{XI53}
\]
每个首末切口各付一次，内部只按平均错率支付。设 \(p_{jz}=\Pr(Z=z\mid J=j)\)。将 XI51 的 \(f\) 换成逐 \(j,z\) 预定的 \(f_{jz}\)，乘 \(p_{jz}\) 求和，左边可增加 \(\{J=j,Z=z\}\) 限制，右边合计至多 \(C\)。按 XD22–24 取对数，确切地在 \(G_0\) 上对指数项连同权取 \(\log x\le x\)，得到
\[
 E\left[r_0^{-1}\sum_i f_{JZ}(Y_i)-\zeta_J^{[q]}f_{JZ}\right]
 \le17\theta E\operatorname{Var}_{\zeta_J^{[q]}}f_{JZ}
       +\frac{C}{\theta}\left[q\ell^{-4/3}
                       +\frac{1+H(Z\mid J)}{r_0}\right].
 \tag{XI54}
\]
反移 \(J,Z\) 将 \(Y_i\) 改回 \({\bf Y}\)，只付 \(O(1/X+\epsilon_Z)\)。取 \(f=(p-p')/(p+p')\) 为该格条件律与 \(\zeta_j^{[q]}\) 的密度差比，分母为零处取零。两期望差为 \(\int(p-p')^2/(p+p')\)，上控测试方差和 \(h^2\)。取 \(\theta=1/64\) 即吸收。最后校准每个 \(\zeta_{jl}\) 时，保持同一 \(b_*\)、同一 \(R_j\) 和同一步内位置，对**一列单独**取 \(g=1\)、空 \(Z\) 重做 XI51–54，次数可用到 \(\asymp\ell^{4/3}\)。每个中心律与真实单列边缘的平均平方 Hellinger 距离至多 \(C\ell^{-4/3}\)，无需付 \(1/g\)。以乘积亲和及三角相加即得 XI52。没有使用给定 \(J\) 后的精确样本独立性。

## 8　同一薄片中的多次横向读数及其乘积律

固定普通时间轴 \(d\)，另外选 \(a=1,2,3\) 根不同的普通空间轴 \(e_1,\ldots,e_a\)。保留一份报告 \(Y\)，支架在 \(d\) 和这 \(a\) 根轴各自的一条窄带交内，半宽按 XI49。没有约束其余 \(3-a\) 根轴。尤其 \(a=2\) 是整根厚管，\(a=1\) 可沿两轴绕整圈，未假定有 XI3 的长段。令
\[
   H_\times=\max_{l\le a}\max\{H(F_d\mid F_{e_l}),\,
                                  H(F_{e_l}\mid F_d)\},
   \qquad
   1\le q_l\le c_0\ell^{1/3},\quad Q=\prod_l q_l .
 \tag{XI55}
\]
\(c_0>0\) 充分小。沿各 \(e_l\) 作 \(q_l\) 次近等间距偶平移，直积给 \({\bf R}\) 的 \(Q\) 份读数，全部仍在原 \(d\) 时间带。精确可用步数 \(2\lfloor L/(2q_l)\rfloor\)。按对称性，普通轴两向条件熵相同；保留上式可涵盖原号对齐时的微小误差。记 \(\mu_j=\mathcal L(Y\mid F_d=j)\)。则
\[
 \boxed{\quad E h^2\big(\mathcal L({\bf R}\mid F_d),
                      \mu_{F_d}^{\otimes Q}\big)
             \le C_a Q\frac{1+H_\times}{\ell^{4/3}} .
 \quad} \tag{XI56}
\]
此式估计给原**纵向号**后的联合律。将一份横壁的全部其余数据同时读出也可使用，按实际支架选择 \(a\)。

先分一根轴 \(e\)，本步有 \(q\) 个子组。每一子组 \(Y_l\) 可含以后各轴的全部读数，设 \({\bf S}=(Y_l)_{l=1}^q\)。分别比较
\[
 \mathcal L({\bf S}\mid F_d),\qquad
 \mathcal L({\bf S}\mid F_d,F_e),\qquad
 \bigotimes_l\mathcal L(Y_l\mid F_e),\qquad
 \bigotimes_l\mathcal L(Y_l\mid F_d).
 \tag{XI57}
\]
前两项由 XI52 在 \(d\) 上以一条带、\(Z=F_e\) 比较。中间用 \(e\) 上的 \(q\) 条带、\(g=1/(2q)\)、\(Z=F_d\)。末两项逐坐标经由 \(\mathcal L(Y_l\mid F_d,F_e)\)，再用两次单带 XI52。故首末两律平均 \(h^2\) 至多 \(C q(1+H_\times)\ell^{-4/3}\)。沿其余轴对每一子组重复，乘积平方 Hellinger 距离至多各项之和。每层子组数都不超过 \(Q\)，层数至多三。末端各平移边缘换成 \(\mu_{F_d}\) 只付 \(O(Q/X)\)，由 XI36。这样没有把同一场中 \(Q\) 份数据预设为互相独立。

同一整盒再取任意单份报告只需数据处理。允许把公式左边的上确界移到逐个 \(j\) 之内，限同一组轴、同一最大宽度和同一平移阵列。确实先在最大支架的**全部原边**上证明，所有子报告都是相同推前。当盒中心另选时，以共同偶平移移至统一中心，余类多两格，按 XI36 付 \(O((Q+1)/X)\)。有限种坐标轴可求并。不在本项中逐格另选相对间隔。若另给辅助路径固定数目时刻的全部原号组成的 \(Z\)，则 XI56 左边第一律可以再给 \(Z\)，右端增 \(C\ell^{-1/3}\)，因为整张阵列仍只占 \(d\) 的一条窄带，先用一次单带 XI52。此处仅有平均平方 Hellinger 控制。

### 8.1　用一份条件律计算阵列的原场插入损失

令 \(\lambda=\sum_jp_j\mu_j^{\otimes Q}\)，\(\nu_j=d\mu_j^{\otimes Q}/d\lambda\)。由 XI40 和 XI56，
\[
 \boxed{\quad
 \epsilon(R_d,{\bf R})=
    1-\int\sum_j(p_j\nu_j)^2 d\lambda
       +O\left(X^{-1}+
          \sqrt{\frac{Q(1+H_\times)}{\ell^{4/3}}}\right) .
 \quad} \tag{XI58}
\]
商号版本把每个商格中的 \(p_j\nu_j\) **先加后平方**。这是通过一次纵横条件熵和一份报告的真实条件律预估 XD108，不必另行拟合 \(Q\) 份报告的联合律。若单份用满盒原边，左侧也是真正冻结原边的重抽。另有
\[
 \epsilon(R_d,{\bf R})\le
 \sum_{j\ne k}\sqrt{p_jp_k}\,\mathrm{Aff}(\mu_j,\mu_k)^Q
       +O\left(X^{-1}+
          \sqrt{\frac{Q(1+H_\times)}{\ell^{4/3}}}\right).
 \tag{XI59}
\]
确实后验内积的非对角项先以两数几何平均上控，再取积分。近对数量大时此上端可以无用。XI58 中可把 \(Q\) 重积严格按有限报告箱计算；没有依靠弱收敛给 TV 上端。

对 XI3 直管，若 \(Y=T_\Lambda\)，有 \(\mu_j=\mu_{o(j)}\)。若 \({\bf R}\) 读全部平移后原边，先在单份管用 XI37，再对积律用 Hellinger 或 TV 相加。因此 XI41 仍适用，其中 \(a_o\) 可用先验为 \(\Pr(O_d=o)\)、条件律为 \(S_o^{\otimes Q}\) 的后验，误差至多
\[
         C\left(Q\xi_{\{d\}}+X^{-1}+
                      \sqrt{Q(1+H_\times)/\ell^{4/3}}\right).
 \tag{XI60}
\]
同一条真时间圆上所有横管的中性资料仍必须按真实单管边缘处理。

## 9　接回 CT31、53，单份所需的分离度可以下降

记 \(\mathcal D=\beta^{-1/2}d\)，\(H_0=\mathcal D_\rho^*\mathcal D\)，\(U_v\) 为原平稳辅助扩散，\(v_0=XL^2\ell\)。令 \(m_A\) 为普通原号 \(A_d\) 的两端不同率首次达到 \(1/4\) 的整数时长，\(w_{jk}(v)=\Pr(F_d(U_0)=j,F_d(U_v)=k)\)。XI34–35 的号和原两片号在任一固定时刻只差 \(O(1/X)\) 质量。以下用 [CT29–31](../physical-contact176/PAIR.md) 与 [CT52–55](../physical-contact176/MAJORITY.md) 的普通同史前提。XI51 的附加短时输入仍须保留。置
\[
 \rho_w=(w+4)/L,\qquad
 B_w=\begin{cases}
    1/\log(\lfloor L/64\rfloor/(w+4)),& a=1,\\
    \rho_w^{a-1},& a=2,3.
 \end{cases} \tag{XI61}
\]
按 XI49、55 使用同一时间带内一块最大支架及固定的 \(Q\) 份平移。要求
\[
 \begin{gathered}
          Q(1+H_\times)=o(\ell^{4/3}),\\
 \begin{array}{ll}
    c=O(X^{-\alpha}),\quad\alpha>0\text{ 固定}:&
                                    Q\ell B_w=o(1),\\
    c=O(1):& Q X^\eta B_w=o(1)
                    \quad\text{某个固定 }\eta>0 .
 \end{array}
 \end{gathered} \tag{XI62}
\]
下两行取一。用 \(d(j,k)=\sup_Y h(\mu_j^Y,\mu_k^Y)\)，上确界限单份支架的全部子报告及共同位置平移，允许选有限种轴，\(\mu_j^Y\) 指给 \(F_d=j\) 后的律。则
\[
 \boxed{\quad
 \sup_{0\le v\le C_0v_0}
       \sum_{j,k}w_{jk}(v)\min(1,Q\,d(j,k)^2)=o(1).
 \quad} \tag{XI63}
\]
无需对每对各花一份 \(X\) 倍的几何预算。这里每种轴上的报告都能放入同一个最大支架；原几何不能这样装下时，须回到 CT54 的相应费用。

证明先取最大支架全报告，把它的 \(Q\) 份实际阵列当成一份共同报告。CT31 或 CT53、55 给阵列的两端行律按 \(w\) 平均的 \(h^2=o(1)\)。在 \(a=1\) 时，CT31 的 TV 平方版也可用 \(h^2\le2\mathrm{TV}\) 及 Cauchy；在有 \(X^\eta\) 余量时用更小的指数吸收对数。换原号和 \(F_d\) 的两端表及行律只付 \(O(1/X)\) 的平方距离或 TV 误差，由 XI35 及 XD46。经 XI56 换成两份各自的积律，端点误差只按真实边缘付。最后
\[
 h^2(P^{\otimes Q},P'^{\otimes Q})
     =2[1-(1-h^2(P,P')/2)^Q]
     \ge (1-e^{-1})\min(1,Q h^2(P,P')) .
 \tag{XI64}
\]
公共位置平移和取边缘同 XI56，至多再付 \(O(Q/X)\)。于是得到 XI63。若不愿把单份上确界取到全报告，也可只用一类给定的中性报告 \(T\)，在证明距离下端时用数据处理即可。

**具体窗口。** 下表用 \(c=O(X^{-\alpha})\)，\(c_0>0\) 充分小。列出的分辨度是单份平方 Hellinger 开根的下端，也可用同阶 TV 下端。凡写 \(\asymp\) 均指取允许的固定小常数倍。

| 支架 | 另需条件 | \(Q\) 与足够的单份分辨度 |
|---|---|---|
| 一条 \(d\) 带与一条横带的交，绕另两轴 | \(0<\delta<1/3\)，\(B_w=o(\ell^{-4/3+\delta})\) | \(Q\asymp\ell^{1/3-\delta}\)，分辨度 \(\gtrsim\ell^{-1/6+\delta/2}\) |
| 一根绕轴厚管，\(a=2\) | \(\rho_w\le c_0\ell^{-4/3}\)，\(0<\delta<1/3\) | 同上，前两行只用 \(H_\times=O(\ell)\) |
| 一根绕轴厚管，\(a=2\) | \(H_\times=o(\ell^{2/3})\)，\(\rho_w=o(\ell^{-5/3})\) | \(q_1,q_2\asymp\ell^{1/3}\)，分辨度 \(\gtrsim\ell^{-1/3}\) |
| 定位在四条带中的格盒，\(a=3\) | \(H_\times=o(\ell^{1/3})\)，\(\rho_w\le c_0\ell^{-4/3}\) | 三个 \(q_l\asymp\ell^{1/3}\)，分辨度 \(\gtrsim\ell^{-1/2}\) |

表中厚管无需满足 XI18。\(c=O(1)\) 时保持相同的 \(Q\)、条件熵及分辨度，改按 XI62 末行选足够小的 \(\rho_w\)。当几何已经极细时 [XD42](../physical-diagonal176/ADAPTIVE.md) 单独有 \(\ell^{-1/3}\) 的平方距离项。首两行在宽于其容量要求的情形才有新作用，后两行则利用了额外的跨轴低熵。

### 9.1　只分开中心轨道也能反证饱和

限一类**对全部中心不变**的报告，用相同 \(d(j,k)\)，此时距离在轨道内为零。给固定 \(\gamma>0\)，称轨道 \(o\) 为坏，若某一不同轨道的报告距离低于 \(\gamma/\sqrt Q\)。记 \(p_o=\Pr(O_d=o)\)。每个时刻 \(w(v)\) 是半时热核的 Gram 表。对其主块用向量 Cauchy，
\[
       \sum_{j\in o}w_{jj}\ge q_o^{-1}\sum_{j,k\in o}w_{jk},
       \qquad q_o=|o|.
 \tag{XI65}
\]
由 XI63，所有好轨道到轨道外的总转移质量为 \(o(1)\)。坏轨道的外流各至多 \(p_o\)。因此
\[
 \boxed{\quad m_A\le C_0v_0\quad\Longrightarrow\quad
        \frac14\le \frac{7m}{X}
            +\sum_{o\ {\rm 坏}}\frac{p_o}{q_o}+o(1) .\quad}
 \tag{XI66}
\]
确实先用 XI65 扣除留在本轨道内的对角，常数项为 \(1-\sum_o p_o/q_o=7m/X+O(X^{-1/2})\)。这比将整条坏轨道以全部质量扣掉更省。当右端前两项的上极限严格小于 \(1/4\)，即可推出 \(m_A/v_0\to\infty\)。若检验用的报告不要求中心不变，把每个号视作单点，首项改成零，坏号按原质量计。XI66 只用正半定性，不把号表当成马尔可夫半群。

例如在 \(a=2,\ \rho_w=o(\ell^{-5/3})\) 及 CT3 下，若一个中性报告族在 \(\gamma\ell^{-1/3}\) 这一级满足 XI66 的严格反面，且 \(m_A\le C_0v_0\) 沿某子列成立，则该子列上
\[
            \liminf H_\times/\ell^{2/3}>0 .
 \tag{XI67}
\]
否则再取趋零子列，第三行与 XI66 矛盾。这个条件熵可以用真实 \(R_d,R_e\) 与 O2 的相应号表校验。若已经有一方号经单一猜法从另一方号以 \(o(\ell^{-1/3})\) 错率恢复，按对错二分后错误最多 \(\log M_d\) 的熵，直接给 \(H_\times=o(\ell^{2/3})\)，反向由两边缘熵均为 \(\log X+O(1/X)\)。即使猜法只恢复轨道，至多再加 \(\log8\)。

### 9.2　只读原边的跨轴低熵检验

令 \(\bar R_d\) 为 \(R_d\) 后接一次均匀全中心截面变换。按 O2 的群作用，\(\bar R_d\) 到给 \(O_d\) 后整场重抽的初末联合 TV 是 \(O(1/X)\)。记
\[
              \bar D_{de}=\mathrm{TV}([\rho\bar R_d],[\rho\bar R_e]).
 \tag{XI68}
\]
由 [O5](../physical-orbit141/README.md) 两方向的最佳轨道猜错率都至多 \(\bar D_{de}+O(1/X)\)。故
\[
      \boxed{\qquad H_\times
          \le \log16+(\ell+C)\max_l \bar D_{d e_l}+O(\ell/X) .\qquad}
 \tag{XI69}
\]
以轨道为猜测对象，正确时只剩至多八个号；对错标记至多 \(\log2\)。这里 \(\bar D_{de}\) 使用**全中心**随机化，区别于 O1 的单截面 \(d_{de}\)。例如 XI67 在饱和及分离条件下迫使 \(\liminf\ell^{1/3}\max_l \bar D_{d e_l}>0\)。未推出实际重抽距离有哪个方向的极限。这给 XD104 与 CT31、53 之间一条可定量反查的连接。

## 10　规坐标、反向见证及物理对照

### 10.1　哪些信息不能省略

* XI5 的坐标还能逐格反演。给 \(W\) 后保留各层活动横树的全部边、纵基路的逐层前缀 \(A_1,\ldots,A_s\) 及全部其余活动弦的 \(\hat U_e\)，以 XI5 反解 \(U_e=R_v^{-1}\hat U_e R_{v'}\)。底测度恰为这些变量的积 Haar。每次先恢复各树边和基边，余弦只作左右乘。前缀按 XI6 改变，树和全部 \(\hat U_e\) 则不动。这正是允许连同这些资料作 XI11 积分的理由。若向 XI11 的记录另给末前缀，就可直接重建纵基输运，不存在 XI15 的普遍比较。
* XI12 的每段恰一次不能随意去掉。即使 \(H\) 是精确 Haar 并独立于其余全部资料，\(HH^{-1}=1\)，且基本表示取 \(\Re(H^2)=2(\Re H)^2-1\) 有
\[
               E\Re H=0,\qquad E\Re(H^2)=-1/2 .
 \tag{XI70}
\]
  后式由四个实坐标的二阶矩皆为 \(1/4\)。给连续行的乘积再给绝对值或某一端未列明的边，不能继续假设原来的条件 Haar 分量。
* 把整管律直接替换为积 Haar 也有真格反证。只要所报图含一张完整面，在 \(\beta\to\infty\) 时 XI2 给
\[
    \rho(1-\Re P>\beta^{-1/2})\le e^{(C_{\rm H}-\sqrt\beta)/6}.
 \tag{XI71}
\]
  积 Haar 下该面群元本身 Haar，\(1-\Re P\le\beta^{-1/2}\) 的概率趋零。故含完整短圈的整图原边律到积 Haar 的 TV 趋一。XI25 仍给给定短圈表后的结论。XI71 不说明短圈能在不同号间分离。
* XI32 中不用把条件失败率的均值当成逐个 \(f\) 的上端。给一个公平符号 \(S\)、一个独立 Bernoulli 标志 \(D\) 概率 \(p>0\)，两端标志相同。在 \(D=1\) 时两端都用 \(S\)，其余各自取独立公平符号。单端以 \(D\) 乘所读符号，均值零，方差与两端交乘都等于 \(p\)，比值为一。未归一的符号相关仅为 \(p\)。这一表可令 \(p\to0\)，故单有小 TV 不能替代 XI27–31。
* 有些大图没有 XI19 所需的长段。例如连续绕满两根空间轴的一整片，沿任一根轴作切口都要穿过另一根完整周期。此时 XI18 不够用。XI52–69 的条件归约仍可用于位于两条窄带交中的整片。管外实际资料触及活动段时，不能删去触及部分后仍声称保留原有条件。

### 10.2　物理边界

沿 [XD128–132](../physical-diagonal176/CONTROLS.md)、[共同归一与式 (58)](../physical-stride168/INPUT.md) 及 [两根对照](../physical-zero173/README.md) 的同史检查。

1. 紧 \(U(1)\) 的连续平坦角不能由 XI22 的三色定向恢复。取已有的 \(B_0\log(1/a_{\rm lat})\)、\(B_0>8\) 紧圆检验，平坦角可使热秩发散，磁模仍使 \(K(2)/\sqrt{K(1)K(3)}\) 的上极限小于一，不满足 XI34。固定耦合三色 Maxwell 保留整数电磁通量，取纵长 \(x\)，横长 \(Y,Z\)，热长 \(\varrho x\)。纵模
\[
  a_{\rm lat} E_\gamma=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x),
  \qquad xE_\gamma\longrightarrow2\pi .
 \tag{XI72}
\]
   固定 \(Z\)，\(x=Y\to\infty\) 时三色通量的三迹比趋 \(64/27\)，\(YE_\gamma\to2\pi\)；固定 \(Y,Z\) 后单独令 \(x\to\infty\)，\(YE_\gamma\to0\)。四边同比的固定形状又有固定热表，这些限序不可互换。
2. Banks–Zaks 候选及热边界 \(\mathcal N=4\) 等共形对照，若同比放大给固定有限非平凡归零热表，则 \(X\) 有界，严格凸性见任意两根 \(x\ne y>0\) 与正重数 \(p,q\) 的差项 \(pqxy(x-y)^2\)。没有判定两味伴随理论的实际相。物质、反周期条件或其他面权均须重新核查 XI2、4、30 和 O2。
3. 三维 Ising 解禁闭临界保持一根物理厚度 \(Z_c=1/T_c\) 固定，故 \(Z_c/u_n\to0\)；若固定裸层数 \(N_\tau\) 再加细则 \(N_\tau a_{\rm lat}\to0\)。本轮的四边同比和各向换轴不能直接移到这两种几何。

辅助时间 \(v\) 与物理传递热长 \(t\) 分开。在两个不同辅助速率下以 \(p_i e^{-2v\lambda_i}\) 归一为权，
\[
       \frac{d}{dv}E_v\lambda=-2\operatorname{Var}_v\lambda .
 \tag{XI73}
\]
短时的单斜率不识别慢根。裸格 \(4\sin^2(\pi/L)\ll1/\beta\) 时，加性 \(O(1/\beta)\) 不能按 \(a_{\rm lat}^{-2}\) 放大后当作物理模控制。没有删掉 \(d\chi\)、有序色括号或垂直点规分量，未用自由高斯替代原真核。尚缺中性资料的实场分离、跨轴熵的实际量级及原低温反向上端，也未闭合单尺度 32 或物理质量隙。


## 11　斜缝留在闭合内，横轴可以斜穿原时间带

下两节加强 XI52、56、66、69。沿 XI34–36 及 XD5–13 的全部斜切前提。先只在这一节把 XI46–54 中的 \(e\) 放宽到任一斜法向，\(W_g\) 使用该方向**无缝**的正传递，\(c\) 用其自身的 \(c_e\)，原场整圈分母仍是
\[
       {\rm Tr}(W_1 B)=X+O(1),\qquad
       B:z\mapsto z+L,\quad B^*B=I,\quad BW_t=W_t B .
 \tag{XI74}
\]
这里 \(z=\pm x_j-x_i\) 的圆长为 \(2L\)，\(e=e_i\pm e_j\)。切向半周保真测度，取偶层，真实两步核与该平移对易。分母用一整周的 XD8。各 \(g_l\) 和 \(g_*\) 取八格的倍数，XI47 可在半程用偶层。把扭缝放在任一余隙内，余隙不必有固定正长。**这一处不应用 XD8 删缝**。对该隙在 XI50 中用
\[
 \begin{split}
 \|R_j W_{g_l} B R_j\|_1
    &\le \|R_j W_{g_l/2}\|_{\rm HS}
                   \|W_{g_l/2}B R_j\|_{\rm HS}\\
    &= {\rm Tr}(R_j W_{g_l}R_j)
       \le e^{c_e g_l}(1+\ell^{-2}) .
 \end{split} \tag{XI75}
\]
既无需 \(B R_j=R_j B\)，也不要求左端核正半定。变换后的实际闭合仍是逐点非负的原积分。故 XI51 只改常数。

列的取法用 [XD61–64](../physical-diagonal176/MULTI.md)。在一周的提升上排好各列，各列保持原始报告在该提升的局部坐标，即使绕过坐标零点也按同一列的基准搬回。每排共同平移取
\[
             (i-\tfrac12)b_* L\,e/|e|^2,\qquad 1\le i\le r_0 .
 \tag{XI76}
\]
原带中心先取最近八格倍数，误差留在带宽内，第一份报告在相应起点加半步处。XI76 各分量均偶。没有用空弧将整组报告连同号一起改成无缝。XI53 按**每张切口单独**比较。该口及原号所在的四分之一弧以外，仍有固定正空弧；将缝放到那里，按 XD8、11 比较。两组提升可能相差一次切向半移时，同移该口及其附近另一份两片号，先在无缝律用 XD11，再将两片号按 XD8、9 换回，代价仍为 \(O(\ell^{-4/3})\)。只在这一张切口的不匹配概率内如此处理。求期望后按 XI53 的 \(q\) 倍计费。其余 XI54 的总和以及单列中心律校准不变。于是 XI52 对斜 \(e\) 仍成立。

XI55–63 仍取普通 \(d\)，允许 \(e_l\) 从十六法向中任选，只须 \(d,e_1,\ldots,e_a\) 实线性无关。用 \(t_u(x)=u\cdot x\bmod L\) 放带。选整数向量 \(v_l\) 和 \(n\in\{1,2\}\)，使
\[
 d\cdot v_l=0,\qquad e_i\cdot v_l=n\mathbf1_{i=l},\qquad
            h_l=2\left\lfloor\frac{L}{2nq_l}\right\rfloor v_l .
 \tag{XI77}
\]
去掉 \(d\) 坐标后取非零的 \(a\) 阶子式，以伴随矩阵的列补零并调号。子式绝对值不超过 \(2^{a/2}<3\)。用 \(0,\ldots,q_l-1\) 倍 \(h_l\) 作实际阵列，组间距至少 \(1/(2q_l)\)，每次只改一根法向的中心。式 XI76 在证明内可以离开 \(d\) 带，式 XI77 的**实际**阵列始终在同一 \(d\) 带。若各带原中心任意，先解实线性方程把中心对齐再将各分量舍入最近偶数，多留两格，移位后统一用最大支架。对上述扩展需要统一搬动中心时，XI49 左端改用 \(w+16\) 足够。CT31、55 本已允许整斜横壁。纵向的 CT 系数仍取 \(c_d\)。

例如时间 \(d\)、空间 \(x,y,z\) 的直管，按 \(d,x,y\) 各限半宽 \(w\)。亦可按 \(d,d+x,d-y\) 限半宽 \(2w\) 包住此管，并以 \(x,-y\) 平移。又可用 \(d,x+y,x-y\) 及两条对角平移。故可以分别检验普通轴间、斜面内、斜面外三种交叉费用。对角带交可能在环上有两个分支，全部支架一并给出也仍可用上述上端；没有把它们当成独立份。

## 12　直接以两次原重抽的重叠质量计价

这里保持 XI74–77 的范围。沿用 XI68 的 \(\bar D_{de}\)，避免与 [O1](../physical-orbit141/README.md) 未作全中心平均的距离混淆。本节先给每条轴一张有限表，最后的充分条件可以只用原核及另一个单份分离检验。

### 12.1　条件熵只对保留的配对计

在 XI52 给定任意事前固定的权 \(0\le a(j,z)\le1\)，不许再读报告。记
\[
 H_a(Z\mid J)=E\!\left[a(J,Z)\log\frac1{\Pr(Z\mid J)}\right] .
 \tag{XI78}
\]
条件概率均在实际配对处取值。XI52 有以下带权式，
\[
 \boxed{\quad
 E\,a(J,Z) h^2\left(\mathcal L({\bf Y}\mid J,Z),
                       \bigotimes_l\mu_{e,J}^{(l)}\right)
 \le C\left[q\ell^{-4/3}+
       \frac{1+H_a(Z\mid J)}{g\ell^{4/3}}+\epsilon_Z\right] .
 \quad} \tag{XI79}
\]
在 XI54 前仍令 \(p_{jz}=\Pr(Z=z\mid J=j)\)。在 \(G_0\) 上用 \(a\log t\le a t\)，其中 \(t\) 是含 \(p_{JZ}\) 和 \(64^{-N_J}\) 的整个指数项。右端丢 \(a\) 后仍由 XI51 控制。左端留下 \(H_a\)、带权测试和带权方差。补全好事件及平移时，权不超过一，移动错格费用同前，测试的密度差比及方差也乘同一权。校准单列中心时直接用无权上端。这里绝不能仅把测试本身乘 \(a\) 而保留原来的全熵项。

对 \(e=e_l\)，取 \(o=O_d,b=O_e\)，两轨道联合质量 \(r_{ob}\)，边缘 \(P_o,P'_b\)。令
\[
 \omega_l(o,b)=\min\{\Pr(o\mid b),\Pr(b\mid o)\}
           =\frac{r_{ob}}{\max(P_o,P'_b)},\quad
 g_{lj}=E[\omega_l\mid F_d=j],\qquad g_j=\min_{l\le a}g_{lj}.
 \tag{XI80}
\]
空格填零。\(g_{lj}\) 在同一 \(d\) 轨道内恒定。由 O2、O5，
\[
 \begin{split}
 \sum_jp_jg_{lj}
     &=\sum_{o,b}\frac{r_{ob}^2}{\max(P_o,P'_b)}
                       =1-\bar D_{d e_l}+O(1/X),\\
 \sum_jp_j(1-g_j)&\le\sum_l\bar D_{d e_l}+O(1/X).
 \end{split} \tag{XI81}
\]
两向带权熵都有绝对上端，
\[
 \boxed{\qquad
 \max\{H_{\omega_l}(F_d\mid F_e),H_{\omega_l}(F_e\mid F_d)\}
                   \le 1/e_{\rm nat}+\log8,\qquad e_{\rm nat}=\exp(1).
 \qquad} \tag{XI82}
\]
把 \(F_d\mid F_e\) 的条件质量先分出 \(O_d\mid O_e\)。确实 \(O_d\) 在全中心下不变，给 \(F_e\) 的分布只依 \(O_e\)。这一项花 \(\omega_l\log(1/\Pr(o\mid b))\le 1/e_{\rm nat}\)。给定 \(o,F_e\) 后余下至多八个字母，乘权后熵至多 \(\log8\)。反向同理。这里没有假定给两轨道后两个轨道内位置相互独立。

### 12.2　用同一号的条件重叠量补好所有子组

在 XI57 每一步都用同一个 \(\omega_l\) 和 XI79。该步首末距离只依 \(F_d\)，所以其左端的权可精确换成 \(g_{l,F_d}\)，再降为 \(g_{F_d}\)。沿各层树求和不再损失此权。定义
\[
 b_j^2=h^2\big(\mathcal L({\bf R}\mid F_d=j),\mu_j^{\otimes Q}\big).
\]
由 XI82、XI57 和每层至多 \(Q\) 个子组的计数，
\[
 \boxed{\quad
 \sum_jp_j g_j b_j^2\le C Q\ell^{-4/3},\qquad
 \sum_jp_j b_j^2\le C Q\ell^{-4/3}
                             +2\sum_l\bar D_{d e_l}+O(1/X) .
 \quad} \tag{XI83}
\]
第二行直接用 \(b_j^2\le2\) 补齐。各层用的是同一个 \(F_d\) 的边缘，**不把重抽误差乘 \(Q\)**，也不要求一份场的各轴配对同时通过。由此 XI58–60 中的根号项可全换成
\[
            C\sqrt{Q\ell^{-4/3}+\sum_l\bar D_{d e_l}} .
 \tag{XI84}
\]
尤其第三、第四行窗口在 \(\max_l\bar D_{d e_l}\to0\) 时可直接使用，不再要求 XI69 给出特定熵阶。若只在少数行上有极大的条件熵，此结论也不会按全部字母数收取费用。

XI62 只留几何及 \(c\) 的相应一行，\(Q\) 仍按 XI55、77，故 \(Q\ell^{-4/3}\to0\)。则即使 \(\bar D\) 没有任何上界也有
\[
 \boxed{\quad
 \sup_{v\le C_0v_0}
   \sum_{j,k}w_{jk}(v)\min(g_j,g_k)\min\{1,Qd(j,k)^2\}=o(1).
 \quad} \tag{XI85}
\]
按 XI63 证明，比较到各自积律的两端误差分别由 XI83 第一式控制。若有有限组不同阵列，\(d\) 按同一 \(Q\) 取最大时 \(g\) 先取对应的最小值。相同支架、相同实际阵列而有多种证明时，XI83 第一式还允许对它们的 \(g\) 取最大，右端至多按证明数求和。

### 12.3　只比较选中的号，其他号可以靠得任意近

给定 \(\gamma>0\)。令 \(\mathscr P\) 为任意一组字母，两两间 \(d(j,k)\ge\gamma/\sqrt Q\)。它们与未选者之间不设下界。则
\[
 \boxed{\quad m_A\le C_0v_0\quad\Longrightarrow\quad
      \sup_{\mathscr P}\frac1X\sum_{j\in\mathscr P} g_j
                       \le \frac34+o(1),\qquad
      \sup_{\mathscr P}\frac{|\mathscr P|}{X}
                  \le\frac34+\sum_l\bar D_{d e_l}+o(1) .\quad}
 \tag{XI86}
\]
在 XI62 的全熵条件下，或只要求第 9 节表中第一、第二行的基本窗口，第一式可直接取 \(g\equiv1\)。这一步用**实际阵列**的距离，单用 XI85 的带权和会对漏失号多付一次。

证明取固定最大支架的完整实际阵列，记行律之间的 Hellinger 距离为 \(D(j,k)\)。有限多组时取这些距离的最大。按 CT31、53、55 和 XI35，
\[
                  \sum_{j,k} w_{jk}(m_A) D(j,k)^2=o(1).
 \tag{XI87}
\]
最大支架先保留全部原边，搬动中心和各子报告的上确界用 XI36、56。具体地，联合子质量 \(\rho(F_d=j,\cdot)\) 与共同偶移后的差至多对应指标的对称差，除以 \(p_j\) 后可在该行取位置上确界。因此全部单份行的移位误差按 \(p\) 加权的 \(h^2\) 总和是 \(O(1/X)\)，在积律中放大至多 \(Q\) 倍。结合 XI64、83，有 \(a_j\ge0\) 使
\[
    \sqrt{1-e^{-1}}\min(1,\sqrt Q\,d(j,k))
       \le D(j,k)+a_j+a_k,\qquad
         \sum_j p_jg_j a_j^2=o(1).
 \tag{XI88}
\]
在 \(\mathscr P\) 中丢去 \(a_j>\sqrt{1-e^{-1}}\min(1,\gamma)/4\) 的点。损失的 \(g\) 加权个数除以 \(X\) 为 \(o(1)\)，由 XI35 的一范界。余下 \(N\) 点在 \(D\) 中两两距离至少 \(\eta=\sqrt{1-e^{-1}}\min(1,\gamma)/2\)。

以余下点为中心，半径 \(r\) 在 \([\eta/8,\eta/4]\) 取同一个均匀数，得 \(N\) 个非空不交球 \(A_i(r)\)。任意 \(j\) 最多靠近一个中心，且距离函数的变动不超过 \(D(j,k)\)。故可选一个半径使
\[
 \sum_i w(A_i,A_i^c)\le \frac8\eta\sum_{jk}w_{jk} D(j,k)=o(1).
 \tag{XI89}
\]
这里 \(w=w(m_A)\)，没有给球外的号附加任何分离条件。按 XI65 的 Gram 论证施于这些**球**，
\[
 \begin{split}
 \frac34+O(1/X)&\ge\sum_j w_{jj}
       \ge\sum_i\frac{p(A_i)-w(A_i,A_i^c)}{|A_i|}\\
       &\ge N/X-o(1).
 \end{split} \tag{XI90}
\]
首项用原号首达及 XI35，末项用不交性和 \(\sum_j|p_j-1/X|=O(X^{-1/2})\)。于是 XI86 第一式成立，再用 XI81 及同一个一范界即得第二式。即使没有跨轴乘积近似，XI87、89–90 也对**实际阵列本身**的任意固定正分辨度直接给 \(3X/4+o(X)\) 的最大两两分离数。

例如 \(a=2,\ \rho_w=o(\ell^{-5/3})\)，CT3，取 \(Q\asymp\ell^{2/3}\)。若一组 \((3/4+\kappa)X\) 个号有两两 \(\gamma\ell^{-1/3}\) 的单份分辨度，则饱和意味着
\[
      \boxed{\quad
      \bar D_{d e_1}+\bar D_{d e_2}\ge\kappa-o(1) .\quad}
 \tag{XI91}
\]
若 \(a=3,\ \rho_w\le c_0\ell^{-4/3}\)，用 \(\gamma\ell^{-1/2}\) 及三条距离之和。若单份仅给中心不变资料，只可每轨选一个代表。可以从 XI42 的全部 \(M_d-7m+O(1)\) 条轨道中删去任意 \(s\) 条后检验剩余轨道两两分离。饱和迫使
\[
      \frac14\le\frac{7m+s}{X}+\sum_l\bar D_{d e_l}+o(1).
 \tag{XI92}
\]
相比 XI66，留下的轨道无须和已删者分离，且可直接用全中心重抽 TV。XI91–92 的上极限严格违例就排掉任意固定 \(C_0\) 的饱和。没有给出实际原史上的分离或距离大小。

### 12.4　以号对名单替换单猜

XI79 还允许每个方向预定一张轨道配对表 \(E_l\)。若每行、每列最多 \(K_l\) 个候选，令 \(a_l=\mathbf1_{E_l}\)，\(g_j=\min_l\Pr(E_l\mid F_d=j)\)。固定对方号后，命中时只剩 \(8K_l\) 个可能字母，故两向带权熵各至多 \(\log(8K_l)+1/e_{\rm nat}\)，后项来自命中质量 \(p\) 的 \(p\log(1/p)\)。同一证明给
\[
 \boxed{\quad Q(1+\max_l\log K_l)=o(\ell^{4/3})
       \quad\Longrightarrow\quad
 \text{XI85、86 成立，第二式中 }\bar D_{d e_l}
                            \text{ 可换成 }\Pr(E_l^c) .\quad}
 \tag{XI93}
\]
取满足两向轨道条件概率都至少 \(1/K_l\) 的格即给一例。第三行窗口允许 \(K_l=\exp(o(\ell^{2/3}))\)，第四行允许 \(\exp(o(\ell^{1/3}))\)。故在 XI91 的条件下，即便两轴交叉的单猜一直失败，若两张双向名单总漏率严格小于 \(\kappa\)，也能排除饱和。各轴的候选数不用按阵列格点数连乘。XI79–93 全在原同一场的两轴或多轴号表上使用，保留 XI34、XD7、11–13、CT 所需的各项前提。

## 13　不做识号，直接检验单份原重抽的条件律

这一步另给 XI86 的全原场版本。它与 [XD104–114](../physical-diagonal176/DLR.md) 的插入损失用不同的统计量。只需一份允许报告 \(Y\)，可取最大支架全部正边。条件场抽样始终使用 XI39 的两次原冻结，不用隐藏的 \(F_d\) 实施。固定 \(\lambda>0\)，取 \(\psi(t)=\min(1,(2-2t)_+)\)。令 \(u,u'\) 为独立的原平衡场，
\[
 \begin{split}
 P_u&=R_d(u,\cdot)\circ Y^{-1},\\
 n(u)&=E_{u'}\psi\left(\sqrt Q\, h(P_u,P_{u'})/\lambda\right),\\
 f_X(s)&=\min(1,1/(Xs)),\qquad f_X(0)=1 .
 \end{split}\tag{XI94}
\]
单份 \(Y\) 的大小可随格变。允许把 \(h\) 改成 TV，或在固定有限组允许报告中取最大。另取
\[
 \begin{split}
 z_l(u)&=1-{\rm TV}\big(\bar R_d(u,\cdot),\bar R_{e_l}(u,\cdot)\big),\\
 G_l&=R_d z_l,\qquad G(u)=\min_l G_l(u) .
 \end{split}\tag{XI95}
\]
这是给定**同一输入场**的两种输出整场律的重叠，先按 \(R_d\) 平均后取最小。只用 XI62 的几何及 \(c\) 行，XI55 限制 \(Q\)。则
\[
 \boxed{\quad m_A\le C_0v_0\quad\Longrightarrow\quad
   E\,G(u)f_X(n(u))\le\frac34+o(1),\qquad
   E f_X(n(u))\le\frac34+\sum_l\bar D_{d e_l}+o(1) .\quad}
 \tag{XI96}
\]
若可另用 XI62 的全熵条件，在第一式可直接取 \(G=1\)。相比 XI59，这里不要求同时猜中全部号，不用把小亲和度累加到所有 \(X^2\) 个竞争格。代价是要比较两个给初场的原条件律。所有统计量是有限格积分定义，未给出独立抽数或混合成本保证。

**为何重叠权可以直接重抽。** 对两个给轨道的理想核，初场位于 \(o,b\) 时，输出密度为 \(\mathbf1_o/P_o,\mathbf1_b/P'_b\)，积分取小恰是 XI80。给初场，两核间 TV 的初场平均等于保留初场的联合 TV。O2、塔式期望、各核保 \(\rho\) 故给
\[
 E|z_l-\omega_l|+E|G_l-g_{l,F_d}|
                      +E|G-g_{F_d}|\le C/X .
 \tag{XI97}
\]
这里对末项先在全部固定数目方向求和。另一边由 O2、数据处理及 \(h^2\le2{\rm TV}\)，
\[
 E h^2(P_u,\mu_{F_d}^Y)\le C/X,\qquad
 \Pr(\mathcal A^c)=O_\lambda(Q/X),\quad
 \mathcal A=\{h(P_u,\mu_{F_d}^Y)\le\lambda/(8\sqrt Q)\}.
 \tag{XI98}
\]
若检验改为 TV 或有限组，在定义 \(\mathcal A\) 时仍分别用 \(h\) 检查。

**为何只需按本行邻居的总质量付费。** 令 \(t_j=\rho(\mathcal A,F_d=j)\)。在 \(t_j>0\) 的字母上，把 \(h(\mu_j^Y,\mu_k^Y)<\lambda/(4\sqrt Q)\) 的不同点连边。令 \(N_j\) 含自身及所有邻居。用 TV 时也可沿用此 \(h\) 近图。若 \(u\in\mathcal A,\ F_d=j\)，则
\[
             n(u)\ge\sum_{k\in N_j}t_k .
 \tag{XI99}
\]
确实两端各花 \(\lambda/(8\sqrt Q)\)，连边至多再花 \(\lambda/(4\sqrt Q)\)，故 \(\psi\) 为一。令每个字母独立带一个参数 \(t_j\) 的指数时钟，只在它最早于其所有邻居时选入。这些入选点彼此不邻接，入选概率精确为 \(t_j/\sum_{k\in N_j}t_k\)。由 XI86，
\[
 \begin{split}
 E\,G f_X(n)
  &\le \Pr(\mathcal A^c)+O(1/X)+
          \frac1X\sum_{j:t_j>0}
                g_j\frac{t_j}{\sum_{k\in N_j}t_k}\\
  &\le o(1)+\frac1X\sup_{\mathscr P}\sum_{j\in\mathscr P}g_j
       \le 3/4+o(1).
 \end{split} \tag{XI100}
\]
指数时钟只用于计数，不是新增的物理或辅助过程。第二式 XI96 再用 XI81、97。截断 \(f_X\le1\) 用于控制极少的整行错误；把 XI98 直接换成 \(X E n\) 的双侧近似并不成立。

**只算两份独立初场的近邻概率。** 还有不用逐行求倒数的较粗版本。令 \(\Delta=\sum_l\bar D_{d e_l}\)。则
\[
 \boxed{\qquad m_A\le C_0v_0\quad\Longrightarrow\quad
            X\,E n(u)\ \ge\ 1+2(1/4-\Delta)_+-o(1) .\qquad}
 \tag{XI101}
\]
确实 \(\sum_j|t_j-1/X|=o(1)\)。故可保留 \(M'=X-o(X)\) 个 \(t_j\ge(1-o(1))/X\) 的字母。在诱导近图中，最大独立集不超过 \((3/4+\Delta)X+o(X)\)。逐边各去一个端点可留独立集，因此至少有 \((1/4-\Delta)_+X-o(X)\) 条无向边。XI99 在保留集上加总，每字母算一份自身，每条边另算两份，得 XI101。在 XI62 有全熵行时同样可取 \(\Delta=0\)。令 \(Q=1\) 时无需任何横轴条件，XI87–90 本身足够，保留相应的原 CT 几何及输入。

若用 \(P_u=\bar R_d(u,\cdot)\circ Y^{-1}\)，则各号行律先在整轨道内平均。要保留乘积放大，这里要求 \(Y\) 对全中心不变，此时理想单份行律本来就在轨道内相同。用轨道作近图顶点，XI35、98 给绝大多数轨道 \(t_o\ge(q_o-o(1))/X\)，\(q_o\le8\)，于是
\[
      X\,E n(u)\ \ge\ \frac{\sum_o q_o^2}{X}
                   +2(1/4-7m/X-\Delta)_+-o(1).
 \tag{XI102}
\]
本式也可在 \(P_u\) 使用 \(R_d\) 时按相同证明取得。第一项来自同轨道两次抽到的质量，勿把它误计为一。要避开轨道计数可直接用 XI96、101。第一项还满足
\[
       \frac1X\sum_o q_o^2\ge 1+\frac{14m}{X}-O(1/X),
 \tag{XI103}
\]
因为 \(q(q-1)\ge2(q-1)\) 对每个允许的 \(q\) 成立。

**一个具体的全原边反查。** 在 CT3、XI34–36、XD7、11–13 下，选 \(d,x,y\) 三个普通法向，原带交的半宽满足 \((w+4)/L=o(\ell^{-5/3})\)，沿第四轴绕满。取 \(q_x,q_y\) 为 \(\ell^{1/3}\) 的固定充分小倍数取整，\(Q=q_xq_y\)。只以**单管**全部原边在 XI94 作 \(Y\)，没有真的造 \(Q\) 张场。满足下列任一项即足够，
\[
 \begin{split}
     &\liminf E\,G f_X(n)>3/4,\quad\text{或}\\
     &\limsup\left[X E n+2\bar D_{dx}+2\bar D_{dy}\right]<3/2 .
 \end{split}\tag{XI104}
\]
结论是 \(m_A/v_0\to\infty\)。四带交改用第四行窗口及三个距离。仅知 \(c=O(1)\) 的分支用 XI62 相应几何。XI104 未证明在 Wilson 史上成立。与 XI43 合看，即使中心位置对于一份管完全丢失，仍能独立检验轨道间的分开程度。两份独立初场只用于比较平衡条件律，未当作同一辅助路径的两个端点。

每个固定格上的核为紧度量积上的正则条件律。对报告及整场输出先取固定递细、生成 Borel 的有限分箱。TV 与 \(h\) 都由分箱极限恢复，例如用两律之和支配，分箱条件密度在一范下收敛，取平方根在二范下收敛。XI94 用连续折线，\(f_X\) 对每个固定 \(X\) 连续有界，故逐步受控收敛。先完成这些固定格积分，再取 XI34 的先后限序。此检验不要求由收敛中的离散硬阈值决定一个有原子事件。


### 13.1　只检一次普通轴与平面外斜轴的交叉

在 XI104 的三带或四带交，令 \(a=2,3\)，\(q_l=q\) 为同一个充分小倍数的 \(\ell^{1/3}\) 取最近奇数。只需 [O1](../physical-orbit141/README.md) 的一个原场量 \(\epsilon=d_{1,23^+}\)。可以把 XI101、104 的 \(\sum_l\bar D_{d e_l}\) 都换成 \(2\epsilon+O(1/X)\)，连四带交也只付二倍。也就是说
\[
 \boxed{\qquad
     \limsup\big[X E n(u)+4\epsilon\big]<3/2
              \quad\Longrightarrow\quad m_A/v_0\longrightarrow\infty .
 \qquad} \tag{XI105}
\]
这里 \(n(u)\) 仍用 XI94 的同一份原报告，\(Q=q^a\)。保留 XI74–77 的斜向输入，宽度的小常数要容纳加倍和格步余量。确实在 O1 的两个终场上都再乘均匀全中心，原来各一份随机截面被吸收，故 \(\bar D_{de}\le d_{de}\)。由 O2 的带号坐标置换对称性，任意普通 \(d\) 与不含它的平面斜轴 \(e\) 都有 \(\bar D_{de}\le\epsilon+O(1/X)\)。

**同一阵列可以按多套横轴逐次分解。** 取 \(a\) 个受限空间坐标 \(x_i\)，令
\[
  {\cal E}=\{x_i\pm x_j:i<j\},\qquad
  b(m)=\sum_i 2\,{\rm round}\!\left(\frac{L m_i}{2q}\right)x_i,
          \qquad m\in(\mathbb Z/q)^a .
 \tag{XI106}
\]
用 \(b(m)\) 平移一份原报告，取 \(0,\ldots,q-1\) 代表。每个 \(e\) 在这些位置的中心到 \(L(e\cdot m\bmod q)/q\) 加原中心的环距至多两格。对 \({\cal E}\) 的任一实基 \(B\)，行列式绝对值为一或二，故 \(m\mapsto(e\cdot m)_{e\in B}\) 在模 \(q\) 上为双射。按这套坐标给全部实际报告重新分组，每一步每组的全部子报告仍位于相应的半宽 \(2w+2\) 带内。XI57 的分组只需这件事，末端再用 XI36 各自搬回。由此 XI83 的第一式对**同一份阵列**和每个 \(g_{B,j}=\min_{e\in B}g_{ej}\) 都成立，故对 \(g_j=\max_B g_{B,j}\) 也成立，总共只有固定数目的基。CT 的几何仍用原来的普通直带。

令 \(h\) 为不张满的子集的最大大小。二坐标时 \(h=1\)。三坐标时 \(h=3\)，因任何非零向量至多与六个方向中的三个正交。恰有两个零分量时至多两个，恰一个零分量时至多一个，全非零时每对坐标至多一条。于是每行上严格大于 \(g_j\) 的方向至多 \(h\) 个，故
\[
        1-g_j\le\frac{\sum_{e\in{\cal E}}(1-g_{ej})}{|{\cal E}|-h},
       \qquad \sum_jp_j(1-g_j)
              \le\frac{|{\cal E}|}{|{\cal E}|-h}\epsilon+O(1/X)
              =2\epsilon+O(1/X).
 \tag{XI107}
\]
用 XI86、101 即得 XI105。若在 XI96 使用此版本，则把 \(G\) 也改为相同的先取最小、再取最大，XI97 仍按有限和控制。不能在两端分别挑选不同阵列而只对各自最好的权取最大；这里的重排严格保持共同读入的全部原边。

**常数的有限反查。** 在只用 XI87–90 的正半定表与近图计数时，\(3/4\) 和 \(3/2\) 同时可达。取 \(X\) 为四的倍数，等质量字母中一半单列，另一半两两成块，观测恰给块号，取同块内均匀重抽的联合表。该表是 Gram 表，对角和 \(3/4\)。单点和两点块的 \(Xn\) 分别为一、二，故 \(E f_X(n)=3/4,\ XE n=3/2\)。此表只检验静态推理，未给出 Wilson 史或原辅助扩散的某一正时核。

## 14　复算与证据范围

本目录运行

```sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
```

[check.py](check.py) 只用 Python 标准库、NumPy，另用已有的本地 Lean 与 Mathlib 缓存。省略 `--lean` 可单跑有限复算。没有取新历史、估计物理后验或运行生产链。

* 191 个箱形、39,818 份树路填面、85,980 张边界面，20 组连续四元数换元和 1,880 条活动边；另用 \(Q_8\) 做 24,576 次离散换元并逐项用有理数比较 216 个有序乘积。24 组周期管网核对模二秩和切口。有限群复算只检查换元及条件积分的代数。
* 1,197 项反射比较、165 项倾斜、112 组反射时隔；329 张轨道表、832 块正半定主表；252 份张量闭合、756 次倾斜、18 项按原圆次序的直接求和。另核 70 个乘积亲和度、207 组阵列步长及 609 个双根恒等式。
* 1,516 组独立法向的整数阵列、243 份带真实置换的有限闭合、143 张交叉表中 2,258 组两核重叠、2–5 号全部 1,098 张近图的有理计数、59 份 Gram 球划分、51 组奇数等分阵列重排及 738 份带权基表。核与重叠的浮点比较均用确定输入，有理计数另行进行。
* [Audit.lean](Audit.lean) 用 Lean 4.32.0 验证 100 个有限群等式和标量步骤，警告作错误，逐项检查依赖仅含标准公理。未形式化 Haar 分解、无限维迹范数、沿同史的取限、辅助扩散或物理质量隙。物理前提与结论边界见第 6、7、9、10、13 节。
