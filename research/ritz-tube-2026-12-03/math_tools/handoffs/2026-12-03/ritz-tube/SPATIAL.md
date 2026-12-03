# 纯空间的替代读法与一把共同试词

仍取[同一真空聚点和极限次序](TUBE.md)。本稿的 G 与时间管回拉的 G 不是同一变量。这里仅用时零两张磁面 \(B,B'=\tau_z^2 B\) 以及它们的 x 平移。隔一格与主控 [seed28-explore](../corner-team/seed28-explore.md) 一致。第二张面在本方案中承载非零平均。构造与同步在研的 seed29-explore 第一个版本有关，后者用删除四边和指数截断。这里改成只积一边、一个角色，另给不必先求 Ritz 系数的一把共同试词。保留零绕行和保留平凡角色是不同问题。

## 1　一根边就能定量控制第二张面

取偶 \(j\ge2\)，在第二面放
\[
 H_j(v)=1-\chi_j(v)=-2\sum_{\ell=1}^{j/2}T_{2\ell}(v),\qquad
 Y=F(B)H_j(B').
\]
\(\chi\) 是 SU(2) 角色。两因子在余弦展开中都无常数。\(H_j\) 的 Haar 平均为一，故不能用这个构造证明扣净旧单面表仍有新增响应。

给定除第二张面起点 z 边以外的一切，B' 可写成球面上一坐标，该边条件密度相对 Haar 正比于 \(\exp(r n\cdot u)\)，\(0\le r\le6\beta\)。对任意方向有
\[
 |E(\chi_j(B')\mid{\rm ext})|\le
 (j+1)I_{j+1}(r)/I_1(r)\le\epsilon_j:=(3\beta)^j/j!,
 \qquad E(\chi_j(B')^2\mid{\rm ext})\le 1+3\beta .                       \tag{7}
\]
首式来自球谐卷积和 Bessel 正级数。次式由 \(\chi_j^2=\sum_{i=0}^j\chi_{2i}\)，各乘子非负，方向同向时各项同时取上端。用 \(\sin^2\theta\,\chi_j^2=\sin^2((j+1)\theta)\)，该值是
\((I_0-I_{2j+2})/(I_0-I_2)\le1+rI_2/(2I_1)\le1+3\beta\)。
在 \(r=0\) 取连续值。这个上端不随绕行次数增长。

## 2　用同一组空间列读完整固定表

给时距 \(0\le t_1<\ldots<t_k=n\)，正整数 h，定义
\[
 W_i=P^{t_i}v_h,\qquad
 L_i=(U^{h+t_i}-U^{-h-t_i})F/2,\qquad
 G_i=(U^{h+t_i}-U^{-h-t_i})Y/2 .
\]
置 \(A=W^*W,\ E=W^*G,\ J=G^*G,\ C=\|F\|_\infty\) 的上端用 1 或 45/44。
沿用 [seed28-proof (3)、(6)](../corner-team/seed28-proof.md) 的 \(A_0,\gamma,\rho,N\)，记
\[
 \lambda=\gamma^4(1-\rho^4)\rho^{4n}/(2A_0^6),\quad
 B_0=\sqrt2 A_0/\beta,\qquad
 \epsilon_j\le \min\{1/(2\sqrt k),\lambda/(8C k A_0\beta)\}.
\]
最后的不等式是选 j 的条件。固定 \(\beta\) 时 \(j=O_\beta((n+1)/\log(n+2))\) 足够。对全部实或复系数同时有
\[
 A\succeq(\lambda/\beta^2)I,\quad
 \operatorname{sym}E\succeq A/(4\sqrt2),\quad
 J\preceq M^2 I,\qquad
 M=\frac{\sqrt{N/2}}{\beta}+C(\sqrt{1+3\beta}+\tfrac12).               \tag{8}
\]
对称部分指 Hermitian 部。第一式由时刻补零。对第二式，把 \(Wp\) 换回真实未来线性和 \(\sum p_i v_h(X_{t_i})\)，范数至多 \(\sqrt k B_0 |p|_2\)。真实源及各第一面均不读所选第二面 z 边。空间系数 c 的一范数至多 \(\sqrt k|p|_2\)，二范数为 \(|p|_2/\sqrt2\)。由 (7)，误差至多 \(C\epsilon_j kB_0|p|_2^2\)，再用[角扇形比较](../radial-contrast/SECTOR.md)的 \(\operatorname{sym}(W^*L)\succeq A/(2\sqrt2)\)。不要求条件波仍具有原未来支架。

对第三式，把 \(Gp-Lp\) 的位置按 x 奇偶分组。每组所选 z 边没有共用磁面，固定其余全部原链接后条件独立。每组的中心化项范数至多 \(C\sqrt{1+3\beta}|c_{\rm group}|_2\)。两个组用三角及 Cauchy，合计至多 \(C\sqrt{1+3\beta}|p|_2\)。条件均值合计至多 \(C\epsilon_j|c|_1\)。最后加上原 L 的整线费用即得 (8)。这里没有假设两组互相独立。

## 3　不先求解时间本征表，单把试词覆盖每条本征线

令 \(t_i=D+(i-1)a,\ k=d+1\)，D 可为正。原交叉 E 可逆，求实解 \(Ec=e_k\) 并冻结 \(g=Gc\)，其中 \(e_k\) 取最后坐标。对任意首一 d 次多项式 q，按从零次至 d 次排系数，有
\[
 \langle Wq,g\rangle=1,\qquad
 \|g\|\le 4\sqrt2\, M\beta^2/\lambda .
\]
这是真实时空交叉方程，需要 k 列原配对。它不需要先求时间压缩 \(P^b\) 的本征值、根或向量。若 q 的全部根都在 \([0,1]\)，则 \(\|Wq\|\le B_0\)。因此对同一实试词，每条 Ritz 本征线的平方份额都至少
\[
                     \frac{\lambda^2}{32\beta^4 M^2 B_0^2}.            \tag{9}
\]
若只知近似 \(E\)，可以直接认证 \(\|Ec-e_k\|_\infty\le\epsilon\)。交替根给 \(|q|_1\le2^d\)，故真实配对至少是 \(1-2^d\epsilon\)。下节的 d+1 项直接检查通常更合适。

**独立替换。** 若真实交叉可以先测，也可不改原 [seed28 的 Y](../corner-team/seed28-explore.md)，只要选出的 G 列满足 E 可逆。式 (9) 的成本改为真实 \(c^*Jc\)。此处没有声称对原 Y 在正起点上自动可逆。

**不读交叉表也可用 k 把。** 对任意 p，可在整组 G 的投影中直接试 Gp。(8) 和 Cauchy 给全表平方份额 \(\lambda/(32\beta^2 M^2)\)。同一个奇表在 [旧半墙](../radial-contrast/SECTOR.md)校正后，可把原平方根下端 r 换成 \([r-2^{-m-1}]_+/\sqrt2\)。只读中央空间的结论限于校正前。固定格每个严格有限矩余量可传回充分大的原真空柱，未给起效尺寸。

## 4　把根的连续不确定性精确缩为 d+1 个顶点

令 \(p_j(x)=x^{d-j}(x-1)^j,\ 0\le j\le d\)，\(h_j=\|Wp_j\|>0\)。由 \(x-r=(1-r)x+r(x-1)\)，每个首一且根在 \([0,1]\) 的 q 都是 \(p_j\) 的凸组合。任意共同实试词 g，若在每个顶点有
\(\langle Wp_j,g\rangle\ge r h_j\|g\|,\ r\ge0\)，则对所有 q 也成立，直接用三角不等式。反过来每个顶点本身都属于允许类。这给**正向定号**的锐检验，不能把各顶点任意翻号后照用。

给定试词字典 G，可允许奇异 J。设
\[
 B_{ij}=p_i^*E J^\dagger E^*p_j/(h_i h_j).
\]
在 \(\operatorname{ran}G\) 中取范数至多一的试词，最优共同有向幅度的平方恰为
\[
                         \min_{u\ge0,\ \sum u=1} u^*Bu.                \tag{10}
\]
这是各投影顶点凸包内距原点最近点的平方。最近点若非零，其单位方向与每个顶点的配对至少等于该距离。反向取该凸组合再用 Cauchy。若最近点为零则零试词最优。计算可给最小点 u 及全部 \(Bu\ge(u^*Bu)\mathbf1\) 的有理证书。若不用 A，可取 \(h_j=B_0\sup_{0\le s\le1}s^{D+a(d-j)}(1-s^a)^j\) 的上端，仍给充分条件。它对真实归一幅度不再宣称精确。

保证方向的选定相当于把首一符号固定。若只验每个顶点配对的绝对值，二顶点 +1 和 −1 可在中间根抵消。即使 (10) 为正，一把词在 k 维全空间的秩仍至多一。另外，对固定 b，k 个 Ritz 方向在原 A 中互相正交。任何一把试词对它们的最小平方份额至多 \(1/k\)，不可能用这一路取得表长一致的单把下端。

## 5　从真实空间代价到时间代价

本节不将半墙校正或扣旧投影移入空间差。对原时零 G 取 \(s=P,\ p=\) x 动量。按[三动量锥](../mirror-state/SPECTRUM.md)，\(s|1-e^{ip}|^2\le(1-s)^2\)。\(b\ge1\) 时
\[
 (1-s^b)^{-1}\le1+\frac{s}{b(1-s)}
              \le1+\frac1{b|1-e^{ip}|}.
\]
在 \(s=1\) 处各差为零，按伪逆处理。写 \(r_i=h+t_i\)，则 \(|\sin(r_ip)|^2\le r_i|1-e^{ip}|\)。把 1 的贡献保留为原 J，余项才用系数 Cauchy，得
\[
 G^*(1-P^b)^\dagger G\preceq J+\frac{\|Y\|^2}{b}\Big(\sum_i r_i\Big)I=:J_b,
 \qquad W^*(1-P^b)W\succeq E J_b^{-1} E^* .                           \tag{11}
\]
这里伪逆的二次型按逆平方根定义。可用 \(\|Y\|\le C(1+\sqrt{1+3\beta})\)。保留实际 \(c^*Jc\) 后，单把 \(g=Gc\) 对每个首一 Ritz 方向的时间损失份额至少 \(1/(B_0^2 c^*J_b c)\)。整表另有 \(\lambda/[32\beta^2\|J_b\|]\)，用同系数配对和 (8) 即得。入口 [spatial.py](spatial.py) 同时核对角平均、价格、顶点与抵消例。无论哪项，都未给指定物理极限的正余量。
