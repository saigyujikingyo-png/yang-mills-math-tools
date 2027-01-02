# TR · 正物理厚度，把整个剩余费用压到一条短圆

**有限格 PROVED-DRAFT。物理弱耦合界 OPEN。** 沿用 [ETD46 的正圆](../etd46-fixed-rectangle-20270101/RECTANGLE.md) 与 [ETD47 的换片](../etd47-swap-projection-20270101/SEAM.md)。这里 $a$ 专指格距。有限空间周期、普通 SU(2) Wilson 作用、共同裸参数与全 Gauss 平均。令 $S_j=(T/\lambda_0)^j$，$\lambda_0$ 为一步物理传递的首根，$\Omega>0$ 为单位首向量，$Z_j=\mathrm{Tr}\,S_j$。切到全片概率 Haar 空间，多余零根不影响正幂。$S_j$ 同时逐点正、自伴、算子非负，参见 [FL-A](FLOCK.md)。$Z$ 已除真空增长，不能换成裸配分函数。

## TR1 · 原律热迹夹逼

取两份独立、时间周长 $2L$ 的真实圆。只保留中片 $v$ 和距它 $\pm k$ 的两片 $x,y$，$1\le k\le L$，交换两份中片。给定两外片，外弧的条件律不看中片，故保留整条外弧不改答案。时间键及两内带其余自由度按原律积分。单份密度为

$$
 p_{k,L}(v,x,y)=S_k(v,x)S_{2L-2k}(x,y)S_k(y,v)/Z_{2L}.
$$

$k=L$ 时 $x=y$，恒等核只计一次。记直配和错配概率密度为 $P,Q$，$A_{k,L}=\int\sqrt{PQ}$，$F_{k,L}=-\log A_{k,L}$。精确边缘 Metropolis 平均接受率 $W=\int\min(P,Q)$ 满足 $A^2/2\le W\le A$（对最小与最大密度开根后用 Cauchy）。两种费用的一致有界性相同。这里没有声称每次实际更新都能达到 W。

$$
 \boxed{\log Z_{2L}\ \le\ F_{k,L}\ \le\
  2\log Z_{2L}+4\log Z_{2k}\ \le\ 6\log Z_{2k}.}
 \tag{1}
$$

证明。加厚时保留记录递减，积分 Cauchy 给亲和非降。对径时
$A_{L,L}=Z_{4L}/Z_{2L}^2\le1/Z_{2L}$，得左端。令 $g_{vw}(x)=\sqrt{S_k(v,x)S_k(w,x)}$。开根后先积两条外弧，得

$$
 Z_{2L}^2 A_{k,L}=\iint\langle g_{vw},S_{2L-2k}g_{vw}\rangle^2\,dv\,dw .
$$

正谱给 $S_{2L-2k}\succeq|\Omega\rangle\langle\Omega|$。写 $\mu(dx)=\Omega(x)^2dx$，
$D(v,x)=S_k(v,x)/(\Omega(v)\Omega(x))$，两侧相对 $\mu$ 都归一。于是右端至少为 $\mathbb E_{\mu^2} C^4$，其中
$C(v,w)=\int\sqrt{D(v,x)D(w,x)}\,d\mu(x)$。
对每列，Hölder 给 $1=\mathbb E_v D\le(\mathbb E_v\sqrt D)^{2/3}(\mathbb E_v D^2)^{1/3}$，故

$$
 \mathbb E C=\mathbb E_x(\mathbb E_v\sqrt D)^2
 \ge\mathbb E_x\frac1{\mathbb E_v D^2}
 \ge\frac1{\mathbb E D^2}=\frac1{Z_{2k}}.
$$

最后用 Jensen 和 $Z_{2L}\le Z_{2k}$。没有给行密度加点态下界，亦未投掉真空以外的真实扇区来定义新模型。

**去掉真空读数。** 同一空间盒换成周长 $2b$ 的圆，$b\le k$。记 $D_b^*=-\log A_{b,b}$。由 $1\le Z_{4b}\le Z_{2b}$，

$$
 \log Z_{2b}\le D_b^*\le2\log Z_{2b},\qquad
 F_{k,L}\le6 D_b^* . \tag{2}
$$

因此只要一个固定正物理长度 $ba$ 上有一致短圆界，便同时支付所有 $L\ge k\ge b$ 的剩余费用。对**所有**正物理长度要求有界时，和要求所有正物理时长的归一热迹有界等价（取对径，必要时稍缩短 b 处理取整）。单个长圆的逆命题不成立，见 [NX1](TESTS.md)。轴长随空间体积改变时上界也会变。要排除 [AX0](../etd46-fixed-rectangle-20270101/RECTANGLE.md) 的线性分支仍须另付长度增长率。

**已闭合的 Wilson 对照。** 由 [WG2–3](../etd47-swap-projection-20270101/axis47.md)，固定 $0<\beta<\sqrt{12}/14$ 取其中 $q<1$，$k\ge2$，

$$
 0\le F_{k,L}\le12\log\cosh(6\beta V_s q^{k-1})
 \le 6(6\beta V_s q^{k-1})^2 .
$$

固定物理空间盒 $V_s=O(a^{-3})$，$ka\to d>0$ 时费用趋零，对 $L\ge k$ 一致。这里只是固定裸强耦合的平凡极限。$\beta=2.299188$ 与目标 $\beta(a)$ 均不能用这个常数。

## TR2 · 可直接从样本读取的正下端

在 $2b$ 圆上取对径两片 $X,Y$，单份密度 $p=S_b^2/Z_{2b}$（这里是逐点平方）。两份独立，交换 Y。按 X 的有限标签划成 N 类，质量 $p_i$，两 X 同属 i 时的条件亲和为 $\chi_i$。令 $e=\sum_i p_i(1-\chi_i)$。则

$$
 A_{b,b}\ge H=\sum_i p_i^2\chi_i\ge (1-e)^2/N.
$$

第一步仅保留同类，第二步用 Cauchy 和 $0\le\chi_i\le1$。**只要一个类的 $p_i^2\chi_i$ 有一致正下端就够。** [PA1](../etd47-swap-projection-20270101/PATH.md) 的正反配对路径读数乘同类指示仍给 H 下界，因为指示对交换 Y 不变，路径边缘化可逐纤维使用 Cauchy。若逐类有 $h_i\le p_i^2\chi_i$，则 $e\le1-\sum_{p_i>0}h_i/p_i$。误差分析时用质量上界作分母，稀类可整类按质量付费。所有下界针对期望，须单独处理平衡、配对和统计误差。细分会让碰撞率变小，不需要让 H 随细分保持正数。[CE1–3](CELLS.md) 说明如何转到收敛。

## TR3 · 不换场也能攻，转成两个温度的面元差

令 $\mathcal Z_j(u)$ 为原始概率 Haar 配分，指数为 $u\sum_p f_p$，$f_p=\operatorname{ReTr}(U_p)/2$。$P_j(u)$ 为全部 $6jV_s$ 个面元的总体平均。固定**格数**与空间形状做积分。由真空及所有逐格常数抵消，

$$
 D_b^*=2\log\mathcal Z_{2b}-\log\mathcal Z_{4b}
 =24b V_s\int_0^{\beta(a)}(P_{2b}(u)-P_{4b}(u))\,du .
$$

所以对固定盒只需**带符号积分**为 $O((bV_s)^{-1})=O(a^4)$。这对同厚度的对径费用也是必要条件。不能给积分每个点武断定号。固定强耦合起点 $u_0$ 以下已由 WG 支付。到终点的整个区间随格距变，哪怕在末端看到四次衰减也不够。

**严格积分余量。** 各 P 的导数为总面元和的方差除以面数，因此两个 P 均非降。用分点 $u_i$ 上两组同时覆盖的均值区间 $[l_j^i,h_j^i]$，第 i 段积分上下界为

$$
 (u_{i+1}-u_i)\,[l_{2b}^i-h_{4b}^{i+1},\ h_{2b}^{i+1}-l_{4b}^i].
$$

若确知节点，最大网宽 h 带来的总宽至多 $4h$，须再乘 $24bV_s$。因此朴素积分会很贵。正负差抵消的误差、链相关和格距外推都须明报。[checks.py](checks.py) 以独立正谱二态模型验证归一及上下求积，未读入生产组态。

**方法定位。** [ETD45](../etd45-six-bridges-20270101/README.md) 的正谱分离在此只用真空一根做下界，所有激发态仍进入热迹。[正系数热和的对照，`2](https://hexagonmath.org/pdf/2611.00174v1#page=8) 依赖的模关系没有移植。平方根循环参照 [Cullina 等](https://arxiv.org/pdf/1805.03829#page=2)。对 [202611.1282 v3](https://www.preprints.org/manuscript/202611.1282/v3) 仅核对摘要，未借用其定理。

TR3 的温度减半思路见 [有限温度压力差公式 (2.2)](https://arxiv.org/pdf/0710.4197#page=2)。这里直接在有限盒核对真空项和面元数，用一次温差支付对径检验。无需在无限序列上重建绝对压力。
