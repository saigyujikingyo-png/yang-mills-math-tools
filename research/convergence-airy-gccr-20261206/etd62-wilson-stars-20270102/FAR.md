# FR · 双薄壳分解和可吸收的远场平方和

**PROVED-DRAFT。** 在 [EX2–3](../etd61-wilson-response-20270102/EXTEND.md) 的普通周期 Wilson 场上，把所有远块同时控制归结为**各个盒的信号线性组合在给出本盒薄壳后多解释的方差比例**。只要从某个固定尺度起，这个比例有一个沿加倍尺度可和的上界，远部分就能吸收。允许违反，代价按超限部分的平方求和。无需对每个远键分别取上界。目标轨道的远层比例仍 **OPEN**。原始近场无权费用在 [NR](NEAR.md) 的参数范围已知发散，应优先用 FR6–7。FR5 给可验证的强耦合范围。FR6–7 直接保留响应方向，给定总信息界后近场至多损失一个对数，不要求原始谱尾有界。

## FR1 · 带源的真实四维薄壳

$L=4h$，偶 $h\ge4$，$m=3L^3$。切口跨时间 0、1，$z=\sqrt t U_t$，$0<t\le(1+1/h)\beta$。以下在每个 z 下进行，记 $S=t\operatorname{Cov}(Y|z)$。保留全部四维场，不先积分出带非局部有效势的单片。

在每个空间点沿时间线，将除 $h/2\to h/2+1$ 外所有时间键固定为单位。以时间 0 为根，固定原树变量后对其他各键作左右乘 Haar 换元，留一条完整 holonomy，不约束其值。这同时实现 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 的共同标架，额外共同旋转由根处规范不变性吸收。切口的信号正是时层 0、1 两根空间键之和。给定 z 后，额外权重为
$$
 \exp\left(\sum_e z_e\cdot(x_e+y_e)-t x_e\cdot y_e\right)
$$
乘与场无关的因子，故切口耦合改成 $\beta-t$，符号不限。余下各空间面及时间面仍取原 Wilson 作用。

空间盒 A 按基点收纳三个正向空间键，$Y_A$ 是这些键的信号向量。对每个空间键用其四维基点到 $A\times\{0,1\}$ 的周期最大坐标距离分层。厚度一的第 r 层空间键全体记 $H_A(r)$，$1\le r\le h/2-1$。每个空间面各键的层号相差至多 1。时间面也如此。未固定的时间键只接触层号至少 $h/2-1$ 的空间键。因此给定 z 和 $H_A(r)$ 后，内层与所有外部自由变量独立，内层核只读内部及壳的局部数据。定义
$$
 F_A=E[Y_A|z,H_A(r)],\qquad D_A=t\operatorname{Cov}(F_A|z)\preceq S_{AA}.
$$
这里借鉴 [Montanari–Semerjian 的点对集合关联](https://arxiv.org/pdf/cond-mat/0603018)，外部按给定 z 的正确条件边缘抽取。只测一条平均边界或将外部固定为单位场都不能替代它。

若两盒基点集周期距离 $d(A,B)>4r$，则
$$
 S_{AB}=t\operatorname{Cov}(F_A,F_B|z),\qquad
 \begin{pmatrix}D_A&S_{AB}\\S_{BA}&D_B\end{pmatrix}\succeq0 . \tag{FR1}
$$
先给定 A 壳及其外部，把 $Y_A$ 换为 $F_A$。它在 B 壳外，再同样换掉 $Y_B$。两壳可以高度相关。整个步骤未使用另一道远端观测。

## FR2 · 多尺度块按照奇异值截断

用 [Hackbusch 的分层矩阵分块](https://dml.cz/bitstream/handle/10338.dmlcz/700313/Equadiff_10-2001-1_12.pdf#page=9)，此处不假设低秩逼近。在 $[0,L)^3$ 按原点对齐的二进盒递归平分并截在边界，根边为最小的不小于 L 的二次幂。盒对从根开始，同层边长 r 时若 $d(A,B)>4r$，整块停止并列为远对。否则两边同时分裂，至固定二次幂 $r_0\ge1$ 时剩余对列为近对。空盒省去。可设 $r_0\le L$。距离一律用环面。远对存在即有 $4r<L/2$，FR1 可用。

所有**有序**块 $A\times B$ 在矩阵中不交，覆盖全部坐标。每层每盒至多 $d_*=32^3$ 个伙伴。事实上父对未停止，父盒距离至多 $8r$，故从 A 某个固定点出发，B 全在半径 $12r$ 内。每轴长度至多 $24r+1$ 的区间跨周期至多拆两段（超过全轴时直接取全轴），所遇 r 格至多 32 个，末端截短也计入。近对同理。实际可用每层真实最大度 $d_r$ 和近对最大度 $d_N$。

写 $P_b(X)=\operatorname{Tr}(X-bI)_+^2$（自伴矩阵）。设 $N$ 为保留近对、余处置零的原 S。其近场开支记 $P_{K_0}(N)$。各远层固定 $a_r\ge0$。FR1 对 $S_{AB}$ 第 i 对奇异向量 $u_i,v_i$ 给出
$$
 \sigma_i\le\tfrac12(u_i^\top D_Au_i+v_i^\top D_Bv_i).
$$
凸函数 $(x-a_r)_+^2$ 先在两端用 Jensen，再在各端本征展开中用 Jensen。奇异向量组正交，故
$$
 \sum_i(\sigma_i-a_r)_+^2\le\tfrac12(P_{a_r}(D_A)+P_{a_r}(D_B)). \tag{FR2}
$$
逐块把奇异值截到 $a_r$，对称位置取转置。该层截后矩阵的算子范数至多 $d_r a_r$，因每行每列的块范数和均受此界。其余误差支持彼此不交，故平方直接相加。近矩阵另将本征值上截到 $K_0$，其误差可能越出近场，用一次三角不等式。由 [EX3](../etd61-wilson-response-20270102/EXTEND.md)，$K\ge K_0+\sum_r d_r a_r$ 时
$$
 \boxed{\sqrt{P_K(S)}
 \le \sqrt{P_{K_0}(N)}+
 \left(\sum_r d_r\sum_{A\text{ at }r} P_{a_r}(D_A)\right)^{1/2}.} \tag{FR3}
$$
若要保持近场稀疏，可替用任意支持在近块且不超过 $K_0 I$ 的对称近似，首项改为相应 Frobenius 误差，并可在右边取两项的平方和开根。给定 $t,z$ 的结论也能取整个积分的 $L^2$ 范数。

## FR3 · 归一化壳增益可收回到左侧

直接要求总开支小有体积损失。采用[最大相关的方差比观点](https://arxiv.org/abs/1304.6133)，只对 $Y_A$ 的线性组合做检验。给每个远层固定 $0\le q_r\le1$，
$$
 E_A=(D_A-q_r S_{AA})_+,\quad
 Q=\sum_r d_r q_r,\quad Q_2=\left(\sum_r d_r q_r^2\right)^{1/2}.
$$
若 $Q\le Q_*<1$，则 $Q_2\le Q$。取 $K=K_0/(1-Q_*)$ 和 $a_r=Kq_r$。有
$$
 \sqrt{P_{a_r}(D_A)}\le q_r\sqrt{P_K(S_{AA})}+\|E_A\|_F,\quad
 \sum_{A\text{ at }r}P_K(S_{AA})\le P_K(S).
$$
第一式用 $D_A\preceq q_r S_{AA}+E_A$ 和正部的 Frobenius 范数对 Loewner 序单调，也可按正半定单位球上的对偶上确界直接证明。第二式沿各主块的正交本征向量在全片矩阵上用凸性。这允许同一层保留所有盒，不付盒数。代回 FR3 并用三角不等式吸收，
$$
 \boxed{(1-Q_2)\sqrt{P_K(S)}\le
 \sqrt{P_{K_0}(N)}+\left(\sum_r d_r\sum_A\|E_A\|_F^2\right)^{1/2}.} \tag{FR4}
$$

若 $D_A\preceq q_r S_{AA}$，则误差为零。这只要求每个线性组合给出壳后额外解释的方差占比至多 $q_r$，允许观测后存在精确零空间。任意 $q_r\le C r^{-\delta}$，$\delta>0$，沿二进尺度就可和，增大**固定** $r_0$ 即可使 Q 小于 1。对固定尺度不成功时必须另付近场。可把超过 $r_0$ 的若干层单独给阈值而不吸收。若只有平均结果，对 FR4 两边按 $d\mathbb P(z|t)\,dv/v^2$ 取二范数，$t=v\beta$，$c\le v\le1+1/h$。近场及超限总开支有一致界即可经 EX2 控制闭区间。不能仅凭平均方差比将 $E_A$ 置零。

**分环检验。** 固定 $A,z$ 及方向 l，$f_0=l^\top(Y_A-E[Y_A|z])$，$f_j=E[f_0|z,H_A(2^{j-1})]$。空间局域性给 $f_{j+1}=E[f_j|z,H_A(2^j)]$，层号只取到 r。若逐环能证 $\|f_{j+1}\|_{2,z}^2\le\theta\|f_j\|_{2,z}^2$，$0<\theta<1$ 对传来的这一族方向一致，则 $q_r\le\theta^{\log_2 r}$，第一步只用不增。即使环的横向面积很大，也无须估计两环全部函数的最大相关。该收缩在目标轨道上尚无证明。

## FR4 · 只用单键壳增益的远截断

对 $e\in A$ 令 $p_e=t\operatorname{tr}\operatorname{Cov}((F_A)_e|z)$，则 $P_0(D_A)\le(\sum_{e\in A}p_e)^2\le3r^3\sum_{e\in A}p_e^2$。若在上述积分测度下 $\|p_e\|_2\le C r^{-p}$，$p>3/2$，给 $r\ge R$ 的所有远层取阈值零，FR2 给
$$
 \int\sum_{r\ge R}\sum_{(A,B)\text{ far at }r}\|S_{AB}\|_F^2
 \le3d_* C^2 m\sum_{r\ge R}r^{3-2p}
 =O(mR^{3-2p}).
$$
距离大于 $12R$ 的块全含在内（$R\ge r_0$）。例如 $p=4$ 时，取 $R\asymp m^{1/5}$ 即控制最远部分。这里 p 是**方差增益**的衰减指数。未证指数 4。比 FR3 更直接的零阈值版本仍需处理增长到 R 的中短尺度。

## FR5 · 真实带源 Wilson 场的一个可证区间

用 [Bhattacharjee 等 v4，Theorem 125](https://hexagonmath.org/pdf/2610.00341v4#page=64) 中单键 $\nu_b(dx)\propto e^{b\cdot x}dx$ 对弦距的 $W_1$ Lipschitz 常数 $\kappa=1/4$。这里需要全部外场，不能只用 [SG3](../etd59-wilson-thermal-20270102/STRONG.md) 的有限球复算。若不用外部锐界，取 $\kappa=1/2$ 也可由下述说明独立得到。

在 FR1 的壳内部，任一空间键的条件外场由四个空间面各三伙伴与两个时间面各一伙伴组成，计重共 14。因 $|\beta-t|\le\beta$，每伙伴的弦距变化贡献至多 $\beta$ 倍其弦距。源 z 在边界比较时不变。两任意壳条件下，取最小化全内层弦距和的耦合。逐键重新以最优单键耦合替换，最小性给每键期望距离至多邻居期望距离的加权和，权重行和至多 $\alpha=14\kappa\beta$。由初始距离至多 2 和到壳至少 r 步，迭代得中心每键至多 $2\alpha^r$。所以 $F_A$ 的单键振幅至多 $4\alpha^r$，用两独立壳的平方差的一半，
$$
 \|D_A\|_{\rm op}\le\operatorname{Tr}D_A\le 24 t r^3\alpha^{2r}.
$$
取 $r_0=1$。任一近块范数至多 $12t$，由每基点三根信号各模至多 2 和条件 Cauchy 得。故对 $\beta\le b<2/7$，任意 z 下
$$
 \|S\|_{\rm op}\le \tfrac54 b\left[12d_N+
 24 d_*\sum_{j\ge0}2^{3j}(14\kappa b)^{2\cdot 2^j}\right].
$$
取此固定阈值，EX2 中的谱尾为零。这是给定任意读数的结论。没有将 [JT2](../etd60-wilson-cubes-20270102/JOIN.md) 未给定任意读数的强耦合区间扩大，更不能用于实际弱耦合调参。

独立的较粗版本可只取 $\kappa=1$，即 $b<1/14$，因 1-Lipschitz 函数振幅至多 2、单位线性函数同理，沿外场方向的导数为协方差，绝对值至多 1。进一步，在四维实空间的单位三球面上 $\operatorname{Cov}_{\nu_b}x\preceq I/4$。设 $u=|b|^2$，Haar 积分 $Z(u)=2I_1(\sqrt u)/\sqrt u$，由 [Bessel 零点乘积](https://dlmf.nist.gov/10.21.E15)，$\log Z(u)=\sum_k\log(1+u/j_{1,k}^2)$ 凹，原点斜率 $1/8$。对 b 求 Hessian 即得。因此上述协方差至多 $1/2$，独立于 Theorem 125 的区间可取 $b<1/7$。

[far.py](far.py) 检查非二次幂周期上的不交分块、两面壳条件期望、相对超限吸收和尺度求和。有限模型检查不替代弱耦合输入。

## FR6 · 保留响应方向，避开局部规范星的未加权代价

[NR](NEAR.md) 指出原始谱尾在部分轨道确会发散。因此另给**不需要** $P_K(S)$ 有界的版本。设 W 是 [SP](../etd61-wilson-response-20270102/SPACE.md) 的远端满强度记录，令
$$
 R=t\operatorname{Cov}(E[Y|z,W]|z),\qquad E\operatorname{Tr}R=tM(t).
$$
此节 R 与 SP 的两片交叉协方差不同。按 FR1 固定标架，W 只用距离切口至少 $h/2-1$ 的空间键、留出的时间键、独立的标架与噪声。因此 W 在任一上述壳外（可用壳本身），给定壳和 z 后与内层独立。全方差给出
$$
 R_{AA}\preceq D_A^*=t\operatorname{Cov}(E[Y_A|z,H_A(h/2-1)]|z)\preceq D_A .
$$
最后一步是 FR3 的嵌套条件化。这一处的最外层也可提前停止在 r 和 $h/2-1$ 之间。计算这些量无需 W。它们还可与 SP3 的轨道权对坐标分别取较小的迹上界。

定义 $b_e=\sum_{f:\,(e,f)\text{ 落入近对}}\|S_{ef}\|_{\rm op}$，令
$$
 H=\sum_{(A,B)\text{ 全部终止块}}|\operatorname{Tr}(S_{AB}R_{BA})|.
$$
近对贡献至多 $\sum_e b_e\operatorname{tr}R_{ee}$，因 R 正半定，可写作向量外积的和再用 $2ab\le a^2+b^2$。远对用 FR1 的正块与 R 的向量外积，得
$$
 |\operatorname{Tr}(S_{AB}R_{BA})|\le\tfrac12(\operatorname{Tr}D_A R_{AA}+\operatorname{Tr}D_B R_{BB}).
$$
关键是每层 $\sum_A\operatorname{Tr}S_{AA}R_{AA}\le H$。每个 $A\times A$ 的祖先是对角盒对，不可能提前停止为远对。因此 $A\times A$ 恰由若干完整终止块铺成，对这些块用三角不等式即可，无需矩阵元素同号。

仍取 FR3 的 $q_r,E_A,Q\le Q_*<1$。代入 $D_A\preceq q_r S_{AA}+E_A$ 后，所带的 $QH$ 可吸收。对任意 $k_0\ge0$ 得
$$
 (1-Q_*)\operatorname{Tr}SR\le (1-Q_*)H\le k_0\operatorname{Tr}R+W_0(z,t),
$$
$$
 W_0=\sum_e(b_e-k_0)_+\operatorname{tr}D_{ee}^*
    +\sum_r d_r\sum_{A\text{ at }r}\operatorname{Tr}(E_A D_A^*).
$$
$D_{ee}^*$ 是该键对应的四阶块，可直接对单键基点取最远壳；它仅用于近项，不要求等于某一大盒最远壳的子块。远项也可在 $D_A\preceq q_r S_{AA}+E_A$ 中选更适合方向的正半定余项。

由 [SP3 式 (1)](../etd61-wilson-response-20270102/SPACE.md) 舍去非负项，有 $t^2M'(t)\ge-2E\operatorname{Tr}SR$。仿照 EX2，$K=k_0/(1-Q_*)$，积分得
$$
 \boxed{\sup_{c\beta\le t\le\beta}\beta m g(t)
 \le\left(\frac{1+1/h}{c}\right)^{2K}
 \left[4h\Delta+\frac{2}{1-Q_*}\int_c^{1+1/h} E W_0(z,v\beta)\frac{dv}{v^2}\right].}
$$
此式仅要求**近邻超限与壳增益的同样本乘积**及远层相对失配与较外壳增益的内积。它不要求所有大特征方向都由一次普通去噪压平。若一个局部旋转方向给出很大的 S，但在各个有关线性组合中都不改变壳条件均值，该方向可以没有代价。NR 的事件是否实际给出足够小的壳增益仍要另证。不能将乘积替成无权均值的乘积，也不能用闭环上未加源的相关长度直接代替每层的估计。

## FR7 · 近场不作壳混合假设，最多付一个对数

若 FR6 的近场壳增益仍难处理，可在该项中直接留下真实响应 R。这里采用 [SC1](../etd60-wilson-cubes-20270102/SCORE.md) 的同一噪声表示，改在给定读数后比较二阶矩。固定 $r_0$，每键的近邻键数至多 $D=3d_N r_0^3$，含自身。记 $a_e=\operatorname{tr}S_{ee}$。由 $G_e=U_{t,e}-\sqrt t Y_e$ 得
$$
 a_e\le E[|G_e|^2|z],\quad E e^{a_e/4}\le4,\qquad
 \operatorname{tr}R_{ee}\le a_e\le4 b_e,\qquad
 b_e\le D\max_{f\text{ 近邻}}a_f .
$$
指数矩用四个实高斯分量及条件 Jensen。最后一步由正块的 Cauchy 不等式。令 $u=8D\log(m+1)$，对各 e 有
$$
 E[b_e\operatorname{tr}R_{ee}\mathbf1_{b_e>u}]
 \le 4E[b_e^2\mathbf1_{b_e>u}]
 \le C_D e^{-u/(8D)}
$$
因 $E e^{b_e/(4D)}\le4D$。因此
$$
 (1-Q_*) E\operatorname{Tr}SR
 \le u E\operatorname{Tr}R+C_D+E W_F,
 \qquad W_F=\sum_r d_r\sum_A\operatorname{Tr}(E_A D_A^*).
$$
**不把 u 放入传播指数。** 直接对 $-M'(t)$ 积分再对右侧短区间的端点取平均。记 $R_h=\int_0^\beta M(t)dt$，则
$$
 \int_c^{1+1/h} E\operatorname{Tr}R\,\frac{dv}{v^2}
 =\int_c^{1+1/h}\beta M(v\beta)\frac{dv}{v}
 \le \frac{R_h+4\Delta}{c}.
$$
遂有
$$
 \boxed{\sup_{[c\beta,\beta]}\beta m g
 \le 4h\Delta+\frac{2}{1-Q_*}
 \left[\frac{u(R_h+4\Delta)+C_D}{c}
 +\int_c^{1+1/h} E W_F\,\frac{dv}{v^2}\right].}
$$
在 [JT1](../etd60-wilson-cubes-20270102/JOIN.md) 的定比例跨盒输入下，$h\Delta+R_h=O(1)$。近项于是至多 $O(\log m)$，即使 [NR](NEAR.md) 的未加权正部谱和发散也成立。若远层相对失配的加权积分是 $O(\log m)$（特别是 FR3 的逐层比例界成立时失配为零），则 $g=O(\log(m)/(m\beta))$。仍缺远层输入，消去最后的对数还需更强控制。
