# DL · 一次有限盒检验控制所有更大的正周期立方盒

**PROVED-DRAFT，有限格定理与有条件的物理推论。** 普通四维各向同性 SU(2) Wilson，概率 Haar，完整 Gauss 积分，所有电通量和重数保留。同一截止使用相同裸参数、相同每点归一，无扭转。沿用 [ETD53 CB1–2](../etd53-wilson-local-rank-20270102/CUBE.md) 的各轴正传递。这里不需要压力的无限体积极限、U1–3、先验正间隙或逐档空间放大率假设。

**文献定位。** 时间加倍的不等式与 [OpenAI Haldane 稿的概率平方引理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex#L23-L55) 相同。多轴方法见 [Grover](https://arxiv.org/abs/2611.07400)，[总纯度递推](https://rstation.ai/problems/yang_mills/papers/4) 与 [Francescato 的三维末方向递推，Lemmas 3.1–3.2](https://hexagonmath.org/pdf/2612.00919v1#page=7)。这里把后者写成四维末方向标量的压力公式，给可复算阈值，接回本项目实际限序和 [不受长宽比限制的空间谱](RECTANGLE.md)。未作首创性判断。

## DL0 · 先看输入与结论

时间 t、三维空间 L，令 $B(t;L)=2\log Z(t,L)-\log Z(2t,L)$，$E_1(y)=-\log(\lambda_1/\lambda_0)$ 对应空间 $y^3$，按重数只去一个首根。记
$$
 A_j=B(j;(2j)^3),\qquad C_j=16\log Z(j^4)-\log Z((2j)^4).
$$
$A_j$ 等于时间 j 热态的二阶 Rényi 熵。下文给出通用充分阈值 $b=23/1000$，递推的临界值约 0.02322924。若在任一整数 $j\ge4$ 有 $A_j\le b e^{-\eta}$，$\eta>0$，则
$$
 \boxed{\quad E_1(y)\ge \eta/j\quad\text{对每个整数 }y\ge2j.\quad} \tag{DL0}
$$
所有更大立方差也指数衰减。只知道 $C_j$ 时可用 $A_j\le C_j$。这是充分判据，特定阈值不声称最优。满足输入的是某套参数下的谱，不能把单个格距上的数据代入所有加细层。

## DL1 · 同一截面上的时间加倍

写 $p_i=\lambda_i^t/\sum\lambda_i^t$，所有正根按副本列出，$P=\sum p_i^2=e^{-B}$。时间加倍后概率为 $p_i^2/P$。由非负性
$$
 P^2-\sum p_i^4=2\sum_{i<k}(p_i p_k)^2
 \le 2\left(\sum_{i<k}p_i p_k\right)^2=(1-P)^2/2 .
$$
故对 $0\le B\le\log 2$，
$$
 B(2t;L)\le f(B),\qquad f(v)=-\log[1-(e^v-1)^2/2]. \tag{DL1}
$$
至多两个正根时取等。二阶与四阶幂和极值的对照见 [Sakai–Iwata, Theorem 2](https://arxiv.org/pdf/1605.00019#page=24)。这里已直接证明可数谱所需情形。$f(v)/v^2$ 严格递增，分开看 $(e^v-1)/v$ 与 $-\log(1-w)/w$ 的正系数级数即可。

## DL2 · 怎样支付三个空间方向的扩张

令 $\pi(t,L)=\log Z(t,L)/(tV)$，V 为 L 的点数。固定另三边时
$\pi(t,L)=\log\lambda_0/V+F_L(t)/(tV)$，
$F_L(t)=\log\sum_i(\lambda_i/\lambda_0)^t$ 非负非增。因此 $\pi$ 沿任一轴非增。利用轴置换即可比较不同长方盒，不要求各盒有相同的真空首根。

取 $L_k=((4j)^k,(2j)^{3-k})$ 表示 k 根空间边为 $4j$，其余为 $2j$，$V_k=2^k(2j)^3$。定义
$$
 Y_k=B(2j;L_k),\qquad
 H_k=2jV_k[\pi(j,L_0)-\pi(2j,L_k)].
$$
三个事实把空间增量带回已经处理过的截面。
$$
 \begin{aligned}
 H_0 &= A_j,\\
 B(j;L_k)&=2jV_k[\pi(j,L_k)-\pi(2j,L_k)]\le H_k,\\
 H_{k+1}-2H_k&=4jV_k[\pi(2j,L_k)-\pi(2j,L_{k+1})]=Y_k\quad(k<3).
 \end{aligned} \tag{DL2}
$$
最后一行把一条尚未加倍的空间边与时间轴互换。两条边在较短盒中均为 $2j$，空间点数乘二和压力分母必须同时保留。**先以时间 j 读目标空间的热迹，再在这一个空间截面上加倍时间。** 只对相同截面使用 DL1。

取 $h_0=x$，$h_{k+1}=2h_k+f(h_k)$。只要 $h_3(x)\le\log2$，由 DL1–2 依次得到 $Y_k\le f(h_k(A_j))$，于是
$$
 \boxed{\quad A_{2j}\le\Phi(A_j),\quad C_{2j}\le\Psi(A_j),\qquad
 \Phi(x)=f(h_3(x)),\qquad
 \Psi(x)=\sum_{k=0}^3 2^{3-k} f(h_k(x)).\quad} \tag{DL3}
$$
因为 $Y_3=A_{2j}$，$8Y_0+4Y_1+2Y_2+Y_3=C_{2j}$。这里不能把 $C_{2j}$ 与 $A_{2j}$ 混用。只需要后者进入下一档。小 x 时 $\Phi(x)=32x^2+O(x^3)$，$\Psi(x)=60x^2+O(x^3)$。

## DL3 · 严格余量与所有格数

$h_k(x)/x$ 非减，故 $\Phi(x)/x^2$ 和 $\Psi(x)/x^2$ 非减。[dilation.py](dilation.py) 用有理向外端点验证
$$
 h_3(b)<1/4,\qquad \Phi(b)<b,\qquad \Psi(b)<1/20,\qquad b=23/1000.
$$
同一程序将 $\Phi(x)=x$ 的非零根夹在 0.02322923 与 0.02322925 之间，唯一性来自 $\Phi(x)/x$ 严格递增，限于 $h_3(x)\le\log2$。可将 b 提高到该根，$\Psi$ 在上述右端仍小于 $1/20$。

令 $r_d=2^d j$。若 $A_j\le b e^{-\eta}$，由 DL3 迭代，
$$
 A_{r_d}\le b e^{-\eta 2^d},\qquad
 C_{r_d}\le (1/20)e^{-\eta 2^d}\quad(d\ge1). \tag{DL4}
$$
对任意整数 $y\ge2j$，选 $r=r_d\le y<2r$。只读 $y^3$ 空间在较早时间 r 的迹。由 $F\le B$ 及逐轴压力单调，
$$
 \tfrac12 e^{-r E_1(y)}\le F_{y^3}(r)\le B(r;y^3)
 \le 2 r y^3[\pi(r^4)-\pi((2r)^4)]\le C_r.
$$
其中 $\log(1+u)\ge u/2$ 对 $0\le u\le1$ 成立。由此得 $E_1(y)\ge \eta/j+(\log 10)/r$。要点是除以 r，保留每格的指数率。若没有第二个正根，取间隙无穷大。

还可在全部整数边上保留同一衰减率。对任意空间三边均落在 $[y,2y]$ 的 L，时间仍取 r，
$$
 F_L(r)\le2rV[\pi(r^4)-\pi((4r)^4)]
 \le 8 C_r+\tfrac12 C_{2r}\le(17/40)e^{-\eta r/j}.
$$
因 $e^v-1\le2v$ 在 $0\le v\le17/40$，对 $s=y/r\ge1$ 用非负和的幂不等式，
$$
 F_L(y)\le\sum_{i>0} e^{-y E_i(L)}
 \le(e^{F_L(r)}-1)^s\le(17/20)^s e^{-\eta y/j}.
$$
逐轴加倍 y，把四项 $B(y;L)\le2F_L(y)$ 按 $8,4,2,1$ 相加即得 $C_y\le30 e^{-\eta y/j}$。所有中间盒只涉及同一作用下的实际正迹。

## DL4 · 物理极限与反向约束

令 $n=1/a_N$，$j_N=\lfloor nR_0\rfloor$。若
$$
 A^+(R_0)=\limsup_N A^N_{j_N}< b,
$$
则对每个 $0<\eta<\log[b/A^+(R_0)]$ 取充分细的 N，DL0、DL4 可同时用于任意 $y\ge2j_N$。因 $\lfloor nR\rfloor\ge2\lfloor nR_0\rfloor$ 对 $R\ge2R_0$ 成立，先加细后扩盒给
$$
 C^+(R)\le30 e^{-\eta R/R_0},\qquad
 m_*=\liminf_{R\to\infty}\liminf_N nE_1^N(\lfloor nR\rfloor)
 \ge \frac{\log[b/A^+(R_0)]}{R_0}.
$$
零上端按任意有限 $\eta$ 解释。亦可直接从格距依赖的起点 $j_N/n\to R_0$ 出发，对 $R>2R_0$ 使用。没有交换加细和体积极限，没有要求每个截止的 $\beta$ 相同。若还接受 [ETD55 IR](../etd55-wilson-local-transplant-20270102/RATE.md) 所需的固定物理边有界性，则三个红外率均等于 $m_*$。

以下三个命题等价，第一条不含 $m_*$ 的先验下界。

1. 某个 $R_0>0$ 有 $A^+(R_0)<b$。
2. $C^+(R)$ 在全部充分大的物理边上以严格正率指数衰减。
3. $\liminf_{R\to\infty} C^+(R)=0$。

第一条推出第二条如上。第二条推出第三条，第三条由 $A_j\le C_j$ 推回第一条。因此，若 $m_*=0$，每个固定物理边均须 $C^+(R)\ge A^+(R)\ge b$。这比亚线性更有区分力。若对每个固定物理边有界，将本节与 [GA](AUDIT.md) 合用，得到
$$
 m_*>0\ \ \text{且}\ \ \liminf_{R\to\infty}C^+(R)/R=0
 \quad\Longrightarrow\quad \text{存在通过检验的起点}.
$$
未证明存在这样的 Wilson 起点，也未识别连续无限体积的物理真空空间。正的有限体积全谱下界可以控制周期态的时间聚类，仍需构造、非平凡性、极限态与稠密场等独立输入。

## DL5 · 反例如何被挡住

* 两个等权根使 $B=\log 2$ 永不变小。只看单一局域探针而扔掉一份慢模会假通过。反射扭转、有符号迹、只挑某个中心扇区、每盒独立调参，均不能无偿套用 DL2。
* [CO1](CONTROL.md) 的局域方向模型有 $A_j=2\log(d^j+3d^{2j})-\log(4d^{2j})$，不通过。它说明有隙并不自动给出小起点。
* 同 [IR5](../etd55-wilson-local-transplant-20270102/RATE.md) 的无质量光子非零振子对照，时间 R、空间 $2R$，仅保留一个最小动量模的前两级，$B\ge2\log(1+e^{-\pi})-\log(1+e^{-2\pi})>b$。完整振子的 B 更大。大质量自由标量同形状的热权由 $e^{-(mR+\pi|\mathbf k|)/2}$ 支配求和，故有足够小的起点。前者不含紧 U(1) 的全部零模和通量，后者输入了质量。
* 只要求测量两种周期长度不代表数值精度自动够用。$e^{-A_j}=Z((2j)^4)/Z(j,(2j)^3)^2$。一个充分的纯有理条件是此比值下端大于 $1/(1+b)$。实际程序用更紧的有理对数上界。

## DL6 · 有理检查与复算接口

令 $u=e^{-x}$。则 $e^{-f(x)}=1-(1/u-1)^2/2$，从 $h_i$ 到 $h_{i+1}$ 在此坐标下恰为 $u\mapsto (u^2+2u-1)/2$。因此 $e^{-h_3}=2[(1+u)/2]^8-1$，$e^{-\Psi}=e^{-h_4}/u^{16}$。两种代价函数递增，指数后的量随 u 非减。程序仅在起点用交错级数夹 $e^{-x}$，后续是有理算术。

运行 `python3 -I -B dilation.py data.json`。可用以下**合成**输入验证管线。

```json
{
  "common_action_id": "synthetic-fixed-action",
  "joint_enclosure": true,
  "j": 4,
  "space": [8,8,8],
  "quantity": "purity",
  "bounds": ["0.978","1"]
}
```

也可用 A 的直接界，或用 logZ 的两个联合区间，后者 bounds 以时间 j、2j 的十进制字符串为键。数值只能填整数、十进制字符串或分数字符串。若由纯度下界 l 计算，则对 $-\log l$ 保留 16 项，余项至多 $(1-l)^{17}/(17l)$。A 上端 a 小于 b 时，取 $\eta=2(b-a)/(b+a)$，它不超过 $\log(b/a)$，零上端时仍有效。此检查依赖输入正确，不能认证统计覆盖、作用标识、物理格距或无穷加细序列。未过只表示无判定。

**ETD57 输入勘误。** [最初的实现](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2bc312e58b6ca98f6c34045a874341e85dfb4039/research/convergence-airy-gccr-20261206/etd56-wilson-dilation-20270102/dilation.py) 可把字符串或字典误读成两端点，重复键也可能覆盖原值。现按上述六字段严格读取，区间须为二元 JSON 数组，拒绝重复键、浮点字面值、零分母、非有限数、纯度上端为零及多余字段。原有记录若含此类输入应废弃并回查来源。阈值与有效区间的估计未改。另见 [独立检查](../etd57-wilson-audit-20270102/STRESS.md)。
