# AF · 同一裸参数，两个真实周期上的对径片重叠

**PROVED-DRAFT。** 固定空间截面和裸作用，令时间周长依次加倍。每一档只需比较周长 n 与 3n 上各一对对径片的联合分布。完整立方差要付无折扣的和，GT1 的热迹斜率只付几何折扣的和。后者有显式的对数档数截断。没有证明弱耦合轨道上这些和满足目标界。

## AF1 · 单一重叠量控制相邻纯度损失

[OpenAI Haldane 的概率平方引理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex#L23-L55)和 [DL1](../etd56-wilson-dilation-20270102/DILATION.md) 从高纯度向更冷的方向迭代。这里从相邻两档的损失反推第一档，不预设高纯度。记 $P=T/\lambda_0$ 为物理正传递，$Z_n=\operatorname{Tr}P^n,\ F_n=\log Z_n,\ B_n=2F_n-F_{2n}$。空间三维截面有 V 个点。时间 n 为不小于 4 的偶数。全程正周期，概率 Haar，保留全部 Gauss 迹与重数。

圆周 n 上对径片联合密度 $p_n(x,y)=P^{n/2}(x,y)^2/Z_n$。对同一空间格上的两圆定义
$$
 q_n=\int\sqrt{p_n p_{3n}},\qquad
 a_n=-2\log q_n=F_n-2F_{2n}+F_{3n}.
$$
由半群乘法和核逐点非负即得。这把[热态保真度的配分比，式 (4)](https://arxiv.org/pdf/0806.4633#page=4)直接实现为普通 Wilson 概率分布的亲和度。时间不同，裸参数相同。分子分母中真空首根及任何逐点归一相消。与 [SD1](../etd56-wilson-dilation-20270102/SEED.md) 同一圆上固定不同端片的条件比较有别。

正谱保证 F 在整数上凸。写 $b_n=F_{2n}-2F_{3n}+F_{4n}$，则
$$
 B_n-B_{2n}=2a_n+b_n,\qquad 0\le b_n\le a_{2n}.
$$
后一式从 $a_{2n}-b_n=2F_{3n}-3F_{4n}+F_{6n}\ge0$ 得到，故可省去第二种重叠测量。首根简单，$F_n\to0$，由望远镜对 $n_j=2^j s$ 有
$$
 \boxed{2\sum_{j\ge0}a_{n_j}\le B_s\le 3\sum_{j\ge0}a_{n_j}-a_s.} \tag{AF1}
$$
未归一的真空常数完全消失。[ETD60 立方分解](../etd60-wilson-cubes-20270102/CUBE.md) 的四个空间截面 $L_k=((2s)^k,s^{3-k})$ 上各自求和，令 $Q_s=\sum_{k=0}^3 2^{3-k}\sum_{j\ge0}a_{n_j}(L_k)$，即有
$$
 2Q_s\le C_s=16\log Z(s^4)-\log Z((2s)^4)\le3Q_s .
$$
中间 Z 用原始四维配分。故同裸参数 $C_s=O(1)$ 与 $Q_s=O(1)$ **等价**。若只需 [DL0](../etd56-wilson-dilation-20270102/DILATION.md) 的起点，单独对 $k=3$ 要求 $3\sum a_{n_j}-a_s\le0.023e^{-\eta}$ 即足够，但尚未得到这样的数值界。

## AF2 · 局部检验必须按两种历史的共同权重加总

对径片的所有键按同一顺序读出。给前缀 H，写两种下一键的条件密度为 $r_i,v_i$，两前缀密度为 $p_{<i},q_{<i}$。由逐键积分，
$$
 1-q_n=\sum_i\int\sqrt{p_{<i}q_{<i}}\left(1-\int\sqrt{r_i v_i}\right)dH .
$$
这是 [ETD58 条件亲和度](../etd58-wilson-information-20270102/LOSS.md) 的跨圆版本。前缀权可用两种实际前缀概率的算术平均上界。若 $\inf q_n\ge q_*>0$，则 $2(1-q_n)\le a_n\le2(1-q_n)/q_*$。反之 AF1 的一致界本身给出这样的下界。若单独证明每个截面的总损失 $\sum_j(1-q_{n_j})\le d<1$，可取 $q_*=1-d$。仅一档 $q_n\downarrow0$ 也能使对数费用失控，不能只看总损失有限。用压缩观测替代两片会使亲和度增大，只给下界方向。

## AF3 · 端点斜率只需短得多的档数

对目标空间盒 $L=4h$，取 $s=2\lfloor h/4\rfloor,\ h\ge8$ 偶。此处 s 不是 GT 的终点。令 $D_n=F_n-F_{2n}$。恒等式 $2D_n-D_{2n}=B_n-B_{2n}$ 与 AF1 给
$$
 \sum_{j=0}^{J-1}2^{-j} a_{n_j}
 \le D_s
 \le 2\sum_{j=0}^{J}2^{-j}a_{n_j}+2^{-J}F_2 .
$$
这里最后一项由 $0\le D_{n_J}\le F_2$，没有删掉冷端。离散凸性给
$$
 \boxed{\frac1h\sum_{j\ge0}2^{-j}a_{2^jh}\le D_h/h\le
 \Delta=F_{h-1}-F_h\le D_s/s .} \tag{AF3}
$$
对 SU(2) Wilson，按 $e^{-\beta\sum(1-\operatorname{ReTr}/2)}$ 约定，归一前一步 T 的核在 $[l,1]$，$l=e^{-12\beta V}$。因为一步含 $3V$ 张时间面和两半共 $3V$ 张空间面。故 $\lambda_0\ge l,\ F_2\le24\beta V$。取
$J=\lceil\log_2(1+24\beta V)\rceil$，末项至多一。于是 $\beta=O(\log h)$ 下，**只为得到 $\Delta=O(1/h)$，检验这一只空间盒的 $O(\log h)$ 个加权重叠就够了**。这是档数，不是最大周长或计算量的对数界。若各档 $q_n$ 有统一正下界，付款自动有限，不要求衰减。

即使该加权和只达到 $O(h^\xi)$，就有 $\Delta=O(h^{-1+\xi})$，在 [GT3](GAIN.md) 缺一主项的指数中增加 $\xi$，在 [FX3](CURRENT.md) 第二项的充分条件中改为 $\alpha+\xi+2b_0(1-c)<1$。沿用 $\beta=O(\log h)$。RT3 对真实倾斜矩另有要求，不能只凭折扣和代替。

## AF4 · 无折扣尾不能照抄 AF3 的截断

实际有限 Wilson 也有保守的无折扣尾。设 $\phi$ 为正首态。核上下界给 $\min\phi/\max\phi\ge l$。Markov 核 $T(x,y)\phi(y)/(\lambda_0\phi(x))\ge l^2$，减去共同 Haar 部分后，振幅至多乘 $1-l^2$。非零本征函数连续，故非首归一根至多 $1-l^2$。对 $N=n_J$，
$$
 B_N\le2F_N\le2l^{-2}\exp[-l^2(N-2)] .
$$
该式可作 AF1 截断时剩余 $B_N$ 的上界。也可另用可信的首根分离与迹预算。直接用 l 所需末圈可能极长，未得到体积一致的实用尾。

反查取 $P=(1-\varepsilon)I+\varepsilon vv^\top$，v 为均匀单位列，维数 M，$\varepsilon=M^{-2}$。严格正、首根简单。固定 s 时 $B_s\sim\log M$，而 $D_s\le s[-\log(1-\varepsilon)]\to0$，后一式逐本征权比较即得。故一般正核的折扣输入不能替代无折扣和。这一反查不声称物理 Wilson 必有此简并。[affinity.py](affinity.py) 核验两片密度、顺序条件权、档间关系和两种尾。
