# EX · 用超出满强度的一小段读数消去端点条件

**PROVED-DRAFT。** [SP3–4](SPACE.md) 从右向左传播，要另付端点。这里既不提高裸作用的耦合，也不在物理圆上增加面。只在原 X、W 的联合律上，继续降低左侧高斯读数的噪声。得到一项只含左侧协方差本征值的充分条件。其弱耦合一致性仍 **OPEN**。

## EX1 · 取回协方差微分中的平方项

沿用 SP 的 $z,d,D,B,C,\Pi,J_z,A$。固定 $t>0$，可超过 $\beta$。公式 (1) 来自[高斯信道的均方误差导数](https://arxiv.org/pdf/0903.1945#page=11)。此时 $(\beta-t)x\cdot y$ 的系数可能为负，但共同顶点变换仍然成立。**不使用** $R_v\succeq0$ 或 $D\preceq4R$。

给定 z 有 $E[B-C|z]=-D$，且 $D T_z=0$。于是
$$
 E[\|B-C\|_F^2|z]=\operatorname{Tr}D^2+E[\|B-C+D\|_F^2|z]
 \ge\operatorname{Tr}D^2+\operatorname{Tr}(J_zD).
$$
最后一步因 $(B-C+D)T_z=T_d$，可用 SP3 的三个 $J_z$ 版本之一。定义 $A=\Pi(C-J_z/2)\Pi$。即使不用规范改进也可直接取 $A=C$。设 $k\ge0$，应用[对称矩阵在半正定锥的投影](https://doi.org/10.1016/0024-3795(88)90223-6)，这里直接配方。对 $D\succeq0$，
$$
 \operatorname{Tr}D^2-2\operatorname{Tr}((A-kI)D)
 \ge \|D-(A-kI)_+\|_F^2-\|(A-kI)_+\|_F^2 .
$$
因 $D=\Pi D\Pi$，合并得
$$
 M'(t)\ge -2k M(t)-E\|(A-kI)_+\|_F^2. \tag{EX1}
$$
这项代价对超出阈值的部分取平方，可与 SP3 并用。在 $t\le\beta$ 上，可在**给定 z 后**将平方代价与 SP3 的两个尾项各乘 2 后逐项取小。这里没有颠倒正部和期望。

## EX2 · 满强度右侧的短区间

设 $0<c<1,\ 0<\epsilon\le1$，$b_*=(1+\epsilon)\beta$，$K\ge0$ 固定。令
$$
 \mathcal E_K(c,\epsilon)=\int_c^{1+\epsilon}
 E\big\|(v\beta A(v\beta)-K I)_+\big\|_F^2\,\frac{dv}{v^2}.
$$
A 只用左侧读数。对 $t\in[c\beta,\beta]$ 及 $b\in[\beta,b_*]$，EX1 取 $k=K/t$ 反向积分，得
$$
 M(t)\le(b/t)^{2K}\left[M(b)+\mathcal E_K(c,\epsilon)/\beta\right].
$$
由 [KT1](TILT.md) 之前的 $-2D'_t=M(t)$，即使超过满强度，仍有
$$
 \int_\beta^{b_*} M(b)\,db=2(D_\beta-D_{b_*})\le4\Delta .
$$
这里 $D_t$ 指剩余互信息，和给定 z 的矩阵 D 不同。只在 $\beta$ 处使用 [NS1](../etd60-wilson-cubes-20270102/NOISE.md)。对 b 作均匀平均，得到
$$
 \boxed{\sup_{c\beta\le t\le\beta}\beta m g(t)
 \le\left(\frac{1+\epsilon}{c}\right)^{2K}
 \left(\frac{4\Delta}{\epsilon}+\mathcal E_K(c,\epsilon)\right).} \tag{EX2}
$$
也可把 $\epsilon$ 保持为自由参数，按可读的尾积分选取。若 $C_s=O(1)$ 且 $h/s>1$ 固定、$1\le L/s=O(1)$，则 $\Delta=O(1/h)$。此时取 $\epsilon=1/h$ 即可，**只需** $\mathcal E_K(c,1/h)=O(1)$ 就有整个闭区间 $g=O(1/(m\beta))$。要使上界趋零，可取 $h\epsilon\to\infty$ 并另证尾积分趋零。这里对全部正 t 的延伸纯属统计读数，未把 $\beta$ 换作另一条轨道。

更有用的逆向诊断是，若某截止的 $\beta m g$ 峰高为 H，则对每个固定 K，$\mathcal E_K$ 至少为 $(c/(1+\epsilon))^{2K}H-4\Delta/\epsilon$。所以在跨盒输入有效时，失控的峰一定留下本切口能看见的高谱尾。反向推论不成立，大尾也可能与真正的响应正交。

## EX3 · 现场可用的空间分解

写 $S=t C$，按空间键分成四维块。任取依赖 z、t 的实对称矩阵 N 满足 $N\preceq K I$。由正锥投影或沿 $t A$ 超阈值的本征方向逐个取平方求和，
$$
 \|(t A-KI)_+\|_F^2\le\|S-N\|_F^2.
$$
确实 K 非负，超阈值向量在 $\Pi$ 的像中，且 $J_z\succeq0$。对 $A=C$ 亦然。实用版本如下。固定空间距离截断 R，令 $S_{\rm near}$ 只保留距离至多 R 的块，包含对角块。令
$$
 b_e=\sum_{e':\,\mathrm{dist}(e,e')\le R}\|S_{ee'}\|_{\rm op},
 \quad N=S_{\rm near}-\operatorname{diag}_e[(b_e-K)_+ I_4].
$$
对每对块使用 $2ab\le a^2+b^2$ 即得 $N\preceq K I$，因此
$$
 \|(t A-KI)_+\|_F^2\le
 \sum_{\mathrm{dist}(e,e')>R}\|S_{ee'}\|_F^2+
 4\sum_e (b_e-K)_+^2 .
$$
不需构造全谱。若有更适合的稀疏或有符号比较矩阵，可直接用于上一式，避免绝对行和的损失。选 $R=0$ 时必须计入所有非对角块。两个总和都按整片收费，不能把每键平均说成总量。该空间判据可能比 EX2 严得多。对每个给定的 c 先固定 K，不能在报告有界时让 K 随格点数发散。

[extend.py](extend.py) 直接在有限高斯信道上越过端点，核对微分、反向传播、配方、空间分解及负残余耦合。
