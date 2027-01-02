# TH · 把热迹有界性等价地改成真场上一个预测量的分位数

**PROVED-DRAFT / CONDITIONAL。** 只用一个普通的正周期 SU(2) Wilson 圆。无需读取真空波函数、按似然比平方做倾斜抽样或在每个插值点估计非对角协方差。真实弱耦合下的中间区间估计仍为 **OPEN**。这里控制 [CR1](../etd48-fixed-buffer-20270101/CROSS.md) 的**带符号积分**，不声称旧插值的协方差绝对值族一致可积。

## TH0 · 重要的前案及区别

这次查到了此前仅读到摘要的 [Bhattacharjee 等，202611.1282 v3，2026-11-26，公开 PDF](https://www.preprints.org/frontend/manuscript/5d32494805c6a439438e12fb9593307a/download_pub)。其 §20.1、引理 20.1、命题 20.2 已有两道缝的四角公式、混合导与连通响应的精确积分。不可将该原理作为 ETD48 首创。其每缝四组独立时间键与 CR1 两端独立 Gauss 平均的实现有别。后一实现的四种相对变换共享端点，内部插值的律不必相同，但四角与总积分相同。§10.4 和 §11 已有轴互换与放大，式 (14.12) 附近已有温差求积的四次精度问题。推论 19.92 前的 $2024^3\times1012$ 行用裸参数上端 $1/3$，推论 19.92 另要求端点条件。不能当作全加细轨道认证。[Hexagon 2610.00341 v4](https://hexagonmath.org/2610.00341v4) 的作者说明同样保留全轨道缺口。以上为特定段落与适用范围核查，未采用其质量隙结论。

v3 §20.2、命题 20.4 将真空 Markov 核的热迹按条件 $\chi^2$ 拆开。其权重依赖已经读过的各块之似然比平方，见备注 20.5。下面直接改用普通周期对径片律和 Brownian 连续读出，保留了等价性，无须从平均场近似恢复真空。

## TH1 · 一份普通圆，先把正谱与测量基底接上

用 [TR](../etd48-fixed-buffer-20270101/TRACE.md) 记号，时间周长 $2b$，$Z=Z_{2b}$ 为首根归一热迹，$K=S_b/\sqrt Z$，算子非负、逐点正，$\mathrm{Tr}K^2=1$。在 0 和 b 的两张完整空间片 $(X,Y)$ 上，

$$
 dP=K(x,y)^2\,dx\,dy,\qquad
 r(x)=\sqrt{\int K(x,y)^2\,dy},\qquad
 dQ=r(x)^2r(y)^2\,dx\,dy .
$$

这里 Q 只打断两片之间的关联，保留片内真实边缘。令 $H=\int\sqrt{dP\,dQ}$，$D=-\log\mathrm{Tr}K^4$ 为对径交换费。则

$$
 e^{-D}\le\mathrm{Tr}K^3\le H=\langle r,Kr\rangle\le\|K\|=Z^{-1/2},
 \qquad
 \boxed{-\log H\le D\le-4\log H}.
$$

第一步逐根，第二步用 $K^2(x,y)\le r(x)r(y)$（此处左边是核合成），最后用 $\mathrm{Tr}K^4\ge\|K\|^4$。故只需 H 一致离零。

## TH2 · 真样本上的必要且充分条件

把 Y 写成 $m=3V_s$ 个实四元数，$\|Y\|^2=m$。在真场之外独立加标准 $4m$ 维 Brownian 噪声，观测 $O_t=tY+B_t$。时间 t 是观测信噪比，不是物理距离。令

$$
 M_t^+=\mathbb E_P[Y\mid X,O_t],\qquad
 M_t^-=\mathbb E_P[Y\mid O_t],\qquad
 J=\int_0^\infty\|M_t^+-M_t^-\|^2dt.
$$

两者都在 P 上求条件均值。每个后验仅需给 Y 片加入实线性源 $\exp(O_t\cdot Y)$，前者再固定 X。$M^-$ 同时也是 Q 下给定 $X,O_t$ 的预测。对任意一族有限格，包括固定物理厚度 $ba\to d>0$，

$$
 \boxed{\ \sup D<\infty\ \Longleftrightarrow\
 \exists\,B<\infty,\ \delta>0:\ \inf P\{J\le B\}\ge\delta.\ }
$$

概率包括观测噪声。只需**固定正比例**的真场路径预算有界，不要求所有环境、最坏密度比或 J 的均值有界。定量界为

$$
 H \le \sqrt{P(J\le B)}+e^{-B/8},\qquad
 H\ge \frac\delta2\exp\left[-\frac B4-\sqrt{\frac B2\log\frac2\delta}\right]
 \quad\text{若 }P(J\le B)\ge\delta .
$$

例如 $D\le C$ 时可取 $B=8(C+\log2)$、$\delta=e^{-2C}/4$。反向将 H 下界代入 TH1 即可。若更易控制平均，则有 $\log Z\le \frac12\mathbb E J$、$D\le\mathbb E J$。

**证明。** 令 $\mathcal F_t=\sigma(X,O_s:s\le t)$。条件于 Y 时路径对零漂移的似然为 $\exp(O_t\cdot Y-tm/2)$，故 $O_t$ 是充分统计量。$W_t=O_t-\int_0^t M_s^+ds$ 是 P 下连续鞅（条件期望塔）且二次变差为 $tI$。将上述似然分别对两种条件先验积分后取比，对数用 Itô 公式得

$$
 L_t=\sqrt{dQ|_{\mathcal F_t}/dP|_{\mathcal F_t}}
 =\exp(N_t/2-J_t/4),\qquad
 N_t=\int_0^t(M_s^--M_s^+)\cdot dW_s,\qquad
 \langle N\rangle_t=J_t,
$$

其中 $J_t$ 截止于 t。固定格上密度连续严格正，似然比在两个有限正常数之间。$O_t/t\to Y$，故 $L_t\to\sqrt{dQ/dP}$，期望趋于 H。取对数期望得到 $\mathbb E J=2D_{\rm KL}(P\Vert Q)<\infty$，从而 $N_t$ 二次均值收敛，J 有限几乎处处。Jensen 给平均版。非负指数鞅在终点期望至多 1，故

$$
 \mathbb E_P[L_\infty\exp(J/8)]\le1,\qquad
 P\{N_\infty<-u,\ J\le B\}\le\exp(-u^2/(2B)).
$$

第一式用系数 $1/2$，第二式用 $-u/B$。在 $\{J\le B\}$ 上对 $L_\infty$ 用 Cauchy，补集用第一式即得上界。第二式取 $u=\sqrt{2B\log(2/\delta)}$ 给下界。$B=0$ 可取右极限。

**方法来源。** 对照 [Venkat–Weissman，Pointwise Relations between Information and Estimation in Gaussian Noise，连续时间错配估计推导](https://arxiv.org/pdf/1110.6654#page=21) 与 [Hellinger 过程的指数分解，§4](https://www.mdpi.com/1099-4300/3/3/150)。这里只在单个有限格取噪声时间极限，再比较各格上的概率，不在不同格间偷换绝对连续性。

## TH3 · 真实 Wilson 作用无条件支付两端噪声尾

三空间周期及时间周期均至少 4。记 $d_t=M_t^+-M_t^-$。设 $0<\epsilon\le1$、$R\ge\max(1,24\beta)$，则

$$
 \mathbb E\int_0^\epsilon\|d_t\|^2dt\le m C_0\epsilon^4/4,\qquad
 \mathbb E\int_R^\infty\|d_t\|^2dt
 \le m[(12+48\beta)^2/R+32e^{-R/8}],
$$

其中可取粗常数 $C_0=(26/3)^2\,41^6\cdot32(1+4\cdot6\cdot8)$。计数保守，主要看阶数。

**弱观测端。** 对 Y 的任一键 e 记起点 A、终点 B。给定或不给定 X 的两个先验都在 Y 片顶点规范变换下不变，因为其间全部时间键已按 Haar 积分。先抽 Y 的一个代表，再在 A、B 与 A 除 B 外的五个邻点施加独立 Haar 规范。固定 $z=O_t$，在该表示中做后验加权。令 F 为接触这七个点的其他空间键，$|F|\le41$。保留 e 的观测源，将 F 中的源统一乘 v，从 0 变到 1，其余源不动。

记该插值中 e 键的后验均值为 $f(v)$。在 $v=0$ 时它是单个 Haar 键加源 $z_e$ 的均值，且 $f'(0)=f''(0)=0$。确切地说，对任何不超过两个 F 键构成的测试，在未加 e 源时，e 相对于这些键是独立 Haar。固定代表后考察这些边构成的图。没有两步绕接 A 到 B 的路径。A 到七点之外至少需两步，B 至少一步，故两端中至少一端所在分量全在七点内。该分量是树，以该端作根，独立 Haar 顶点变量可保测换成根变量和树边值。根仍均匀，另一端在分量外，因而 e 均匀独立。重复同一边不影响此论证。七点以外的观测只给代表加权。加入 e 源后仍独立，故上述两阶导数消失。

写 $A_z=\sum_{j\in F}|z_j|$。对归一均值用商法则，分子和分母的 k 阶导数绝对值均至多为分母乘 $A_z^k$，从而一至三阶导数范数依次至多 $2A_z,6A_z^2,26A_z^3$。两个先验在零点的均值相同，Taylor 给 $\|(d_t)_e\|\le (26/3) A_z^3$。因 $t\le1$，单个四维高斯加漂移观测的六阶矩至多 $32(1+4\cdot6\cdot8)t^3$。用幂平均并累加即证。

**强观测端。** 给定其余全部键，e 的条件律是三维单位球面上的指数族，场为 $z_e+h$，$|h|\le6\beta$ 来自六个 Wilson 面。两种后验都是这种律的混合。长度为 r 的场使均值沿场方向，距对应单位向量至多 $3/(2r)$。因为沿场坐标 U 对应的 $1-U$ 的密度正比于 $w^{1/2}e^{-rw}(2-w)_+^{1/2}$，相对形状 $3/2$、速率 r 的 Gamma 律乘递减权只会降低均值。若 $|z_e|\ge t/2$ 则 $|z_e+h|\ge t/4$，单位方向偏移至多 $2|h|/|z_e|$，两预测之差至多 $(12+48\beta)/t$。坏事件由沿真实键方向的一维高斯尾界控制，概率至多 $e^{-t/8}$。差至多 2。积分得证。

所以可选 $\epsilon=o(m^{-1/4})$、$R/[m(1+\beta)^2]\to\infty$，两端合计在 $L^1$ 里消失。若格距 a 下 $m\asymp a^{-3}$，需继续证明的是增长窗 $[\epsilon,R]$ 上**总平方预测差的正概率有界性**。这不是对每个固定 t 的收敛要求。

## TH4 · 有限观测网的误差与现场输入

用单条 Brownian 路径的观测，取 $t_0=\epsilon<\dots<t_n=R$，$h_i=t_{i+1}-t_i\le\eta(1+t_i)$。令 $\widehat d$ 在第 i 段取 $d_{t_i}$，窗外取零。设两端上界之和为 $E_{\rm tail}$。有

$$
 \mathbb E\|d-\widehat d\|_{L^2(dt)}^2
 \le E_{\rm tail}+4\eta m[2+4\log R]=:B_{\rm err}.
$$

理由是两个条件均值相对各自的观测滤过为有界鞅，$v_\pm(t)=\mathbb E\|Y-M_t^\pm\|^2\le m\min(1,4/t)$（与估计 0 或 $O_t/t$ 比较）。单个均值的每段均方误差积分至多 $h_i[v_\pm(t_i)-v_\pm(t_{i+1})]$。对 $(1+t_i)$ 加权的差分求和至多 $(1+\epsilon)v_\pm(\epsilon)+\int_\epsilon^R v_\pm(t)\,dt$，连同 $v_\pm(\epsilon)\le m$ 即得所示常数。

若各节点用两组独立无偏条件样本均值，条件于已观测路径的额外方差需按采样设计核验。更一般地，直接给出 $B_{\rm fit}\ge\sum_i h_i\mathbb E\|\widetilde d_i-d_{t_i}\|^2$。若 $\widetilde J=\sum_i h_i\|\widetilde d_i\|^2$，任意 $r>0$ 满足

$$
 P\{J\le(\sqrt u+r)^2\}
 \ge P\{\widetilde J\le u\}
 -(\sqrt{B_{\rm err}}+\sqrt{B_{\rm fit}})^2/r^2.
$$

由均方三角与 Markov 直接得到。对每种预测分别取 n' 个精确独立条件样本，单节点差的平均平方误差恰为 $(v_+(t_i)+v_-(t_i))/n'$，这里是对节点观测和样本共同平均。训练拟合的失配和有限样本置信误差须另计。Haar 后验、X 与 Y 来自同一普通圆，Y 取整片。换单位四元数时同时旋转独立噪声，范数不变。跨不同 t 独立重抽噪声会改变分位数。

[therm.py](therm.py) 复核有限维热迹夹逼、二态信号观测公式、网格误差常数与两端预算。无真实 Wilson 样本。每个固定格上能近似 J 不等于对连续族已有预算，定理没有消除中间信噪比窗的非阿贝尔多体分析。


## TH5 · 允许时间加倍，分位数可完全换成普通均值

使下标 b 表示半周格数，同一空间盒、同一格距及裸参数，令 $I_b=\tfrac12\mathbb E J_b=I_P(X;Y)$，$\mu_b=r_b^2$。有更紧的**两倍时间夹逼**

$$
 \boxed{I_{2b}+2D_{\rm KL}(\mu_{2b}\Vert\mu_b)\le D_b\le 2 I_b.}
$$

右端已由 TH2 得到。左端只用两弧合成后的 Cauchy。写 $K_b$ 为 TH1 的单位 HS 核，则
$$
 P_{2b}(x,y)=e^{D_b}\big[(K_b^2)(x,y)\big]^2
 \le e^{D_b}\mu_b(x)\mu_b(y) .
$$
左边等式中外层是逐点平方。取 $P_{2b}$ 相对 $\mu_b\otimes\mu_b$ 的 KL 再拆出两个边缘即得。因此对**所有正物理时长**的一致有界性，可完全等价地要求每个时长的普通均值 $\mathbb E J$ 有界。单个时长的必要条件位于更长的圆，不能丢掉这个偏移。

**更小的时长偏移。** 若 $c>b$ 是整数，$\alpha=b/c$，则
$$
 I_c\le\frac{\log Z_{2b}-\alpha\log Z_{2c}}{1-\alpha}.
$$
证明使用 [Watrous《The Theory of Quantum Information》定理 5.49，Holevo 界](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf#page=307)。先截取 $K_c$ 的前 n 个本征函数，重新按 HS 归一为 L，联合密度为 $|L(x,y)|^2$。将 x 有限分类，类 i 对应未归一正算子 $\int_{x\in i}|L(x,\cdot)\rangle\langle L(x,\cdot)|dx$，总和为 $L^2$。将 y 有限分类，指标函数作为乘子再压到该有限空间即为测量。Holevo 界给两标签互信息至多为 $L^2$ 的谱熵。若 $q_j$ 是其本征值，则 Jensen 使谱熵不超过 $\log(\sum q_j^\alpha)/(1-\alpha)$。先令 n 趋无穷，HS 收敛给联合律全变差收敛，固定标签互信息连续，右端由谱和收敛给出所列值。再取越来越细的有限分割，固定格上 P、Q 密度连续严格正，单元内密度比对数振幅趋零，标签互信息趋于完整互信息。这里无需对无限维状态直接套有限维定理。

**有限网的平均版。** 实验若只做上界，可在每个信噪比独立重新抽噪声与真圆。记 $v_\pm$ 如 TH4，由嵌套条件方差
$$
 \mathbb E J =\int_0^\infty(v_-(t)-v_+(t))dt
 \le E_{\rm tail}+\sum_i h_i[v_-(t_i)-v_+(t_{i+1})].
$$
两条 v 各自非增。精确节点下把左右取样方向颠倒给下界（尾取零），上下宽度至多 $E_{\rm tail}+2\eta m(2+4\log R)$。各 v 等于对应后验两次条件独立抽样之平方距离的一半的平均，有了正确条件样本即可估计。实际上以生成观测的原始 Y 当第一份，在相应条件下独立再抽一份即可。上界必须使用 $v_-$ 上端与 $v_+$ 下端。单有拟合预测器并不能给后者的下端。

