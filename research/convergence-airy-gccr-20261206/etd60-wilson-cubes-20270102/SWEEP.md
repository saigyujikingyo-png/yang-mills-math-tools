# SW · 中间区间逐键加噪，和同步读数的差别

**PROVED-DRAFT。** [SC](SCORE.md) 的同步逐点界还差一个平方根。以下给两个可以区分这个损失来源的估计。一个改变观测次序但保持**整个区间的精确积分**，另一个保持同步而留下单键删除的信息代价。两者使用相同的 Wilson 先验。没有假设噪声后的后验仍是 Wilson 作用。

## SW1 · 不漏掉区间两端

取 $0\le a<b\le\beta$，以独立于数据的次序逐根将左观测从强度 a 提至 b，右端 W 保持满强度。已处理的键取 b，其余取 a，当前第 i 根键单独取 $t\in[a,b]$。各次可用独立布朗运动的充分统计量实现。写 $H_i$ 为次序和除当前键之外的观测，$g_i(t)$ 为 [SC1](SCORE.md) 中本根的预测均方差，条件改成 $H_i,U_{t,e_i}$ 和可选 W。定义
$$
 I_i(t)=I(U_{t,e_i};W\mid H_i),\qquad
 L_{ab}=2[J(b)-J(a)] .
$$
由条件 I–MMSE、望远镜求和，
$$
 \sum_i\int_a^b g_i(t)dt=2\sum_i[I_i(b)-I_i(a)]=L_{ab}
 =m\int_a^b g(t)dt .
$$
此处 $J(t)$ 仍为完全同步的互信息。参考 [140 号原稿的条件行替换](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Replacing-Gaussian-observations-in-memory-constrained-inference-September-27-2026/build/sections/05-hybrids.tex#L176-L215)。各次右端与场用相同联合律，不要求在不同 i 之间独立。

令 C、B 为给定当前历史后、不含 W 和包含 W 的本键后验协方差。由 [平行信道 Hessian](https://arxiv.org/pdf/0903.1945#page=11)，$g'_i=E\operatorname{Tr}(B^2-C^2)$。有 $E[B|\text{无 W 历史}]=C-D$，D 为两预测差的条件二阶矩。Jensen 给 $g_i'\ge-2E\operatorname{Tr}(CD)\ge-8g_i$。因此 $t<b$ 有
$$
 \frac1m\sum_i g_i(t)\le\frac{8L_{ab}}{m[1-\exp(-8(b-t))]} .
$$
这给出距终点至少固定正数时的 $O(1/m)$ 界，只要求 $L_{ab}$ 有界。均匀随机排列时左边也是指定正向键在其轮次的平均。末点分母为零，需要另一估计。

## SW2 · 一个四元数信道的解析界

借鉴 [Gaussian empirical Bayes 稿的加权导数路线，Lemmas 6–8](https://arxiv.org/abs/2605.02070)。这里用任意维的导数递推替代多项式逼近。固定任意历史和 W，令 p、q 为含 W 与不含 W 时观测密度，二者都是标准高斯加模长至多 R 的随机均值。置标准高斯密度 $\varphi$，
$$
 f=(p-q)/\varphi,\quad w=(p+q)/\varphi,\quad
 A_j=\int\|\nabla^j f\|_F^2\varphi/w,\quad C=1+R^2.
$$
有 $A_j\le2R^{2j}$，因对指数似然每次求导只添一个有界均值因子。权重势 $V=-\log(\varphi/w)$ 满足 $\nabla^2V=I+\operatorname{Cov}(\text{均值}\mid z)\preceq CI$，协方差在两先验等权混合下取。令 $L=-\Delta+\nabla V\cdot\nabla$。对任一导数分量 u，由两次分部积分
$$
 \int (Lu)^2e^{-V}=\int(\|\nabla^2u\|_F^2+
 \nabla u^\top\nabla^2 V\nabla u)e^{-V}.
$$
高斯尾控制全部边界项。对 $\nabla^{j-1} f$ 各分量求和，再对 $\langle u,Lu\rangle$ 用 Cauchy 得
$A_j^2\le A_{j-1}(A_{j+1}+CA_j)$。相邻比每步最多下降 C。若 $A_1/A_0>(k-1)C$，将前 k 个比相乘，否则直接放宽，得到对任意整数 $k\ge2$
$$
 A_1\le(k-1)CA_0+R^2 2^{1/k} A_0^{1-1/k}.
$$
零项按连续性处理，亦可从递推反向读出该情形。

令 $z=f/w$。两得分差为 $2\nabla z/(1-z^2)$，其模也不超过 $2R$。在 $|z|\le1/2$ 上利用 $\|\nabla\log w\|\le R$，在补集上用 $1\le4z^2$，分别积分得到
$$
 \int p\|\nabla\log(p/q)\|^2\le16 A_1+32 R^2 A_0.
$$
且 $A_0\le2\int(\sqrt p-\sqrt q)^2\le2D(p\Vert q)$。故若若干条件信道的平均 KL 为 I，$R^2=4t$，由高斯得分等于后验均值乘 $\sqrt t$ 再减观测，平均单键预测差满足
$$
 \boxed{\quad t\bar g\le
 [32(k-1)(1+4t)+256t]d+128t\,d^{1-1/k},\quad d=\min(1,I).\quad} \tag{SW}
$$
此处对 $A_0$ 先平均再用凹性，包含各历史和 W 的真实权重。

## SW3 · 可测量的剩余障碍

在 SW1 的历史下，取 $a=0$，$I=m^{-1}\sum I_i(t)\le J(b)/m$，因 $I_i(0)=0$ 且各项非减。对于一般 a，先固定所有键强度 a 的观测作为共同历史，再对当前键只加入强度 $t-a$ 的独立增量。相较低强度历史，已提升的键可保留两次观测，正交残余噪声独立。故在 (SW) 中把 t 换成 $t-a$，$\bar g=m^{-1}\sum_i g_i(t)$，$I\le L_{ab}/(2m)$。取 $k=\max(2,\lceil\log(1/d)\rceil)$，$d=0$ 时结果为零。若 $L_{ab}$ 有界且 $b-a$ 有正下界，结合 SW1，**包含两个端点的逐键轮次平均**为 $O(\log(m+1)/m)$，整个证明允许 b 随截止增长。

保持同步时改取
$$
 I_{\rm del}(t)=\frac1m\sum_e I(U_{t,e};W\mid U_{t,-e}) .
$$
式 (SW) 直接取 $I=I_{\rm del}(t)$、$\bar g=g(t)$，原 t 不变。这给出同步问题的新充分条件。须证明删除一根键的损失在同一后验下为 $O(1/m)$，才可给同步版同样的对数界。不能在这里把 I 自动换为 $J(t)/m$。例如把 m 个独立均匀比特的奇偶作为 W，所有单键删除损失都等于整个互信息。这个离散反例仅反驳链式法则的误用，未否证 Wilson。

[sweep.py](sweep.py) 核对有限先验的带权递推、加噪次序和删除反例。
