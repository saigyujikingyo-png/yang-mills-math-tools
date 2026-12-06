# 同期 ETD08 的纵向分层与条件熵账本：定向审查

日期：2026-12-06。目标提交：`de79e8b2fd76d502db07bb3ac80af6baf71c0fe7`，仅定向审查其中
`research/convergence-airy-gccr-20261206/ETD08-TEN-TRIGGERS.md`
的 R5–R6（LF1/LF2）与 R10（balanced reference、EB2）。
实际通过 `git show de79e8b:...` 读取该提交的全文，证明审查只集中在上述段落。
本次没有重审外部来源，不计为新的 ETD 循环，不修改仓库。

## 结论

**LF1 支付了一个特定、真实的 joint-observable 接口。** 在原 Wilson
细链接 cylinder 上，冻结全部非 direction-3 链接以及共同扭转位后，各纵向
layer 的私有变量确实条件独立，因此保留全部权重的
$\mathbb E_{\rm actual\ skeleton}\prod_j b_j$ 是精确恒等式。
这比一般粗变量下的形式重写更强，且没有犯 RR 包所警告的
$\mathbb E[\prod b_i\mid X]=\prod\mathbb E[b_i\mid X]$ 无根据替换。

LF2 的实际 projective-spin 边际、两端连通判据与 rank-law 比较在其显示的
条件下通过。R10 的 cheapest-layer 参考也是真实正参考，KL 方向正确；
它没有免费归一化两个 sign。

**仍未支付：** 物理尺度下 cheapest-layer 熵的实际平均界、粗 RG 的共同
history/lift、源标记误差的可和方差或 source-rooted 活动度、异常背景的实际
熵贡献，以及外层 thermal/bridge 权重。LF1 本身不能替任何一般粗作用提供
相同分层，也没有证明四维全物理质量间隙。

## 1. LF1：固定端点下的 allocation 恒等式核查

令 $L=N_3$，顶端边界固定为 $B$，并以
$s=(s_0,\ldots,s_{L-1})$ 翻转各层顶端全部 3 向链接。另保留顶端
$C_0$ 位 $k$ 与四个静态背景（下文逐背景讨论）。

### 1.1 同奇偶 allocation 的等价发生在完整积分后

若 $\sum_j s_j=\sum_j s'_j\pmod2$，周期方程

$$
r_j+r_{j+1}=s_j+s'_j
$$

有解。顶端 site-center gauge $(-1)^{r_j}$ 不改顶端 0、1 向链接，
将顶端 3 向链接的 allocation 从 $s$ 改成 $s'$。它也改动通向
顶端的最后一层 2 向时间链接；这些链接被积分，Haar 与 Wilson 作用保持。
故完整固定端点核只依赖 allocation 的总奇偶。

**重要限制：不能在已经冻结这些 2 向时间链接的固定 skeleton 上，直接
宣称任意两个同奇偶 allocation 的权重相同。** LF1 的顺序是先证明完整
积分的规范等价，再对每个 allocation 作条件分层；这个顺序是合法的。

### 1.2 条件分层是真实 Wilson 面关联结构

固定全部非 3 向链接 $X$ 和 $k$。每个含 3 向的基本面有两条
3 向链接，它们的 base 3-coordinate 相同。因而它只关联同一纵向 layer
的两颗私有 link-spins。不同层不会通过一个剩余 Wilson 面直接相互作用。

顶端空间面若含 3 向链接，就包含该层两条同被翻转的链接，所以顶端
边界磁权重对 $s_j$ 不变；底端固定；半磁端点因子分配一次即可。
因此在相同端点和相同 $(X,k)$ 下确实有正层配分函数 $Z_j(s_j)$
与精确乘积。

令 $\mathcal Z_{k,s}$ 为恢复 $X$ 积分后的权重。使用均匀的
$(k,s)$ 先验，

$$
2^{-(L+1)}\sum_{k,s}\mathcal Z_{k,s}=T_+^n(A,B),
\quad
2^{-(L+1)}\sum_{k,s}(-1)^{\sum s_j}\mathcal Z_{k,s}=T_-^n(A,B).
$$

这是每个奇偶各有 $2^{L-1}$ 个 allocation 与两个中心投影各自的
$1/2$ 系数的精确配平。条件 sign 概率是

$$
p_j(s\mid X,k)=\frac{Z_j(s)}{Z_j(0)+Z_j(1)},\qquad
b_j=p_j(0)-p_j(1).
$$

共同 skeleton 律必须正比于

$$
W_{\rm ext}(X,k)\prod_j[Z_j(0)+Z_j(1)],
$$

并保留原始 $k$ 先验与固定端点。于是

$$
\boxed{b_n(A,B)=\mathbb E_{\rm common(X,k\mid A,B)}\prod_j b_j(X,k).}
$$

这里的乘积来自给定共同 skeleton 的实际 sign 条件独立，随后只作一次
共同外层平均。没有把各层的 annealed 均值相乘。

### 1.3 对 RR joint 警告的准确升级范围

- **已经支付：** 这一具体原 Wilson cylinder、这一完整细 skeleton 与
  allocation sign 的 joint observable 因子化。
- **尚未支付：** 一般涂抹或 RG 后 retained variables 的 joint 因子化。
  若有效作用产生跨层多圈项，除非保留辅助变量或证明新的精确表示，
  不能直接沿用 LF1 的独立层条件。
- 四个静态背景可分别使用同样恒等式。混合时必须带实际正 partition
  权重；不能裸先验平均已归一化的 $b_n$。若要逐背景谱结论，则输入
  还须在所需背景间一致。

## 2. LF2：固定共同 skeleton 的边界连通比较

给定 $(X,k)$，层内每一相互作用是两个 SU(2) link-spins 的实双线性
项。写成 projective lift 与二元中心符号后，得到有符号 Ising graph：
$a_e=J_e q_x^TR_eq_y$，$|a_e|\le J_e$。

底边界的符号全固定为 $+$，顶边界共享符号 $s$，可分别合并为
顶点 $l,r$。边界内部边成为与 sign 无关的常数；其删除不能改变
归一化后的 sign 分布，但该常数在恢复 projective-spin 边际时仍属于
真实权重。平行边应保留。

对有固定底点的 incidence matrix 删去底点列不改行秩：若所有其他列的
边界和为零，全部列之和为零也迫使底点列为零。故无阻挫 rank-law 的
权重与标准 q=2 图 FK 权重一致。

给定 active graph：

- 若 $l,r$ 不连通，翻转顶点 $r$ 所在分量会保持所有约束并翻转
  $s$，所以条件 sign 均值为零。
- 若连通，相对 sign 被约束强制为某个 $\pm1$。

所以实际 sign 均值的绝对值不超过实际受阻约束律的连通概率。兼容性
indicator 对 active-set 删除单调不减；无阻挫 rank-law 是 FKG，故它
对递增连通事件的无阻挫比较成立。这里没有对实际受阻律本身宣称 FKG。

对无阻挫 Ising 的高温展开，把某个简单 $l\to r$ 路从奇边界支持中
删掉，可注入偶支持，价格为路径上的 $\prod\tanh|a_e|$。对各路径
取 union/sum 上界合法。最小路径长度为 $n$，起始时间边至多
$N_0N_1$ 条，之后至多 5 个不回头选择，给出的强耦合路径上界正确。

最后对 $q$ 的平均必须采用该层完整 $Z_j(0)+Z_j(1)$ 所诱导的
**实际 common 条件边际**。LF2 保留了这一项；给定 $X,k$ 各层的
私有 $q_j$ 才能作乘积积分。高 $\beta$ 下裸 envelope 失效的限制
也已准确标明。

## 3. R10 cheapest-layer 参考：KL 方向与内部条件律

对固定端点，写实际 extended allocation law 为

$$
\nu(d\eta,d\mathbf s,d\mathbf u)
=Q(d\eta)\prod_j p_j(s_j\mid\eta)
                         \nu_j(du_j\mid s_j,\eta),
\quad \eta=(X,k).
$$

选可测 $j_*(\eta)$，保留 $Q$、其他 sign 概率，以及所有
$\nu_j(du_j\mid s_j,\eta)$，只把 $s_{j_*}$ 改成公平位。
参考的条件 parity 严格平衡，而且

$$
\frac{d\widehat\nu}{d\nu}
=\frac1{2p_{j_*}(s_{j_*}\mid\eta)}.
$$

因此是参考在前的 KL：

$$
D(\widehat\nu\Vert\nu)
=\mathbb E_Q\left[-\tfrac12\log(4p_{j_*}(0)p_{j_*}(1))\right]
=\mathbb E_Q\log\cosh(F_{j_*}/2),
\quad F_j=\log\frac{Z_j(0)}{Z_j(1)}.
$$

取最便宜层时，得到稿件中的精确 $\mathbb E_Q\min_j\log\cosh(F_j/2)$。
这不是把两个 sign 独立归一化后免除价格；上述 KL 就是所支付的价格。

将 allocation 通过顶端中心规范变换推到标准单 seam，可以保持 parity
与固定基础端点。实际 extended law 的 pushforward 是正确 canonical
common law，因为每个奇偶的 allocation 多重数相等且 Haar 变换保测。
对参考也用**同一个 map**，则只可一般性地断言

$$
D(\widehat\nu_{\rm push}\Vert\nu_{\rm push})
\le D(\widehat\nu\Vert\nu).
$$

丢掉 allocation 记录后不应无证明地继续写成等号。该不等式已足够用于 EB1。

## 4. EB2：真实 history 的精确公式与尚未交付的账本

若真实与参考有同一 ordered history，并且各层条件核满足

$$
K_j=\widehat K_j\frac{e^{R_j}}{\mathbb E_{\widehat K_j}e^{R_j}},
$$

则

$$
D(\widehat P\Vert P)
=D(\widehat P_0\Vert P_0)
 +\sum_j\mathbb E_{\widehat P}
                  D(\widehat K_j\Vert K_j)
$$

的方向及外层 **reference-history expectation** 正确。对每个条件核，

$$
D(\widehat K_j\Vert K_j)
=\log\mathbb E_{\widehat K_j}e^{R_j}
 -\mathbb E_{\widehat K_j}R_j
=\int_0^1(1-t)\operatorname{Var}_{\widehat K_{j,t}}R_j\,dt
$$

也正确，须满足稿件已注明的支持与微分可积条件。

注意三点：

1. 条件核里对当前随机变量为常数的项可取消；如果它影响了更早 history
   的实际边际，就必须在相应的早期 kernel 或 initial law 付费。不能把
   RR2 的 hidden-integration 偏置重新漏掉。
2. 任意一组分别归一化的粗边际误差，并不是这条 chain rule 里的条件核。
   必须给实际联合 lift、兼容 disintegration 和完整 mark/scalar 残差。
3. 全体积 KL 仍可能 extensive。RR 的局部条件振幅/source-rooted 界，
   不会自动证明所有空间块与尺度的 KL 总和有界。还需源相对组织、正确
   参考构造，以及实际预算的可和性。

所以 EB2 是严格但有条件的传输架构，尚未替 Wilson 支付 summed entropy。

## 5. 与 RR3 联立的精确半价推论（不增加 ETD 轮数）

对 LF1 每层，在相同端点和同一 $\eta$ 下取正参考
$\widehat Z_j(s\mid\eta)$，定义

$$
R_j(s)=\log\frac{Z_j(s)}{\widehat Z_j(s)},\quad
\widehat F_j=\log\frac{\widehat Z_j(0)}{\widehat Z_j(1)}.
$$

若已证明

$$
|R_j(0)-R_j(1)|\le\kappa_j(\eta),
$$

其中包含所有实际 determinant、boundary、sewing prefactor 的相对价格，
则 $|F_j-\widehat F_j|\le\kappa_j$。函数
$C(F)=\log\cosh(F/2)$ 满足 $|C'(F)|\le1/2$，故

$$
\boxed{C(F_j)\le C(\widehat F_j)+\kappa_j/2.}
$$

按实际 skeleton 选择

$$
j_*(\eta)\in\arg\min_j
   [C(\widehat F_j(\eta))+\kappa_j(\eta)/2]
$$

并沿用上一节的实际条件内部律来造平衡参考，得到

$$
\boxed{D_{A,B}(\widehat\nu\Vert\nu)
\le\mathbb E_{\rm actual\ skeleton\mid A,B}
   \min_j\left[\log\cosh(\widehat F_j/2)+\kappa_j/2\right].}
$$

$1/2$ 价格正确；min 必须保留在实际 skeleton 期望里面。可测选择
依赖 $\eta$ 是允许的，因为 reference 在每个 $\eta$ 下仍然条件
平衡，而且保留了同一个 $Q(d\eta)$。

用于 EB3 时，端点外层还必须是
$\pi_{\rm therm,m}(dA)Q(A,dB)$，不能换成 stationary pair 或独立粗
参考分布。若 $\kappa$ 只在某个认证 skeleton 域成立，域外的实际熵
贡献要另付；裸参考坏概率小不足以支撑这条平均界。

这条推论把 RR3 可能交付的 **sign-relative 局部振幅** 精确接入实际
cheapest-layer entropy target，但 $\kappa_j$、$\widehat F_j$ 的可用
小量及其实际平均尚未验证，不能称为新的非阿贝尔物理输入。

## 6. 依赖清单的修订建议

| 接口 | 审查后的状态 |
|---|---|
| 原 Wilson 完整 longitudinal allocation bridge 因子化 | 在显示的固定端点、同 skeleton 条件下通过 |
| 固定 $X$ 随意搬 seam | 不成立；只能在完整积分后用规范变换证明 |
| LF2 实际 projective marginal + 连通上界 | 通过，裸强耦合上界不支付物理弱耦合 |
| 保留实际 skeleton 的 cheapest-layer balanced reference | 精确构造通过 |
| canonical pushforward 后相同 KL 值 | 一般仅有 data-processing 上界 |
| EB2 已有实际 Wilson RG history 与 summable residual | 未交付，条件接口 |
| RR3 振幅到 cheapest-layer 熵的 $\kappa/2$ 价格 | 通过，输入振幅及实际平均仍未付 |
| $H_*$、thermal-weighted $K_*$ 的尺度一致上界 | 未交付；physical bridge gate 仍 OPEN |

本审查支持把 LF1 登记为已支付的**特定 joint representation**，同时保留
RR 包对一般粗化、隐变量归一化与异常权重的红线。不能将其扩大为所有粗
模型已经具备相同 layer independence。
