# RR1–RR3：真实共同 even bridge 的局部相对 RG 转移

日期：2026-12-06。基线：`15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`。

本包的主靶是 `P1-PHYSICAL-BRIDGE-RATE`：将粗参考律里的好事件证书，转回同一切片、同一背景和同一 sewing 权重下的实际 Wilson even bridge。这里给出三个连续的事件触发回攻、两个严格反例、三种条件转移证书与标准库精确核验。没有证明四维 Wilson 满足这些证书，没有把局部 RG 余项自动当成物理输入。

## 0. 为什么这三轮不是把一个证明拆成三个标题

| 轮次 | 实际受阻的尝试 | 阻碍后实际读取 | 回到原门槛得到什么 |
|---|---|---|---|
| RR1 | 用全局作用振幅转移，或宣称共同 center-blind 项消掉 | Menz–Schlichting，Theorem 3.2 及其朴素扰动失效讨论 | 条件化后的最优事件 odds 转移；只消掉更新块外常数 |
| RR2 | 用微观余项对粗变量的显式振幅，替代积分后有效余项 | Rebeschini–van Handel，Corollaries 2.6、2.8 | 隐变量反控；沿真实 tilted conditional laws 的 resolvent 边界代价 |
| RR3 | 假定所有快条件律都满足 Dobrushin 收缩 | Ueltschi，Theorem 1、Eqs. (3)–(4) 和 root-removal 证明 | 有根 connected clusters 的相对余项振幅；显式坏集 likelihood 预算 |

`RR-EVENTS.json` 保留先记录障碍、后检索、再回攻的事件链；`RR-SOURCES.md` 区分本轮新读的原始数学来源与三家公开研究旧卡的复用。

## 1. 精确对接对象

沿已有 ETD07 的 direction-2 切片，令实际正 even bridge 的路径律为 $\mu_+$。其局部比值为 $b_i=K_-/K_+$，$|b_i|\le1$。粗化须同时保留静态磁背景、中心投影、边界与 sewing 归一化。我们只讨论如何保证

$$
\mu_+(G_i\mid\text{其余实际粗变量})\ge\eta_*.
\tag{1.1}
$$

若好事件上 $|b_i|\le r<1$，则可以把新 $\eta_*$ 插入 ETD07 已有的同律条件积分论证。对重复预算应使用已证明的 bridge 条件结构；本包不另行宣称任意相关乘积只凭边际好概率就收缩。

ETD07 的裸切片参考 Haar 估计

$$
\eta=e^{-18\beta V_s}\delta^{2K},\qquad K=2V_s+1,
$$

能证明固定截断的严格压制，但在连续极限里没有非退化的物理价格。本包改进的是“把参考事件转回实际律”时的误差组织，不是凭空提高该裸事件的概率。

## 2. RR1：先条件化，再比较事件 odds

### 2.1 精确取消规则

令粗更新块为 $x$，其余变量为 $y$，并在同一可测空间上写

$$
\mu(dx,dy)=Z^{-1}e^{R(x,y)}\nu(dx,dy).
$$

在固定 $y$ 的条件律里，$R$ 可以减去任意 $c(y)$，不改变答案。因而 $R=R_{\rm touch}(x,y)+R_{\rm ext}(y)$ 时，$R_{\rm ext}$ **精确消掉**。

条件核与 density ratio 使用同一版本；一般可测情形的结论对共同外部条件几乎处处成立，振幅可取 essential oscillation。有限正核可以逐个外部条件定义。

若所谓 center-blind 项仍依赖 $x$，或改变了 $y$ 的 annealed 权重，则它不属于这个取消。center blindness 是对中心翻转的对称性，并不是对被积分变量的常数性。

### 2.2 RR1 定理：最优条件振幅转移

固定 $y$，记 $p=\nu(G\mid y)$，并假设

$$
\operatorname{osc}_{x} R(x,y)\le\kappa(y).
$$

则

$$
\boxed{\frac{p}{p+(1-p)e^\kappa}
\le\mu(G\mid y)
\le\frac{p e^\kappa}{1-p+p e^\kappa}.}
\tag{2.1}
$$

**证明。** 设 $A=\mathbb E_\nu[e^R\mid G,y]$、$B=\mathbb E_\nu[e^R\mid G^c,y]$。振幅条件给出 $e^{-\kappa}\le A/B\le e^\kappa$。代入 $\mu(G\mid y)=pA/(pA+(1-p)B)$ 即得。$p=0,1$ 用极限或直接判断。令 $R$ 在 $G,G^c$ 分别取两个端点值，两个界都取等号。□

若 $R=\sum_X r_X$，可以用

$$
\kappa_B\le \sum_{X:\,X\cap B\ne\varnothing}
\operatorname{osc}_{x_B}r_X.
\tag{2.2}
$$

所有不触及更新块的项在条件化后原样取消。对原 Wilson 有限链接块，这个事实确实把朴素作用价格从全体积缩到相交基本面：单面 $\beta\,\mathrm{ReTr}(U_p)/2$ 的振幅至多 $2\beta$。若块仍是一整张裸切片，其相交面数仍随 $a^{-3}$ 增长，故这一步本身不能付清连续极限。

### 2.3 共同 center-blind 因子不能 annealed 取消

令背景 $q\in\{0,1\}$ 等概率，局部比值 $b(0)=0,b(1)=1$。若 numerator 和 denominator 都乘同一正因子 $H(0)=1,H(1)=M$，比值从 $1/2$ 变成 $M/(1+M)$。可把 $H$ 取成对另一中心变量完全不变，因此 center blindness 并不阻止这种重加权。

这不是 Wilson 反例，而是排除“共同因子必消掉”的逻辑反例。它要求后续 RG 证书处理**实际共同律**，不能只验证局部代数公式。

### 2.4 本轮蒸馏输入与边界

Menz–Schlichting 的有界扰动讨论提醒：整体振幅会带来坏的指数价格。我们没有导入其 LSI 结论；(2.1) 是上面的独立精确证明。事件触发后的新困难是：实际粗律中的 $R$ 往往不是微观余项，而是快变量积分后的 log normalization。

## 3. RR2：快积分会重建粗偏置；比较必须沿 tilted 快条件律

### 3.1 严格隐变量反例

粗变量 $z\in\{\pm1\}$，快变量 $y_j\in\{\pm1\}$，参考权重

$$
\nu(z,y)\propto\exp\bigl(Jz\sum_{j=1}^n y_j\bigr).
$$

其 $z$ 边际均匀。加微观余项 $R=h\sum_jy_j$，虽然 $\operatorname{osc}_zR=0$，积分后

$$
\frac{\mu(z=+1)}{\mu(z=-1)}
=\left[\frac{\cosh(J+h)}{\cosh(h-J)}\right]^n.
\tag{3.1}
$$

故微观的零显式粗振幅不等于积分后零粗振幅。复制快自由度可把这项做成指数体积重加权。精确验证取 $e^J=2,e^h=3$，括号恰为 $37/13$，全程可用有理数。

### 3.2 RR2 定理：快条件比较的积分边界价格

固定除目标粗块以外的共同背景，比较该块两种值 $z,z'$。令参考快条件律为 $\nu_z,\nu_{z'}$，微观余项 $R(y)$ 对这两个条件使用同一个函数。定义

$$
F(z)=\log\mathbb E_{\nu_z}e^{R},\qquad
\nu_{z,t}(dy)=\frac{e^{tR(y)}\nu_z(dy)}{\mathbb E_{\nu_z}e^{tR}},\quad 0\le t\le1.
$$

快变量集合有限；有限状态足够，标准 Borel 空间可以用可测最大耦合及有界振幅的极限版。令 $d_i=\operatorname{osc}_iR$。假设对每个 $t$，两套**实际 tilted** 单点条件核 $\gamma_i^{z,t}$、$\gamma_i^{z',t}$ 有：

- 一个共同的非负影响矩阵 $C_t$，谱半径小于 1；第 $(i,j)$ 项界定只改快变量 $j$ 时第 $i$ 个条件核的 TV 变化；
- 同背景条件核差异 $u_i(t)=\sup_y\|\gamma_i^{z,t}(\cdot\mid y)-\gamma_i^{z',t}(\cdot\mid y)\|_{\rm TV}$。

则

$$
\boxed{|F(z)-F(z')|
\le\int_0^1 d^T(I-C_t)^{-1}u(t)\,dt.}
\tag{3.2}
$$

**证明。** 有限正积分下 $\partial_t\log\mathbb E_{\nu_z}e^{tR}=\nu_{z,t}(R)$。两边在 $t=0$ 为零，故其差是两套均值之差的积分。对每个 $t$ 应用单点 Dobrushin 比较，$|\nu_{z,t}R-\nu_{z',t}R|\le d^T\sum_{k\ge0}C_t^k u(t)$，再积分。□

为避免用定理标题隐藏假设，单点比较有以下有限状态直接证明。对两分布各保持自己的条件 Gibbs 更新，随机选同一坐标并作最大耦合。若当前坐标失配概率向量为 $v$，更新后的失配向量逐项不超过

$$
\left[(1-N^{-1})I+N^{-1}C_t\right]v+N^{-1}u(t).
$$

两边边际始终是各自的 Gibbs 律。按坐标逐次替换的 telescoping inequality 给出 $|R(y)-R(y')|\le\sum_i d_i\mathbf1_{y_i\ne y'_i}$，所以同一个固定均值差在每一步都不超过 $d^Tv_n$。迭代上面的确定性递推，并用 $\rho(C_t)<1$，其上界收敛到 $(I-C_t)^{-1}u(t)$，遂得比较式。这里不需要断言耦合链本身收敛。

### 3.3 真正局部的可核验特例

若对所有 $t$、边界与被比较粗值，

$$
\|C_t\|_1\le q<1,\qquad d_i\le\epsilon,
\qquad\operatorname{supp}u(t)\subseteq B,
$$

则

$$
\boxed{\operatorname{osc}_zF\le\frac{\epsilon |B|}{1-q}.}
\tag{3.3}
$$

这里必须是**列和范数**，因为需要控制 $\|(I-C_t)^{-1}u\|_1$。若只知道最大行和而没有加权对偶转换，就不能写出这个体积无关式。$u_i\le1$，所以仅为 $B$ 付费。

一个可精确检验的模型是快 Ising 路径，最近邻 $\tanh J=1/4$，粗边界仅耦合端点，$\tanh J_b=1/4$。任意外场以及 $tR$ 都不增加经典单边 TV 上界，因此 $q\le1/2$，$u\le(1/4,0,\ldots)$。取 $R=h\sum y_i$，有 $d_i=2|h|$，得到 $|F(+)-F(-)|\le|h|$，与快链长度无关。脚本通过有理 Boltzmann 权重直接检验等价指数形式。

### 3.4 没有付掉的物理账

(3.2) 必须覆盖整个 $t\in[0,1]$，只检查两个端点不足够。它控制的是被积掉的快变量，在明确边界下的条件响应；不是假设已经获得物理 even gap。但真正 Wilson 下是否存在这样的快分解与一致比较矩阵，仍待证。全局强作用或特殊背景可能使该收缩证书失效。这一障碍触发 RR3。

## 4. RR3：connected polymer 的相对归一化只按源所触及的簇计价

### 4.1 精确可用的 polymer 输入

固定除粗更新块 $x$ 以外的全部共同背景。设某个**已证明的、保持边界与源权重的**快积分等于有限 hard-core polymer 配分函数

$$
\Xi(z)=\sum_{\mathcal F\text{ compatible}}\prod_{\gamma\in\mathcal F}z_\gamma.
$$

不相容关系包含自不相容。若包络 $w_\gamma\ge|z_\gamma|$ 与 $a_\gamma\ge0$ 满足

$$
\sum_{\gamma'\not\sim\gamma}w_{\gamma'}e^{a_{\gamma'}}\le a_\gamma,
\tag{4.1}
$$

则 Ueltschi Theorem 1 的 connected expansion 与 rooted bound 给出

$$
\left|\partial_{z_\gamma}\log\Xi\right|\le e^{a_\gamma}.
\tag{4.2}
$$

因此若两套 activities 沿直线插值均被同一包络控制，

$$
|\log\Xi(z')-\log\Xi(z)|
\le\sum_\gamma|z'_{\gamma}-z_{\gamma}|e^{a_\gamma}.
\tag{4.3}
$$

无变化的 activities 不出现在这个价单。不过，对遍布体积的 RG 残差直接用 (4.3) 仍会付体积价格。下一条是本轮真正回到共同律的相对版本。

### 4.2 RR3 定理：源有根相对余项振幅

设参考与实际 activities 为

$$
z_\gamma(x),\qquad\widetilde z_\gamma(x)=z_\gamma(x)e^{r_\gamma(x)},
\qquad |r_\gamma(x)|\le\epsilon s_\gamma,
$$

其中 $s_\gamma\ge1$ 是 polymer size。允许参考 activities 有符号；log 由下述受控 polydisc 上的 connected expansion 定义，并在正的物理配分函数处识别为实 log。并非仅凭两个端点为正就选择无零分支。假设存在严格余量 $\sigma>\epsilon$，使加权包络

$$
\widehat w_\gamma=w_\gamma e^{\sigma s_\gamma},\qquad
w_\gamma\ge\sup_x|z_\gamma(x)|
$$

满足 (4.1)。令 $A_B$ 包含所有随目标粗块 $x$ 改变的 activities 或相对残差：$\gamma\notin A_B$ 时，$z_\gamma(x)$ 与 $r_\gamma(x)$ 对 $x$ 都完全不变。定义

$$
M_B=\sum_{\gamma\in A_B}w_\gamma
e^{\sigma s_\gamma+a_\gamma},\qquad
R_{\rm eff}(x)=\log\Xi(\widetilde z(x))-\log\Xi(z(x)).
$$

则

$$
\boxed{\operatorname{osc}_{x}R_{\rm eff}
\le \frac{2\epsilon}{\sigma-\epsilon}\,M_B.}
\tag{4.4}
$$

**证明。** 用 connected expansion 的归一化簇系数 $\varphi(\gamma_1,\ldots,\gamma_n)$ 写

$$
R_{\rm eff}(x)=
\sum_{n\ge1}\sum_{\boldsymbol\gamma}\varphi(\boldsymbol\gamma)
\prod_i z_{\gamma_i}(x)
\left(e^{\sum_i r_{\gamma_i}(x)}-1\right).
\tag{4.5}
$$

比较两个 $x$ 时，完全不含 $A_B$ polymer 的簇逐项**精确取消**，即使其中很多 bulk 残差非零。令 $S=\sum_i s_{\gamma_i}$。其余每个簇在每侧的绝对值由

$$
|\varphi|\prod_iw_{\gamma_i}(e^{\epsilon S}-1)
\le\frac{\epsilon}{\sigma-\epsilon}
|\varphi|\prod_i\widehat w_{\gamma_i}
$$

控制，使用 $e^{\epsilon S}-1\le\epsilon S e^{\epsilon S}$ 和 $S e^{-(\sigma-\epsilon)S}\le(\sigma-\epsilon)^{-1}$。为含 $A_B$ 的每个簇选择/计数一个有根 occurrence，union bound 与 rooted estimate 使其总绝对权重不超过 $M_B$。两侧相加给 (4.4)。所有操作由加强后的绝对收敛合法化。□

这是**相对误差的粗坐标条件振幅**界。整体 $R_{\rm eff}$ 可以是 $O(\epsilon V)$，而 (4.4) 只为触及目标粗坐标的 connected clusters 付费。它没有要求全局 log-density 接近常数。

若真实快积分另外带有 Gaussian determinant、gauge-fixing、背景或 sewing prefactor，其参考/实际比值的 log 振幅必须另加进 $\kappa$。只有对所比较粗坐标完全相同的 prefactor 才取消；不能凭它在两个中心扇区形式相同就免单。这里的 KP 假设也必须在保留的中心偶背景下核验，不能声称任意强伴随背景自动满足。

### 4.3 一个全程可核验的阈值实例

取路径上的 singleton polymers，仅自相邻和近邻不相容，$s_\gamma=1$，$w_\gamma\le1/20$。取

$$
\sigma=a_\gamma=\log2,\qquad
\epsilon=\log(9/8).
$$

加权 KP 左侧至多 $3(1/20)\cdot2\cdot2=3/5<\log2$，可用有理界 $\log2\ge2/3$ 证。仅端点参考 activity 依赖粗值，在 $1/40$ 与 $1/20$ 间切换，故 $M_B\le1/5$。把每一个 activity 乘 $9/8$ 后，

$$
\operatorname{osc}R_{\rm eff}
\le\frac{2}{5}\frac{\log(9/8)}{\log(16/9)}
\le\frac{5}{56}.
\tag{4.6}
$$

最后一步用 $\log(9/8)\le1/8$、$\log(16/9)\ge14/25$。此界不随快路径长度增长。脚本核验到 128 个快 polymer，采用精确配分函数递推与 Fraction 比较；没有把有限实例当作一般定理证明。

### 4.4 坏背景必须按实际 likelihood 付费

如果 polymer 或条件影响证书只在 $C$ 上成立，不能仅用 $\nu(C^c)$ 小就丢弃它。固定同一个外部背景，在 $C$ 上将残差减去下端点，使

$$
1\le w=e^{R-c}\le e^\kappa.
$$

令

$$
p=\nu(G\cap C),\quad c_C=\nu(C),\quad
\mathbb E_\nu[w\mathbf1_{C^c}]\le B.
$$

则严格有

$$
\boxed{\mu(G)\ge\mu(G\cap C)
\ge\frac{p}{p+e^\kappa(c_C-p)+B}.}
\tag{4.7}
$$

**证明。** 好且认证集的未归一化质量至少 $p$，其余认证集质量至多 $e^\kappa(c_C-p)$，坏集质量至多 $B$。分式对前者单调增、对后两者单调减。□

若 $\nu(C^c)=N^{-2}$，但坏集的相对 likelihood 为 $N^3$，实际坏质量趋近 1。这个精确反例说明本轮不能把旧的 wrong-prior 漏洞换名字后重新引入。$B$ 必须由相同条件律下的大场/异常 polymer 预算支付。

## 5. 可交给后续粗 Wilson 构造的具体接口

需要交付四项可审查输入，才能真正改善 ETD07：

1. **实际律识别。** 粗参考与真实 even bridge 在同一坐标、背景、中心投影及 sewing 权重下有精确 density ratio；不能先把背景换成裸 Haar 后忘记换回。
2. **参考好事件质量。** 对所有所需桥端点与外部条件，$\nu(G_i\mid\mathrm{rest})\ge p_*$，或在认证域有明确 $p,c_C$。这不是只给一个无条件采样均值。
3. **局部相对 RG 价格。** 使用 RR2 的 $\kappa\le\epsilon|B|/(1-q)$，或 RR3 的 $\kappa\le2\epsilon M_B/(\sigma-\epsilon)$，且所有参数在目标物理尺度上一致。共同 center-blind bulk 只在证明满足精确取消条件时免单。
4. **实际坏集归一化预算。** 若不是全背景证书，给出 (4.7) 中的 likelihood-weighted $B$。

例如全背景情况下，$p_*\ge1/4$、$\kappa\le\log2$ 会给出 $\eta_*\ge1/7$。这是明确可验的靶值，不是我们已证明的 Wilson 参数。认证域版本用 (4.7)，而不是把 $p_*$ 减去一个裸测度坏概率。

还有一个独立的 observable 接口：粗好事件必须压制**实际待乘的比值或源插入**。对粗变量 $X$ 积掉快变量后，$\mathbb E[\prod_i b_i\mid X]$ 一般不等于 $\prod_i\mathbb E[b_i\mid X]$。本包的 density 转移不证明这一因子化；需给精确粗转移核、保留的 joint source，或对 joint conditional observable 的上界，才能接回 ETD07 的乘积论证。

**物理状态保持 OPEN。** 这些转移机制对 SU(2)、U(1) 或有限自旋模型都可成立；非阿贝尔区分必须出现在实际 Wilson 的参考好事件、marked fast integration、活动度/边界影响或大场预算中。一般比较定理不能单独证明 SU(2) 独有的物理质量间隙，也没有推出烟囱倍箱爬升或 $1/4097$ 门槛。

## 6. 核验与来源

运行 `python rr_relative_checks.py --output RR-CHECKS.json`。脚本只用 Python 标准库，核心接受判据全部是 Fraction 恒等式/不等式；少量 decimal/log 输出仅用于展示。

数学输入、实际读取范围、旧能力卡复用记录见 `RR-SOURCES.md`。本包没有运行 Fable/Lean，也没有调用未公开内部模型。
