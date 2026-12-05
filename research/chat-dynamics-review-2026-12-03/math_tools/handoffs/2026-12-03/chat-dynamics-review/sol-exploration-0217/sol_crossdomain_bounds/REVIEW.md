# 原 Wilson 条件桥的局部重叠与源加权下界

固定审阅基线 `075bad7ecf1adbb38c9a92b0b8db938b8d0e5406`。吸收 `b136ee3868a87ba7b0cba83e566cc7b6157442bc` 的 BRIDGE-OPERATOR，并对照 TUBE-THERMAL 与 PINNED-KRYLOV。本文的新增量是**带时间面似然分箱的桥核下界、同一源的二点差证书、重新条件配对时的热圈误差界**。精确对照使用有限模型。真正 Wilson 晚态、共同极限和条件采样仍需独立输入。

## 1. 继承接口与两个条件域

设 $X=X_0$ 为完整中央片，$P$ 为真实平稳正自伴物理转移，$D_b=I-P^b$，$b\ge2$。选中央片的活动空间链接 $E$，记 $G=\sigma(\mathcal B,X_{E^c})$。固定 $G$ 保留全部旧空间基本面半迹和活动块外中央链接。令 $Z$ 收集为原条件热浴所需的邻片坐标和时间接缝链接。原真空的外部条件律须给出

\[
 E[g(X)\mid\text{全部未释放场},\mathcal B]
 =E[g(X)\mid G,Z].
\]

在保留原 Wilson 链变量的局部 DLR 表示中，$Z$ 可取所有邻片空间链接与两侧时间缝链接，或任何包含所有触及活动链接之时间面的剩余变量的集合。采用规范固定、商空间、传递算子约化或端点提升时，要另验相同的条件律和物理 Hilbert 空间。可先在原链接路径定义条件化，再在同一物理规范不变子空间压缩。源 $W$、真空和协变活动块规则保持固定。

记 $Q:g(X)\mapsto E[g(X)\mid G,Z]$，$L=I-Q^*Q$。上游 BRIDGE 已证明 $D_b\succeq k_b(L)$，其中 $k_b(t)=bt/[1+(b-1)t]$。对精确投影也可直接沿用 TUBE 的双邻片线性预测证明。本轮借用该界。完整得分 $g(X)-E[g(X)\mid G,Z]$ 的成本为 $g^* L g$，其中央条件像 Gram 为 $g^*L^2g$。两个新配对实验均保留这个原成本。

固定 $G=g_0$，定义 $\mu_{g_0}=\mathcal L(X\mid G=g_0)$ 与 $\nu_{g_0}=\mathcal L(Z\mid G=g_0)$。设 $q_{g_0,x}=d\mathcal L(Z\mid X=x)/d\nu_{g_0}$ 有共同可测版本。密度条件在下面的有限 Wilson DLR 分解下成立。出现中心连续标签或奇异旧面纤维时，所有陈述均针对正则条件律几乎处处。后文的外层样本对是 $X,X'\sim\mu_{g_0}$ 给定同一个 $G$ 条件独立；$Z$ 尚未固定。固定同一个 $G,Z$ 的热浴样本对用于测原 $L$。两种样本对承担不同的二次型。

## 2. 从桥核点态下界到物理损失

桥 Dirichlet 核和配对公式为

\[
 \kappa_{g_0}(x,x')=\int q_{g_0,x}(z)q_{g_0,x'}(z)\,\nu_{g_0}(dz),\qquad
 F^*LF=\frac12 E_{G}\!\int (\Delta F)^*(\Delta F)\,\kappa_{G}\,d(\mu_G\otimes\mu_G).
\]

这里 $\Delta F=F(x)-F(x')$。证明是把 $E\operatorname{Var}(F\mid G,Z)$ 写成同一 $G,Z$ 下两个独立热浴完成的二点差，再由 Bayes 写成 $\mu_G\otimes\mu_G$ 密度。该恒等式对任何有限复目标表成立。

取固定 $\tau>0$ 和对称的可测权 $0\le j(G;x,x')\le1$，若

\[
 \kappa_G\ge (\tau/b)j,
 \qquad
 F^*J_jF=\tfrac12 E_{G,\mu_G\otimes\mu_G}[j(\Delta F)^*(\Delta F)],
\]

则 $0\preceq J_j\preceq I-\Pi_G\preceq I$。原桥核恒等式给 $L\succeq(\tau/b)J_j$。若交叉密度的可验下界为 $\underline\kappa$，可直接取 $j=\min(1,b\underline\kappa/\tau)$。$k_b(t)=\frac b{b-1}[1-(1+(b-1)t)^{-1}]$ 在正半轴算子单调，且凹性给 $k_b((\tau/b)u)\ge u k_b(\tau/b)$ 对 $0\le u\le1$。因此

\[
 \boxed{\quad W^*D_bW\succeq k_b(\tau/b) W^*J_jW.
 \quad}
\]

共同的 $W^*J_jW\succeq\eta A$ 即给至少 $\eta\tau/(1+\tau)$ 的物理损失。证书允许某些配置对完全失去重叠，源在可认证对上的二点差须仍承载共同份额。权 $j$ 可以只依赖已固定的动作、活动块和局部时间分箱。若只有逐列正矩，应保留完整矩阵和同源 Gram 的最弱方向。

## 3. 从时间面作用读出点态桥核

### 邻片似然比分箱

令 $P_x=\mathcal L(Z\mid X=x)$，省略固定的 $g_0$。取两端点交换时不变的有限可测分箱 $D_l=D_l(g_0,x,x')$。每个箱内有

\[
 \operatorname*{ess\,osc}_{z\in D_l}\log(q_x/q_{x'})\le 2d_l.
\]

若 $\nu(D_l)=0$ 或一端点概率为零，该箱贡献设零。逐箱以 $\nu$ 作 Cauchy–Schwarz，得到

\[
 \boxed{\quad \underline\kappa_{\rm bins}
 =\sum_l \operatorname{sech}^2(d_l/2)
 \frac{P_x(D_l)P_{x'}(D_l)}{\nu(D_l)}\le \kappa_{g_0}(x,x').\quad}
\]

常数由归一化 Hellinger 亲和度给出。对箱内条件概率的似然比 $R$，$E[R]=1$，设 $0<m\le R\le M$，$\log(M/m)\le2d_l$。平方根弦的下界给

\[
 E\sqrt R\ge \frac{1+\sqrt{mM}}{\sqrt m+\sqrt M}
 =\frac{1+\sqrt{mM}}{2(mM)^{1/4}\cosh(\tfrac14\log(M/m))}
 \ge\operatorname{sech}(d_l/2).
\]

归一化只平移对数似然比，因此无需估计这个归一化的未知常数。再乘回两个箱概率的几何均值，给逐箱 Cauchy–Schwarz 所需的亲和度下界。只取一个箱也合法。稀有箱可贡献 $O(1/b)$，当两个端点及背景都以 $O(1/b)$ 的概率落入同一箱时，概率乘积除以背景概率后恢复该尺度。移去分母或用整个空间的 Hellinger 平方会损失这条信息。反过来，忽略有限箱内似然振幅直接乘两个粗概率也可能高估原桥核。

### 原 Wilson 局部表达

采用约定 $\exp[\beta\sum_p \frac12\operatorname{tr} U_p]$。沿固定 $G=g_0$ 的活动链接纤维，条件 Gibbs 律写作

\[
 \pi_z(dx\mid g_0)=e^{V_z(x)}\lambda_{g_0}(dx)/N_z,
 \qquad V_z(x)=\beta\sum_{p\text{ 为触及 }E\text{ 的时间面}}\tfrac12\operatorname{tr} U_p(x,z).
\]

$\lambda_{g_0}$ 是活动链接乘积 Haar 对旧面值的条件参考测度，外部中央链接已固定。空间面作用在纤维上固定。各 $\pi_z$ 对共同 $\lambda_{g_0}$ 密度严格正，故边际 $\mu_{g_0}$ 亦等价于该参考。Bayes 给 $q_x(z)=(d\pi_z/d\mu_{g_0})(x)$，其二端点似然比满足

\[
 \log(q_x(z)/q_{x'}(z))=V_z(x)-V_z(x')-\log\frac{(d\mu_{g_0}/d\lambda_{g_0})(x)}{(d\mu_{g_0}/d\lambda_{g_0})(x')}.
\]

因此仅用显式时间面作用差 $V_z(x)-V_z(x')$ 即可定箱。符号翻转时箱集合应按同一规则重标号。$N_z$ 消去，中央真空边际密度只提供与 $z$ 无关的平移。若想使用有限箱概率版本，仍须取得 $Z\mid X=x$、$Z\mid X=x'$ 与 $Z\mid G=g_0$ 的真正条件概率或严谨界。可冻结少量箱，验证可靠概率下端和背景概率上端，未经控制的拟合值不构成点态证书。

一个完全解析的弱版本来自通常非退化时间几何。每条活动空间链接属于两个相邻时间面，且一个时间面只包含一条中央空间链接。酉矩阵相乘保持算子范数，因此

\[
 |V_z(x)-V_z(x')|\le 2\beta\sum_{e\in E}\|U_e-U'_e\|_{\mathrm{op}}.
\]

用整箱的似然比振幅得 $\underline\kappa=\operatorname{sech}^2(\beta\sum_E\|U-U'\|_{\mathrm{op}})$。若几何有额外重复，改用实际时间面重数。上述软权可直接解析构造，不需学习条件逆矩阵。若给定一列截止满足 $\beta\le c\log b$，则选任意固定 $r$ 满足 $0<2cr<1$。对 $\sum_E\|U-U'\|_{\mathrm{op}}\le r$，$b\underline\kappa\ge b^{1-2cr}$，最终可达任意固定 $\tau$。所以一个有明确输入的猜想是：在匹配的物理晚态与扩盒上，具有固定距离半径的同纤维对仍有公共 $\eta$ 的源加权方差。此处的沿轨迹 β 上界和近对覆盖均待证。

### 从可接近纤维对扩大覆盖

若近对集合 $N$ 对称，设 $J_N$ 以 $j=\mathbf1_N$ 定义。对一些对 $(x,x')$，若同纤维中与两端都属于 $N$ 的中间点集合有 $\mu_G$ 质量至少 $a>0$，记这些对为 $C_a$。沿二段路径平方差不等式，先在中间点积分，再在端点积分，给

\[
 J_{C_a}\preceq (4/a)J_N.
\]

计算为 $|f(x)-f(x')|^2\le(2/a)\int_{N(x)\cap N(x')}(|f(x)-f(y)|^2+|f(x')-f(y)|^2)\mu_G(dy)$，再分别扩大两次非负积分。于是若 $W^*J_{C_a}W\succeq\eta A$，近对端就有 $a\eta/4$ 份额。可只验证目标敏感对上的中间覆盖，允许孤立的旧面纤维分量。该比较是连续二跳版本，沿用标准 Dirichlet 路径比较的思想。

## 4. 重新按旧域配对时的热圈误差

TUBE-THERMAL 已给固定有限空间、普通真空与普通热迹圈的段根密度误差。另一处要支付的是 $G$ 固定后两端点在各环境**重新抽取**。这两种中央边际的条件核一般不同。

这一差异可以精确核算。设两个有限测度 $M(dg_0,dx)=m(dg_0)\mu_{g_0}(dx)$ 与 $N(dg_0,dx)=n(dg_0)\nu_{g_0}(dx)$。此节的 $\nu_{g_0}$ 是另一环境的中央条件边际。不要求 $M,N$ 归一。分别按各自条件律取 $r$ 个独立端点，得到 $\Lambda_M^{(r)}=m\mu^{\otimes r}$ 和 $\Lambda_N^{(r)}=n\nu^{\otimes r}$。用共同支配测度表示根密度，有

\[
 \boxed{\quad \|\sqrt{\Lambda_M^{(r)}}-\sqrt{\Lambda_N^{(r)}}\|_2
 \le \sqrt r\,\|\sqrt M-\sqrt N\|_2 .\quad}
\]

证明是条件亲和度 $h(g_0)$ 变成 $h(g_0)^r$，再用 $1-h^r\le r(1-h)$。边际质量差 $\|\sqrt m-\sqrt n\|_2^2$ 只出现一次。相同的分解也证明边际化不会增大根密度距离。系数对于某些近邻二元律渐近锐利。

应用 TUBE 的段预算 $e_{N,\ell}$，把 $M$ 取为真实真空在 $(G,X)$ 上的投影，把第二个测度取为 $(1+S_N)$ 倍的热圈投影。沿用相同冻结权 $j$ 和相同中央函数 $w=Wu$，$\|w\|_\infty\le B_u$。由 $|\sqrt{j/2}(w(x)-w(x'))|\le\sqrt2 B_u$ 及逆三角，得到

\[
 \left|\sqrt{1+S_N}\sqrt{u^*W^*J_j^{\rm circ}Wu}
 -\sqrt{u^*W^*J_j^{\rm vac}Wu}\right|\le 2B_u e_{N,\ell}.
\]

要求整个 $(G,X)$ 落在共同段内。若热圈测的是两壁读数 $m(X,X_L)$，把 $(X,X_L)$ 作为一个端点整体，令配对给定 $G$ 后依各环境在该整体上的条件律重新抽取，且共同段覆盖远壁 $X_L$。先把同一 $m$ 的配对范数转到真空，再以真空的 $\|m-W\|_2$ 支付 TUBE 远壁误差。对应的扩充二点算子仍满足 $J_j\preceq I$，因为 $j$ 仍只读取每端点的中央片。若冻结权来自热圈条件概率，下界的真空点态合法性还需单独转移。解析作用差的权在两环境分别使用同一局部 DLR 合同，可直接免除此项。绝对误差能否对所有目标方向相对可用，仍由同源 $B_u/\|Wu\|$ 和热迹预算决定。

## 5. 可执行读法与对照

固定一个有限盒、实际传播高度表 $W=(P^{n_i}M)$、活动块和 $j$。按原中央边际抽 $G$，给同一个 $G$ 独立抽中央完整片 $X,X'$。生成两组独立未来读世界。每组分别给各端点抽真实未来，记 $U_i,U'_i$，$E[U_i\mid X]=W(X)$ 与 $E[U'_i\mid X']=W(X')$。则

\[
 W^*J_jW=\tfrac12 E[j\operatorname{Herm}((U_1-U'_1)^*(U_2-U'_2))].
\]

真正的未来应重新接在各自完整中央片，不能复用决定桥箱的原邻片。训练可冻结分箱、方向、块或者替代 $j$ 的保守规则。独立验证须支付条件采样、全矩阵误差、配对和物理同源分母。第一优先可比较解析软权、邻片稀有箱权和原桥 $L$ 的实际完整目标 Gram。在活动几何使 $W$ 成为 $G$-可测时，三者在该方向都失效，应换可释放的活动集或同源合法目标。

**精确二态正链。** $X_t\in\{\pm1\}$ 等权，$P(x,y)=(1+\lambda xy)/2$，$0\le\lambda<1$，$G$ 平凡，$W(X)=X$。独立过去和未来邻居的桥给 $L$ 在 $W$ 上的本征值 $\ell=(1-\lambda^2)/(1+\lambda^2)$。不同端点全局 Hellinger 平方为 $(1-\lambda^2)^2$。取 $D=\{X_{-1}\ne X_1\}$，两端点和背景的箱概率都为 $(1-\lambda^2)/2$，箱内似然比振幅零。局部化后的核下端是 $(1-\lambda^2)/2$。若 $\lambda=1-1/b$，局部下端至少 $3/(4b)$，因此以 $\tau=3/4$ 取 $j$，$J_j$ 在 $W$ 上为1，物理损失至少 $3/7$。整体 Hellinger 版本的 $b\underline\kappa$ 至多 $4/b$。这个对照给出分箱的尺度改善。

**无隙标度反例。** 将同一链改成 $\lambda=1-1/b^2$。同旧域静态方差份额仍为1，原桥核 $\ell\le2/b^2$，所以任意满足比较合同的 $j$ 在 W 上至多 $2/(\tau b)$，同时真实物理粗步损失 $1-\lambda^b\le1/b$。每个有限模型仍有正谱隙，固定粗步的序列边界无共同正数。若要求一个本身无隙的过程，可把同类独立自旋以 $\lambda_n\uparrow1$ 合成可逆 Markov 乘积。选择第 $n$ 自旋作为目标，其他中心及时间邻片坐标均无辅助信号，$D_b$ 在这些本征向量上趋零。

**几何盲核。** 若某个 $W$ 方向在每个纤维上为常数，则哪怕 $Z$ 对端点完全不含信息、$\kappa\equiv1$，该方向二点差仍零。这同时解释为何条件重叠大和旧面外目标方差必须分别核实。

## 6. 审计范围与剩余输入

相关上游 [BRIDGE-OPERATOR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b136ee3868a87ba7b0cba83e566cc7b6157442bc/research/frontier-method-distillation-2026-12-03/fusion-0106/BRIDGE-OPERATOR.md) 已给完整桥算子、固定探针二矩下界、两壁热圈增量和 Gaussian 对照。[TUBE-THERMAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b136ee3868a87ba7b0cba83e566cc7b6157442bc/research/frontier-method-distillation-2026-12-03/ramanujan-bundle-1204/TUBE-THERMAL.md) 已给双壁线性预测、固定物理时间管及共同辅助核的根范数比较。[PINNED-KRYLOV](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b136ee3868a87ba7b0cba83e566cc7b6157442bc/research/frontier-method-distillation-2026-12-03/ramanujan-bundle-1204/PINNED-KRYLOV.md) 已给条件预测 Gram 的多项式上证书。三份全文已读，未重复认领。这轮把标准数据增广、似然亲和度、Dirichlet 比较与二点重新条件配对接入已有物理桥算子。具体 Wilson 分箱、源加权二点门槛及重新条件配对误差为本交接的增量。未作全球原创性检索。

原始文献的实读范围记录在 [SOURCES.json](SOURCES.json)。[check.py](check.py) 与 [results.json](results.json) 使用标准库有理数完成 7 组、877 条有限检查。它们覆盖公式符号、稀有箱增益、真实慢模、非对易算子比较及双抽样根误差；没有运行 Wilson 链、外部主控或生产实验。

未付的实质输入是同一原作用和物理相的可控条件抽样，尤其是给 $G$ 的中央边际双抽和重新条件未来；采用数据分箱时的端点/背景概率严格合同；同一 Ward 源在固定 $\tau/b$ 权下的晚态共同覆盖；热纯度、扩盒去截止和全物理谱的源覆盖。可直接在有限盒利用精确几何作用差权证伪某个活动块，得到正值后仍应保留物理高度、同源分母和共同极限的独立验收。
