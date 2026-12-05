# 全空间已有实质估计；下一步是晚态响应的稳定性

2026-12-03。增量审阅覆盖截至 19:12:40 UTC 的公开发行；19:35 UTC 再查发行清单仍为同一最新版本。本文与 17:55、18:21 两份旧报告并存，不回改历史结论。审阅、资料筛选与新增有限代数检查；没有 Wilson 生产采样，没有唤醒主控，没有声称质量间隙已经证明。

## 一、直接判断

**这一轮确有“全空间成功”的实质内容。** 新稿把若干估计放到固定有限耦合的同一无限格 Wilson Gibbs 态中，允许旧信息读取整个半空间，并给出任意平方可和空间平移系数的统一逆矩上界。这已经超出 4³、6³ 两盒的统计观察。

准确地说，推进发生在三个位置：同一指定态上的反射与全局条件独立；整个空间上的观测成本；固定有限时间表的共同空间逼近。尚未取得的是同一归一晚态在无限传播中持续保留的动力学余量。无质量模型也通过当前早阶逼近检验，所以本轮不能视为质量间隙的数值确认。

证明状态应保留分层：这些是仓库给出推导的研究结论；本轮读取并核查了关键估计、有限反演的计费和模型反例，重新运行了指定脚本。普通轴全局 Markov、斜墙、DLR 极限及连续源匹配尚未在本次工作中完成全链独立学术认证。有限模型和 Lean 标量通过不等于上述无限维分析已经形式化。

### 固定输入

| 版本 | 核心内容 | 本轮处理 |
|---|---|---|
| [mirror-state `c4e6da85`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/README.md) | 指定无限格态的普通轴、斜反射、联合谱、局域红外与固定表响应 | 读取普通轴和必要上游，核对依赖与量词 |
| [mirror-axis `90ed7a23`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/README.md) | 两列最弱组合、显式空间宽度、整半空间预测 | 六份主稿实质审阅，两个脚本复算 |
| [mirror-width `e90768aa`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/README.md) | 810 的逆矩常数、真实时间块、无质量符号源对照 | 六份主稿实质审阅，四份报告复算 |
| [tilted-cross `0b0fb835`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b0fb835364f5e12b7ba3c17bf2a55abfd44c873/research/tilted-cross-2026-12-03/math_tools/handoffs/2026-12-03/tilted-cross/README.md) | 旧线残差增益、补墙成本、固定物理厚带和倍增判据 | 读取新理论接口；未重放其 128 条原链 |
| [wall-increment `49ab7fa2`](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/49ab7fa25fe8e635f5b92493fd0da942cbd05dc2/research/wall-increment-2026-12-03/math_tools/handoffs/2026-12-03/wall-increment/README.md) | 墙外新增词、两时间相消、固定物理布局 | 核查投影身份和范围；未重跑旧纯度梯 |

## 二、“全空间”中已经推进了哪一关

### 1. 无限墙的结构被单独处理

上游先在原 Wilson 律中作合法时间规变，将普通层间作用写成四元数的严格正核。有限边指数核的单射性使相邻整片边缘能决定延伸。然后用真实边缘串接、边界阶相对熵及不交窗口，证明新拼接律确实满足 DLR，最后才传回原指定态的整片 Markov 性与反射正性。斜面另外处理，不能由普通反射直接宣布。

这一环有实际价值：局部作用能在一张墙两侧拆开，并不自动排除从无穷远留下的共同随机性。研究稿明确保留了 Israel 类型反例。Kuik 1988 的两篇工作提供了直接历史背景；其中《Markov and stability properties…》在有限自旋、可逆转移矩阵条件下已建立相邻平面决定性和多相区的全局 Markov 性。本项目要评估的具体内容是连续 SU(2)、规范变量、辅助墙及斜向接缝的适配，不能把一般 Markov 思路本身称为新发现。[Kuik 原期刊摘要](https://link.springer.com/article/10.1007/BF01224126)；[原作用普通轴稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/corner-team/seed19-sources.md)。

### 2. 空间求和不再自动损失一个体积因子

固定宽度 W 的局域交换奇词 g，空间平移 U_x，反射物理像 [g]。新稿得到

\[
\sum_{j\ge0}\langle[g_b],P^j[g_b]\rangle
\le810W^4\|g\|_{\rm raw}^2\|b\|_{\ell^2(\mathbb Z^3)}^2,
\qquad g_b=\sum_xb_xU_xg.
\]

该式先覆盖任意有限支撑系数，后延拓到 ℓ²。因此，可以让求和盒任意增大，而右侧常数不再乘盒体积。它支付的是观测词的一个时间逆矩，不是正谱支持的严格下端。也不能仅凭它给空间 Haar 零测集上的“精确零动量纤维”指定值。[ODD(C)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/ODD.md)。

对真正的整个旧半空间，另一包得到

\[
\|\Pi_Ag\|^2\le99(W/n)^4\|g\|_{\rm raw}^2,\qquad n\ge20.
\]

新 ODD 版本在与交换镜对易的法向、间隔 n≥4W 时将旧预测份额压到 .082 以下。n 是几何分隔；多个围住目标的半空间不能将这些上端直接相加。[mirror-axis ODD](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/ODD.md)。

### 3. 两列相消和真实时间块被保留下来

针对 `v=sgn(p_xz−p_yz)`，`Pv,P²v` 的共同 Gram 最小方向被显式控制。证明使用原符号源的跳跃，与一步平滑后的角向正则性区分两列；不能免费改换成 Ward 应力源。

mirror-axis 在 `2≤β≤3` 的充分宽度是 `W=2^50000001`，相对范数误差甚至小于 `2^-40000`。mirror-width 用另一套通用块估计给 `W=2^3023656976385` 支付 1% 相对范数误差。两者都只是极保守的充分上界，不能比较成实际所需网格大小，也没有实际枚举这些字典。

更值得保留的是 BLOCKS 的矩阵身份：以真实 `J+1` 片边缘在一个有限中央接缝重接，所有 i,j≤J 同时满足

\[
E_\rho[\bar v_{-i}v_j]-E_\sigma[\bar v_{-i}v_j]
=\langle(I-B)P^iv,(I-B)P^jv\rangle.
\]

它保留了真实块内的全部时间交叉。一般错误的 `BP^i=(BPB)^i` 没有被使用。绝对误差有显式率，但任意增长时间表的相对误差还须支付最小 Gram 特征值。[BLOCKS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/BLOCKS.md)。

## 三、为什么这还没有到质量间隙

当前证明的量词形如

\[
\text{每个固定有限时间表 }J,\ \text{每个误差 }\epsilon>0,
\quad\exists\text{ 有限空间宽度 }W(J,\epsilon,\beta).
\]

我们需要的动力学输入则要求晚阶 n 无界时，仍能在允许的物理宽度、词表成本和误差预算下留下共同正余量。`对每个 J 有一个 W` 没有控制 `W` 随 J 增长的速度。新块估计中，单列相对逼近允许的时间范围约为 `J≤(log₂log₂R)/16`，尚远于固定物理或扩散尺度的目标。

无质量对照把这一区别显示得很清楚。mirror-width 的四维无质量格自由场，取同型符号差分源，中央立方半径 4 的最坏相对平方误差约 2.0476%，半径 5 已约 .7281%，通过 1% **平方**门槛；源谱底仍为零。Wilson 的巨大宽度使用 1% **范数**门槛，不能直接与该半径作定量优劣比较。[TEST](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/TEST.md)。

`>.9998` 的新增信息份额也不是时间收缩率。它使用中央片旧半空间和极大的新盒；旧域虽贴盒边，距源仍极远。“全空间”意味着信息区域确实无限，未意味着所有低能集体模式都被压住。

## 四、本轮可加入工具库的具体接口

详证和反例见 [mirror_width/REVIEW.md](mirror_width/REVIEW.md)、[mirror_axis/REVIEW.md](mirror_axis/REVIEW.md)。以下是标准 Hilbert 空间原理在本轮已付估计上的应用，不声称这些一般引理原创，也不声称真实 Wilson 晚态输入已经成立。

### 已能落地的跨包组合

在同一无限格态和符号源上，取 `m=aPv+bP²v≠0`。mirror-axis 的中央投影 `g` 有相对范数误差 `ε≤2^-40000<.001`、宽度 `W=2^50000001`。把它接到 mirror-width 的整半空间预测上界：旧信息 A 可读距支架至少 `4W` 的 z 半空间的全部时间，J 包含 A 和近盒，则

\[
\frac{\|(\Pi_J-\Pi_A)m\|^2}{\|m\|^2}
\ge1-\epsilon^2-(\epsilon+\sqrt{.082})^2>.917055.
\]

这是对两份估计的同源整合，作用在共同中央片路径 L² 上；不使用错误的条件期望塔式替换。它扩大了可允许的旧信息范围，仍仅支付早期两列与巨大充分宽度。[完整条件与推导](mirror_width/CROSS_PACKAGE.md)。

### A. 用全空间观测框架下控物理转移缺陷

令 `D=I−P`，定义

\[
A_gb=\sum_xb_x[U_xg],\qquad C_g=810W^4\|g\|_{\rm raw}^2.
\]

已有估计就是 `A_g*D^(-1)A_g≤C_gI`，逆按正能量谱二次型处理。它推出

\[
\boxed{\mathcal F_g:=A_gA_g^*\preceq C_g(I-P).}
\]

因此，对真正同源晚态 `m_n=P^nv`，如果能在无界子列证明

\[
\frac{\sum_x|\langle[U_xg],m_n\rangle|^2}{\|m_n\|^2}\ge\eta>0,
\]

则同一晚态的缺陷比例至少 `η/C_g`。对 `P=e^(−hH)`，源阈值至少

\[
\Delta_v\ge-h^{-1}\log(1-\eta/C_g).
\]

这里假设 `m_n≠0`、`0<η/C_g<1`。已有有限时间逆矩排除了 A_g 的零能分量；不能将核上置零的伪逆界当成这一输入。这给“全空间成功”一个很具体的去向：原作用已经提供一侧的逆矩成本，现在要下控所有空间响应的平方和。这里构造的是物理 Hilbert 空间上的观测正算子，不是拿热浴算法的混合率冒充质量。

更省预算的完整交叉版是

\[
\overline M\succeq A^*D^{-1}A,\quad b=A^*m
\quad\Longrightarrow\quad
\langle m,Dm\rangle\ge b^*\overline M^\dagger b.
\]

核与值域、所有时间和空间交叉、同一归一分母须一起保留。若只能证明近似合成

\[
\|m_n-Ab_n\|\le\epsilon\|m_n\|,
\quad\|b_n\|\le K\|m_n\|,
\quad A^*D^{-1}A\preceq CI,
\]

这里要求 `0≤ε<1`、`m_n≠0`、`0<C,K<∞`；则缺陷比例至少 `(1−ε)²/(CK²)`。这个式子把欠缺压成可研究的**稳定展开系数成本 K**。仅让近似误差变小，同时让 K 任意爆炸，仍可兼容无隙。

### B. 将一格逆矩成本压到物理块，保留单位成本

对整数 r≥1，函数演算给

\[
A^*(I-P^r)^{-1}A
\preceq(1-r^{-1})G+r^{-1}M,
\quad G=A^*A,\quad M=A^*(I-P)^{-1}A.
\]

若 `G≤BI,M≤CI`，新预算是 `B+(C−B)/r`。这使长时间逆矩部分可随物理块长分摊；零转移端点仍需单位成本，不能只写 C/r。此式没有支付 B、C 随细化的缩放，也没有证明晚态响应。

### C. 直接测晚态需要多宽的空间字典

若同一晚态的中央交换奇正交投影 g_n 满足相对范数误差 ε、支架宽 W_n，则由时间整片 Markov 性先识别远时间半空间投影，再用奇词界，得到

\[
\boxed{
\frac{\|P^{n+r}v\|}{\|P^nv\|}
\le\epsilon+\sqrt{99}(W_n/r)^2,\qquad r\ge20.}
\]

固定宽度在一个无界子列成立，就能选固定延迟 r 得共同收缩。若只有所有大阶上的 `W_n=O(n^α)`，0<α<1 的递推仅给伸展指数上端，α=1 仅给幂律，仍不排除无隙。连续化时要控制的是物理延迟 ar，不是要求 r 在格步单位永远不变。

### D. 容许多项式损失的倍增路线

tilted-cross 的物理厚带另给一条较宽松目标：同一归一正谱 `c(T)` 若在所有倍增时距满足

\[
c(2T)\le KT^p c(T)^2,
\]

则

\[
\Delta_v\ge\frac{-\log c(T_0)-\log K-p\log(2T_0)}{T_0}.
\]

只要右侧正，便有指数率。时间用固定单位无量纲化。我们另写了有限前缀加无界对数尾预算的可停止证书；没有尾预算时，任何固定前缀都不够。[独立推导与精确反例](dyadic_bridge/REVIEW.md)。

这几条是不同接口：逆矩框架直接估缺陷，宽度桥估范数比，厚带估同源 Laplace 倍增比。它们能共享原时间块和配对数据，但不能未经推导交换响应数字。

## 五、重点吸收哪些文献

完整八篇接口表、原文位置、限制及检索边界见 [literature_fullspace/REVIEW.md](literature_fullspace/REVIEW.md)。本轮作的是定向原文筛选，未声称穷尽文献。

**Owhadi 的算子适配多尺度基最贴近 K 的问题。** 它以嵌套测量和能量极小恢复组织基，使不同尺度在能量内积中正交，并分别证明局域化和条件数。应借这一构造方式，在已知受限逆矩界的词族中找稳定展开；不能借用原椭圆 PDE 已有的全局 coercivity，直接假定 Wilson 的 D 逆有界。[原文](https://arxiv.org/abs/1503.03467)。

**Kastoryano–Lucia 最值得借的是多切口平均。** 单次重叠分解每层丢固定比例会使最终常数归零；其递推通过多种分割把成本改成

\[
\lambda_k\ge\frac{1-2\delta_k}{1+1/s_k}\lambda_{k-1}.
\]

可求和的投影角误差与重复覆盖成本保住乘积。它启发我们控制整个白化词空间，并让每次扩块产生的新方向继续被覆盖。原定理针对有限程无挫折 Hamiltonian，不能直接套 Wilson 物理 Hamiltonian。[原文 §4](https://arxiv.org/abs/1705.09491)。

**Caputo–Chen–Parisi 允许分量内部复杂、分量间可控。** 随机局域化给弱相互作用块的熵分解，定理中的 `R=2 max_i sup_ψ λmax(Cov μ_i^ψ)` 和跨块矩阵 Γ 满足 `Rλmax(Γ)<1` 时，可以传递整体常数。该结构与“先保留真实强块，再控制连接”吻合。其全外场倾斜协方差条件远强于一次未扰动真空 Gram；有限自旋成对势也需另行推广到连续群与多环有效作用。[原文 §2.5](https://arxiv.org/html/2503.19419v1#S2.SS5)。

**Bauerschmidt–Bodineau、Shenfeld 提供累计尺度费用的语言。** 多尺度曲率与 Lipschitz 输运可以搬运泛函不等式；但已知参照场有质量，一致输运常数正是要付的动力学，不可作为免费输入。[BB 原文](https://doi.org/10.1002/cpa.21926)；[Shenfeld 更新 v4](https://arxiv.org/abs/2205.01642)。

**Duminil-Copin–Tassion 提供有限块到无穷远的成功范式。** 其修正 Simon 不等式给一个有限集的边界传出总量；低于 1 后可重复迭代。我们要寻找的是 Wilson 同源、矩阵或带符号版本的合法连接估计。原随机电流和铁磁相关不等式不自动适用于 SU(2)。[原文 Lemma 2.7](https://arxiv.org/abs/1502.03050)。

这些文献未提供已经填满各向同性连续 Wilson 缺口的现成定理。其价值在于指明新工具应具有哪些稳定性和闭合性质。

## 六、下一轮建议交付三个可验目标

1. **共同尺度账本。** 同一源和相下记录 `(a,β,h,n,W_n,ε_n,G_n,Mbar_n,b_n)`。当前的两列宽度只是 n 很小的样本；应比较晚阶宽度、逆矩费用和响应比例怎样一起变化。不要分别优化三个不再对应同一波的数字。
2. **以新框架为目标构造字典。** 从真实时间块、规范不变空间词和必要反射开始；按受限逆矩或物理缺陷能量作正交化，保留跨词交叉。要求扩块、条件积分和时间传播后，新方向仍可由字典表示，且相对遗漏与系数成本有明确预算。有限表上可以先求 `b*Mbar^†b/||m||²`，再研究为何该量能在无界阶持续正。
3. **同时保留阴性和阳性对照。** 无质量符号源必须最终不通过有隙判据；有隙连续阈值也要保留，以发现充分条件过强。固定有限秩框架对有隙但无底原子的模型仍可能响应趋零。因此可扩字典，也可改攻倍增对数费用；一次路线失败不等于质量间隙不存在。

仍有四项大责任：指定态反射与极限证明的独立核验；无界晚态共同预算；固定物理尺度细化和源归一；从所选源到全谱的逐相覆盖。对一般紧单规范群的 Clay 全范围还须额外推广，不能把 SU(2) 单通道结果当作全部群的结论。

## 七、对本轮进展的评价

可以比上一轮更乐观地评价**研究结构**：空间体积不再出现在若干关键成本里；真实有限时间块和无限半空间首次可以在同一套估计中对接；动力学的欠缺也由笼统的“长时难”变成了稳定展开成本、全空间响应矩阵和逐层费用。

目前没有证据把这种结构进展量化为“证明快完成”或某个成功概率。最值得期待的下一次跃迁，是证明上述一个预算在晚态上可重复，而不只是再提高早期预测份额。届时才能把已经获得的全空间控制用来制造真正的时间收缩。

## 八、复算及发布范围

- mirror-axis：重跑 width.py、odd.py，核有限几何、反演指数、5292 项有理几何列及无质量模型预算。
- mirror-width：重跑 blocks.py、gram.py、odd.py、free.py，四份输出与固定 JSON 一致。自由场使用发布的 458 个 Green 元整数区间重新算矩阵；没有重跑整数热核生成器。
- 新接口：完整交叉框架/Schur 三项精确矩阵对照，1040 项物理步长压缩检查，固定秩有隙失败例；4 组集体慢模反例；84 项倍增消元、99 项有隙/无隙同倍增比及微小谱尾对照。
- 未在本轮运行 Lean、生产链、旧纯度梯或外部完整形式化工程。此前 PR 有自动代码审阅意见；本轮据此加强了检查器的优化模式防护、输出基线比较、失败诊断、依赖和跨平台散列入口。自动代码审阅不是数学定理认可。

本次新增材料接入已有公开 PR 和研究分支，保留旧文件与原固定来源；没有自动合并主分支，也不以公开 PR 代替本地主控队列的确认。
