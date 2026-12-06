# 共同测度主攻：十轮真实 ETD 回攻与联合下一门槛

日期：2026-12-06。起始基线：15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9。
本轮后段接入 6.2 的 ETD08 证明、作者检查记录及状态更新，整合父提交为 223ea1e。

**本轮完成十轮真正的“遇阻—公开检索蒸馏—回到同一缺口”循环。现在的主攻对象是实际共同骨架上的标记参考熵，并以幸存路径的接地能量作为并行入口。四维物理质量间隙仍为 OPEN。**

十轮由 BC1–BC3、RR1–RR3、WS1–WS3 三条各三次的连续回攻链和 CM01 组成。独立审查、重跑脚本、合并 6.2 回件和发布均未另计循环。每轮的受阻尝试、新检索、读取范围、返回成果见 [EVENT-LEDGER.json](EVENT-LEDGER.json)。6.2 的十轮单独保留，没有加进我们的十轮计数。

## 一、原全片标架证书本身确实太稀有

ETD07 给出了真实偶扇区桥测度下一个严格正、但极小的好标架概率下界。下界很差，并不足以证明事件本身罕见。CM01 正是为解决这一差别而触发。

在原四维 Wilson 正混合中取自由内部切片，横向顶点数为 $V_s$，生成树外有 $K=2V_s+1$ 条弦。对指定的单侧树标架证书，定义

$$
\mathcal A_L=
\left\{\exists\,\text{容许生成树 }T,\ n\in S^2:
\sum_{e\notin T}d_e(n)\le L\right\}.
$$

它是已有不等式 $|b_i|\le\tanh[\beta\sum_e d_e]$ 给出固定收缩预算的充分事件。实际一链条件密度的球冠估计给出

$$
\|f_h\|_\infty\le\mathcal D_\beta
=32(1+6\beta)^{3/2}.
$$

逐次条件化可将这个上界用于弦的联合密度，不要求实际 Wilson 链接独立。只在参考 Haar 体积中使用各弦独立性：固定树与轴时，$d_e^2$ 在 $[0,1]$ 上均匀分布。小总偏差因而有精确单纯形价格。计入全部轴网与生成树选择后，

$$
\boxed{
\mathbb P_+\!\left(\mathcal A_L\mid\text{其余切片}\right)
\le
\min\left\{1,
6^{V_s-1}
\left\lceil\frac{16K^2}{L^2}\right\rceil
\frac{(8\mathcal D_\beta)^K L^{2K}}{(2K)!}
\right\}.}
$$

在 $\beta=2.3,\ V_s=128,\ K=257$ 的诊断几何上，目标取 $r=1/2$。有理数 $L=11/46$ 大于 $\operatorname{atanh}(r)/\beta$。整数交叉相乘严格验证

$$
\mathbb P_+(\text{这类证书给出 }|b_i|\le1/2)<10^{-300}.
$$

这里已经允许根据构型优化所有容许树与所有轴。独立审查另算得所用有理上界介于 $10^{-316}$ 和 $10^{-315}$。沿相应细化，其对数上界具有
$-2K\log K-\tfrac12K\log\beta+O(K)$ 的衰减。

**结论限于这个充分证书族。** 它没有证明真实 $|b_i|$ 很少收缩，没有否定质量间隙，也没有覆盖固定端点切片或任意粗有效作用。局部事件、一般逐顶点标架、粗尺度映射和有符号积分仍可研究。合理的裁决是停止把主要精力放在该全片事件原保底常数的优化上。

详见 [CM01 证明](CM01-ACTUAL-ALIGNMENT-RARITY.md) 和 [独立审查](CM01-INDEPENDENT-REVIEW.md)。

## 二、与 6.2 合流后，实际共同测度已有一个精确入口

6.2 的 LF1 在原 Wilson 细链接 cylinder 上给出

$$
b_n(A,B)=
\mathbb E_{\eta\mid A,B}^{\rm actual}\prod_j b_j(\eta).
$$

$\eta$ 是真正的共同骨架：冻结所有非 direction-3 链接、时间链接与共同离散标签后，各纵向层的私有 direction-3 链接才条件独立。这支付了一个特定 joint representation，不能扩大成任意粗化后的因子化。

同奇偶 seam allocation 的规范等价，先在恢复时间链接积分的完整核上成立；然后才能按骨架分层。不能在固定单个骨架时任意搬移 seam。三路定向审查均保留了这一顺序。

### 只改变一层符号，熵价格可以显式计算

固定端点 $A,B$ 和实际骨架 $\eta$，设层的实际正权重为 $Z_j(s)$，$s=0,1$，并定义

$$
F_j=\log\frac{Z_j(0)}{Z_j(1)},\qquad
C(F)=\log\cosh(F/2).
$$

保持实际骨架边际、其余层的符号条件律，以及每层给定符号后的全部实际内部条件律，只把可测选择的一层 $j_*(\eta)$ 改成公平位。这得到总 parity 平衡的参考。链式法则给出

$$
D(\widehat\nu_{A,B}\Vert\nu_{A,B})
=\mathbb E_{\eta\mid A,B}^{\rm actual}C(F_{j_*}).
$$

这里没有分别免费归一化两个符号，也没有替换骨架。推到 canonical parity 空间后，数据处理保证 KL 只减不增；不擅自保留等号。

### RR 的局部相对误差现在能以半价接上

若同一条件下的可计算比较权重 $\widehat Z_j$ 满足已证明的完整残差界

$$
R_j(s)=\log\frac{Z_j(s)}{\widehat Z_j(s)},\qquad
|R_j(0)-R_j(1)|\le\kappa_j,
$$

则 $|F_j-\widehat F_j|\le\kappa_j$。因为 $C'(F)=\tfrac12\tanh(F/2)$，选择上界最小的一层得到

$$
\boxed{
D(\widehat\nu_{A,B}\Vert\nu_{A,B})
\le
\mathbb E_{\eta\mid A,B}^{\rm actual}
\min_j\left[
\log\cosh(\widehat F_j/2)+\frac{\kappa_j}{2}
\right].}
$$

这是本轮与 6.2 联立后的具体推进：只改一位，因此这里不用把所有层的误差加起来。代价仍按**实际共同骨架**平均。$\kappa_j$ 必须包含真实标记积分、依赖符号的 prefactor、异常背景等完整误差；一个小的无标记 RG 余项不会自动提供它。

### 外层平均不能用错

对实际 Perron 归一化的偶核 $Q$，令 $H_m=\operatorname{Tr}Q^m$，相应热边际为

$$
\pi_{\rm therm,m}(dA)=\frac{Q^m(A,A)}{H_m}\pi(dA).
$$

这里的对角核以 $\pi$ 为参考测度。EB3 需要的联合律是

$$
\varpi_m(dA,dB)=\pi_{\rm therm,m}(dA)\,Q(A,dB).
$$

它既不是平稳 pair $\pi(dA)Q(A,dB)$，也不是反射 HS pair
$Q(A,B)^2\pi(dA)\pi(dB)/H_2$。后者有相同的二次热边际，但条件转移通常不同。

新的明确门槛是分别支付

$$
H_m\le H_*,
\qquad
\mathcal K_m=
\mathbb E_{\varpi_m}
\mathbb E_{\eta\mid A,B}^{\rm actual}
\min_j\left[
\log\cosh(\widehat F_j/2)+\kappa_j/2
\right]\le K_*,
$$

并使常数在所需固定物理几何及细化中一致。两项实际 Wilson 输入都仍未证明。

这些式子按固定静态背景使用。合并背景时，必须逐背景一致控制，或构造一个真正共同的算子及其自身 Perron/thermal 律；不能裸先验混合分别归一化的核。若残差界只在认证域成立，域外还须支付实际熵贡献。

### 审查修复与反控

若所选参考不具有规范/中心等变性，其端点熵 $D_A$ 不自动不变。物理空间上的坏区域乘子因此需要补充条件。取轨道平均

$$
\overline D_A=\int_G D_{gA}\,dg
$$

即可得到不变坏集，且保持原热平均。实际 killing 不变，Jensen 给出
$k(A)\ge\tfrac12e^{-2\overline D_A}$。这修复了物理子空间上的使用条件。

另一个有限控制族有平稳稀有质量 $\pi(B)=\epsilon$，
$Q=(1-\epsilon)I+\epsilon\Pi$，奇块仅保留
$S_{BB}=(1-\epsilon)Q_{BB}$。其平稳平均熵趋零，但 $\|S\|\to1$。
固定 $m$ 下，热质量 $\pi_{\rm therm,m}(B)\to1/2$，对应熵平均对数发散。
因此正确热律确实能看见普通平均漏掉的慢模。这是有限反控，不声称是 Wilson 构型族。

详见 [联立证明](CONCURRENT-INTEGRATION.md)、
[层表示审查](CONCURRENT-ETD08-LAYER-REVIEW.md) 和
[熵/软损失审查](CONCURRENT-ETD08-ENTROPY-REVIEW.md)。

## 三、并行入口：共同律必须控制长期幸存者

BC1 排除了“平均有损失便有一致谱压缩”。设真实偶核
$T_+\phi=\lambda_+\phi$，定义

$$
P(x,y)=\frac{T_+(x,y)\phi(y)}{\lambda_+\phi(x)},\qquad
\pi=\phi^2,\qquad
K(x,y)=P(x,y)\frac{|T_-(x,y)|}{T_+(x,y)}.
$$

$K$ 是保留实际权重的次马尔可夫核。测试常数函数只给出

$$
1-\rho(K)\le\mathbb E_\pi[1-K1],
$$

方向是上界。严格正、正定、中心对称的四态族可以让平均损失至少为 $3/8$，同时奇偶主特征值比趋于 1。长期幸存路径会偏向难以退出的区域。

BC2 将路径比较改成接地能量：显式支付通向局部损失区域的阻抗与拥塞，而不预设偶扇区全局混合。八态控制族的偶谱隙 $2\epsilon\to0$，接地证书仍给出 $9/112$ 的正下界。

BC3 处理未知 Perron 函数。对可计算正函数 $h$，定义

$$
\lambda_h=\frac{\langle h,T_+h\rangle}{\langle h,h\rangle},
\qquad
\varepsilon_h=\sup_x
\left[\frac{(T_+h)(x)}{\lambda_hh(x)}-1\right].
$$

用同一真实 $T_+$ 与逐点绝对核 $|T_-|$ 定义接地型，若其二次型下界为 $d_h$，则

$$
\boxed{
\frac{\|T_-\|}{\lambda_+(T_+)}
\le\min\{1,1-d_h+\varepsilon_h\}.}
$$

近 Perron 的有限有理控制例给出约 $0.0139764$ 的正余量。
坏 $h$ 若漏掉 $\varepsilon_h$，会错误声称比值低于 $0.591$，而同一核的有理 Rayleigh 见证超过 $0.925$。正确公式拒签该证书。

因此可以平行争取 $d_h-\varepsilon_h>0$。连续构型空间需要真实边占用测度支配；有限图路径或未认证离散积分不能代替它。实际物理尺度余量、端点前因子与全部中心偶慢模仍待处理。详见 [BC1–BC3](BRIDGE-CAPACITY.md)。

## 四、RR：相对归一化只按触及源的部分计价

RR1 证明共同正因子不一定在积分比值中消掉；中心不变仍不够。对同一条件空间
$d\mu\propto e^R d\nu$，若 $p=\nu(G)$、$\operatorname{osc}R\le\kappa$，则最优下界为

$$
\mu(G)\ge\frac{p}{p+(1-p)e^\kappa}.
$$

RR2 给出隐藏快变量反例：微观余项不显含粗变量，快积分后仍产生 $(37/13)^n$ 的粗 odds。合法修复是在真实倾斜快条件律上支付

$$
|F(z)-F(z')|
\le\int_0^1 d^T(I-C_t)^{-1}u_t\,dt.
$$

列和收缩与局部边界支持若可证明，则只支付受影响区域，而不是全部快体积。

RR3 给出有根相对 polymer 界。若实际 activities 为
$z_\gamma e^{r_\gamma}$，$|r_\gamma|\le\epsilon s_\gamma$，
加强包络 $w_\gamma e^{\sigma s_\gamma}$ 在 $\sigma>\epsilon$ 下满足显示的 KP 条件，则

$$
\operatorname{osc}_x
[\log\Xi(ze^r)-\log\Xi(z)]
\le\frac{2\epsilon}{\sigma-\epsilon}
\sum_{\gamma\in A_B}w_\gamma e^{\sigma s_\gamma+a_\gamma}.
$$

$A_B$ 包含所有随目标粗坐标变化的 activities 和残差；不触及它的连通簇逐项消掉。整体自由能余项仍可为 $O(V)$，而这个局部条件价格不必是 $O(V)$。

快积分表示、KP 余量、伴随背景、determinant/prefactor 和异常背景 likelihood 都尚须在 Wilson 上支付。一般仍有
$\mathbb E[\prod_i b_i\mid X]\ne\prod_i\mathbb E[b_i\mid X]$；
LF1 已付的是特定细链接 joint 表示，绝非一般粗化规则。

详见 [RR1–RR3](RR-RELATIVE-COARSE-TRANSFER.md) 与 [审查](BC-REVIEW-OF-RR.md)。

## 五、WS：真实局部压制和相对绕行比较仍有距离

WS1 的正核反例阻止将无权 Haar 正交因子直接放入带实际 exterior 的二次型。WS2 在不共享基本面的单次源链接上，真正利用 Wilson 条件律得到

$$
q_\omega=
\frac{\langle f_\omega,Wf_\omega\rangle}{\langle1,W1\rangle}
\le R_4(6\beta)^{\lceil M_1(\omega)/19\rceil},
\qquad
R_4(h)=\frac{2h}{3+\sqrt{9+4h^2}}.
$$

这是同一 exterior 下的局部周长估计；U(1) 有类似机制，不能据此宣称非阿贝尔禁闭。

WS3 否证仅凭中心奇性处理重复源。$F(x)=(3x-x^3)/2$ 满足 $|F|\le1$，却在实际一链倾斜律中有 $\mathbb E_hF>\mathbb E_hx$。正确表示滤波是

$$
\mathbb E_{h,V}D^j(U)=
\frac{I_{2j+1}(h)}{I_1(h)}D^j(V),
$$

并须保留全部相干系数预算。同时缝合后的真实权重是

$$
\mathbb P_{\rm sewn}(\xi,\omega)
\propto\pi_\xi Z_\xi c_{\xi,\omega}q_{\xi,\omega},
\qquad b=A_-/A_+.
$$

很多单个 $q_\omega$ 都小，仍可因多重度和共同分母使 $b\to1$。
同一 exterior 下的相对奇偶输运预算仍为 OPEN。

详见 [WS1](WS1-SEWN-HAAR-OBSTRUCTION.md)、
[WS2](WS2-ACTUAL-WILSON-MULTIHIT.md)、
[WS3](WS3-COHERENT-BUDGET-AND-NORMALIZATION.md)。

## 六、交付、核验与下一步

主攻门槛已与 6.2 对齐为 P1-MARKED-ENTROPY-LEDGER：
在精确 LF1 实际骨架上证明便宜层熵预算，用 RR 支付同条件符号残差，
并保持真正的 thermal-row 外层。BC 的 $d_h-\varepsilon_h$ 路径并行；
若绝对核丢掉过多抵消，再攻 WS3 的同 exterior 有符号比较。

本轮四个数学核验脚本及一个并发整合核验脚本实际运行通过。
接受依据是整数、Fraction、显式有理尾项与精确代数；RR 有 118,256 项有限断言。
新增 law 脚本里的对数浮点数仅作诊断，不作接受条件。
这些次数不代表定理数量，也不代表连续极限证书。

6.2 后到的代码与作者记录已经保留；本轮未声称重跑了其完整程序。
内部独立审查不冒称 Fable 外部回件、人工审稿或 Lean 核验。
公开三厂能力卡属于有记录的复用，新数学检索另列；没有私有模型调用。

[回放记录](REPLAY.json)、
[完整审查记录](INTEGRATION-REVIEW.md)、
[公开来源指路](PUBLIC-SOURCE-GUIDE.md) 和
[十轮账本](EVENT-LEDGER.json) 给出可复核证据。
实际非阿贝尔一致常数、全源覆盖、体积极限与连续匹配仍须继续证明。
