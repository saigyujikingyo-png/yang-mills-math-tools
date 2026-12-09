# ETD43-JS｜联合尺度误差、闭合非阿贝尔响应与真实动能桥

2026-12-09。完整轮次名 **ETD43-JOINT-SCALING**，简称 **ETD43-JS**，
区别于并行的 ETD43-PHASE-RESPONSE 和 ETD43 条件方差研究。
继续主攻 **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**。

本轮的实质推进有两个方向：一是在全部原始面元保留的闭合立方体中，
计算出真实磁作用对非阿贝尔取向的有符号响应；二是把若干局部近似放到
增长体积和完整传播时间上检验，并给出能够支付部分联合误差的修复。
这些结果帮助确定什么信息必须保留、什么误差必须付费。完整四维 Wilson
物理非真空收缩、空间延伸和连续极限质量间隙仍然 **OPEN**。

所有新解析结论为 **PROVED-DRAFT**。同团队分工复核、有限代数检验、
浮点连续积分和继承的条件性全窗定理分别记录；没有将其合称为外部独立
审计、Lean 验证或完整四维谱证书。[完整包](etd43-joint-scaling-20261209/README.md)
保存详细证明、原始文献读取范围、代码、原始输出、冻结重放和待证输入。

## 1. 已接上另一边，先消除重复

本轮从共享分支 `09b434494a4fb1aa8c26fca410f9e54113dd3ead` 进入。
首先接入 ETD42-TBC 的真实共享双面元谱证书、完整相干带比较和增长平面
准备深度结果；不重复计入有限图冷谱、Jackson 一步比较、荷原子界或已有
相位反例。[ETD42 证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b02dfc7ac8a0ae99b9ff5d5ce20f56005fc92bda/research/convergence-airy-gccr-20261206/ETD42-THERMAL-BOUNDARY-COHERENCE.md)

工作中又收到以下并行成果：

| 并行成果 | 本轮接入的作用 | 本轮不重新计数的内容 |
|---|---|---|
| [ETD43 相位响应，80eb4712](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/80eb471246021fc86e2d274e01e9be60a3b6bed2/research/convergence-airy-gccr-20261206/etd43-phase-response-20261209/README.md) | 实际荷 Casimir 相位是非真空谱比的下方见证，需另付完整补空间 | 单面元冷谱和 Gaussian 相位积分 |
| [ETD43 条件方差，66aee058](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/66aee05806622036bd6eec2b56ee8e5b82d9145d/research/convergence-airy-gccr-20261206/ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md) | 真实配置表示的有限块条件方差、源加权时间尾及连接叉积响应；共同隐变量仍能保留集体记忆 | 标准增广条件方差恒等式、局部独立不等于整体独立 |
| [ETD44 交换谷隧穿，cc5605c3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cc5605c3a7a51490b64a918e92a32c310f7c1130/research/convergence-airy-gccr-20261206/etd44-commuting-valley-tunnel-20261209/README.md) | 在其单格点三维空间环面及继承定位条件下，以真实 Haar 管支付电扇区分裂的指数阶；明确微观乘积管的体积费用 | 固定小图隧穿不能替代增长空间环面的物理动力学 |
| [ETD43-PBSD，8cc63fe8](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md) | 同一真实分数动能正桥；全场好框架与慢单态并存；固定阶真空准备的联合体积费用；共享磁链接绕行谱窗 | 本轮 CC3 / KB1 与其 PK43-1 完全重叠，撤回新增计数，保留推导和复核 |

已完整读取这些主文，保留其独立计数与证明状态；没有重跑它们的检查
程序，也没有替其继承输入作外部认证。共享分支先推进到 `66aee058`，再到
`e008ecb38153443593d16f9566e94eccdf619335`（PBSD 导航），本地研究分支
均已快进保留。其余不可变 companion 由链接交接，具体
合流范围见 [CONCURRENT-INTEGRATION.md](etd43-joint-scaling-20261209/CONCURRENT-INTEGRATION.md)。

## 2. CC1：闭合六面元中，真实磁核确实看见非阿贝尔取向

取完整的十二链接、八顶点、六面元立方体磁 Wilson 模型。七边生成树
规范约化后，通过保持 Haar 测度的变量替换，五个自由群变量的密度为

\[
 Z_6^{-1}p_\beta(A)p_\beta(B)p_\beta(C)p_\beta(D)p_\beta(E)
 p_\beta(ABCDE),\qquad
 p_\beta(U)=\frac{e^{\beta\operatorname{Re}U}}{F_0(\beta)}.
\]

精确积分 \(D,E\)，得到

\[
 d\mu_\beta(A,B,C)
 =\frac{p_\beta(A)p_\beta(B)p_\beta(C)h_\beta(ABC)}{Z_6}\,dA\,dB\,dC,
 \quad h_\beta=p_\beta^{*3},
 \quad Z_6=\sum_{n\ge0}(n+1)^2c_n(\beta)^6.
\]

这一步保留了该图全部原始面元的相互作用。它不是嵌在完整四维格点中、
已经任意积分外部作用后的立方体边缘律。

写 \(A=(a,u), B=(b,v), C=(c,w)\)，令

\[
 t=abc-c\,u\cdot v-b\,u\cdot w-a\,v\cdot w,
 \qquad \chi=\det(u,v,w).
\]

则 \(\operatorname{Re}(ABC)=t-\chi\)，反转顺序得到 \(t+\chi\)。
三条迹和全部两两 Gram 数据确定 \(|\chi|\)，却不能确定其符号；
真正的共同规范共轭是 \(SO(3)\) 旋转，不能删除这项取向信息。
在实际的两取向偶测度下，精确奇响应为

\[
 \xi=\frac{h_\beta(t-\chi)-h_\beta(t+\chi)}
 {h_\beta(t-\chi)+h_\beta(t+\chi)},
 \qquad d\mu_\beta=(1+\xi)d\mu_{\rm ev}.
\]

完整 Haar 分部积分和表示生成元收缩给出

\[
 \boxed{
 \mathbb E_{\mu_\beta}\chi
 =-\frac{2}{\beta^3}
 \frac{\sum_{n\ge0}(n+1)^2n(n+2)c_n^6}
 {\sum_{n\ge0}(n+1)^2c_n^6}<0.}
\]

这是真实原始磁作用中的有符号量，不是先假设的手性源或人工独立分布。
完整冷极限计算进一步给出

\[
 \boxed{\beta\,\mathbb E_{\mu_{\rm ev}}\xi^2\longrightarrow\frac13,}
 \qquad
 \boxed{\beta^2\,\mathbb E_{\mu_\beta}\chi\longrightarrow-1.}
\]

这里出现的三维 Lie 代数取向在 Abelian \(U(1)\) 对照中不存在。
但这种局部非阿贝尔信号仍未提供长距离物理收缩。
原始几何、表示积分、统一尾部和全部常数推导见
[CC1 完整证明](etd43-joint-scaling-20261209/closed_cell/REPORT.md)。

## 3. CC2：平均响应不能代替完整源控制

同一个实际核，在正规 Gram 纤维 \(A=i,B=j,C=k\) 上，两种取向给出
中心值 \(-1,+1\)。两个严格为正的一维 Haar 积分导出

\[
 \frac{h_\beta(-1)}{h_\beta(1)}
 \sim9\beta e^{-3\beta/2},
 \qquad
 1-\xi^2\sim36\beta e^{-3\beta/2}.
\]

因此，即使典型取向的条件方差趋于一，也存在稀有、几乎完全锁定的正规
边界条件。用两个相邻正规 Gram 小邻域上的平滑权重，可以构造中心化、
规范不变的归一化源，其条件方差接近这个小值。

这个结论准确限制了可用推理：\(\mathbb E\xi^2\) 的平均估计不能控制
任意归一化源的响应。上述稀有源尚未被证明属于完整实际低能窗；要继续
主攻，必须控制真实低能源对这些边界条件的权重，不能直接删除它们。
[CC2 证明及范围](etd43-joint-scaling-20261209/closed_cell/REPORT.md)

## 4. 并行合流的动能正桥：继续保留 \(A/G\) 的真实源律

原始算子仍为

\[
 A=MKM,\qquad G=K^{1/2}M^2K^{1/2}.
\]

二者正谱相同，但面元乘法不与 \(K^{1/2}\) 对易。配置表示已有的完整
源估计不能仅凭同谱转到动能表示；算子半正定也不保证其坐标核非负。
本轮实际读取 [Hartman 1976 原始定理及证明](https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf)，
用其无穷可分性补上谱平方根的正性假设。

对任意 \(\alpha>0\)，构造一个正的时钟概率律

\[
 \int e^{-st}\,\nu_{\beta,\alpha}(dt)
 =\left[\frac{I_{\sqrt{1+s}}(\beta)}{I_1(\beta)}\right]^\alpha,
 \qquad
 q_{\beta,\alpha}(g)=\int H_t(g)\,\nu_{\beta,\alpha}(dt).
\]

这里 \(H_t\) 的表示系数为 \(e^{-tn(n+2)}\)，所以
\(q_{\beta,\alpha}\) 的精确系数是 \(c_n^\alpha\)。特别地，
\(Q=K^{1/2}\) 真正具有严格正、光滑的连续积分核。这不是将原 Wilson
耦合减半，也不是把动能换成一个固定热核。

取实际单位 Perron 向量 \(\Omega_A,\Omega_G\)，有
\(\Omega_A=MQ\Omega_G/\sqrt\lambda\)。于是

\[
 d\Pi(U,Z,V)=\lambda^{-1}\Omega_G(U)Q(U,Z)M(Z)^2
 Q(Z,V)\Omega_G(V)\,dU\,dZ\,dV
\]

是一个精确正概率律：端点边缘为 \(\Omega_G^2\)，中间边缘恰为
\(\Omega_A^2\)；给定 \(Z\)，端点条件独立，其律为
\(\nu_Z(dU)=Q(U,Z)\Omega_G(U)dU/(Q\Omega_G)(Z)\)。对任意完整
物理复数源 \(f\)，严格成立

\[
 \boxed{
 \|f\|_{\Omega_G^2}^2
 -\frac{\langle\Omega_G f,G\Omega_G f\rangle}{\lambda}
 =\int\operatorname{Var}_{\nu_Z}(f)\,\Omega_A(Z)^2dZ.}
\]

两个方向的条件期望也准确对应 \(A\)、\(G\) 的完整低谱窗，奇异值
落在 \([\sqrt\theta,1]\)。全部内部重数、相位及电扇区均保留，分母为
原始共同 Perron 根。

**这一构造与晚到的 PBSD-PK43-1 完全重叠，本轮新增计数已撤为零。**
两路推导与检查保留，用于交叉核对；其经典输入使用 Hartman 正文及正式
勘误。标准条件方差代数、谱窗口推论及 ETD17 的整次热混合也不重复计数。
其条件律仍含未知的 \(\Omega_G\) 倾斜，
所以没有免费得到高阶曲率矩或一致的非真空方差下界。
[CC3 / KB1 完整证明](etd43-joint-scaling-20261209/closed_cell/POSITIVE-KINETIC-BRIDGE.md)
和 [未闭合的高阶矩转移](etd43-joint-scaling-20261209/closed_cell/A-TO-G-MOMENT-ATTEMPT.md)
明确记录这条边界。

## 5. KT1–KT2：绝对动能误差一致，磁 Perron 相对误差仍可能失效

令 \(c_n=I_{n+1}(\beta)/I_1(\beta)\)，真实动能为各链接卷积的乘积，
显式热比较子的表示系数为 \(e^{-n(n+2)/(2\beta)}\)。对所有有限图、
所有 \(t\ge1\)，完整表示空间上成立

\[
 \boxed{\|K_W^t-K_H^t\|\le\min(1,2/\beta).}
\]

证明以 Bessel 比值的 Riccati 屏障同时控制所有表示度，再按总谱能量
分区；没有逐链接、逐时间步相加。Gauss 与中心扇区约化继承同一上界。
[KT1](etd43-joint-scaling-20261209/root/KT1-COMPLETE-KINETIC-COMPARISON.md)

但是，在 \(M\) 个原始填充方格以原始桥链接成树的实际连通图中，
保留两侧完全相同的 Wilson 磁作用，精确树积分给出 Perron 根的有限
\(\beta\) 乘积恒等式。支付完整表示尾部的一阶比较随后得到

\[
 \boxed{
 \log\frac{\lambda_{W,M}}{\lambda_{H,M}}
 =\frac{M}{\beta}\left(\frac5{64}-\frac3{4\sqrt2}+o(1)\right).}
\]

括号中的常数约为 \(-0.4522051\)，余项与 \(M\) 无关。因此在
\(\beta\to\infty\)、\(M/\beta\to\infty\) 的联合极限，真实相对
Perron 比趋于零，特别包括 \(\beta\asymp\log M\)。该图完整的原始桥
和非类函数角扇区都参与 Perron 比较；没有以独立采样代替实际外部律。

即使加一个热时钟平移以抵消首阶真空归一化代价，单面元完整物理激发比
仍留下

\[
 \beta\log\frac{q_W}{q_{H,b_*}}\longrightarrow\frac5{24},
 \qquad b_*=\frac12-\frac{5\sqrt2}{96}.
\]

这给出必须保留非线性动能符号或支付进一步修正的具体理由。连通 cactus
并非目标空间三维环面；没有把此反例扩大成所有近似或所有空间递归的
不可能定理。[KT2](etd43-joint-scaling-20261209/root/KT2-MAGNETIC-PERRON-PRICE.md)

## 6. NG1–NG3：局部 Gaussian 累积误差与可支付的 Haar 修复

在原始四维格点取互不共面元的私有链接。冻结实际外部构型后，其条件律
确实独立，并且每条是 \(S^3\) 上强度 \(h_e\le6\beta\) 的 vMF 律。
外部构型保持实际共同分布。

在各自坐标中允许最优的中心化、各向同性、截断 Gaussian 精度，计算
归一化亲和度 \(\mathcal A=\int\sqrt{pq}\) 得到：

| 坐标 | 精确保留的密度结构 | 最优单星亲和度损失 |
|---|---|---|
| 测地坐标 \(y=\theta n\) | \(e^{h(\cos|y|-1)}(\sin|y|/|y|)^2\) | \(1-\mathcal A_g=5/(192h^2)+O(h^{-3})\) |
| 弦坐标 \(y=2\sin(\theta/2)n\) | \(e^{-h|y|^2/2}\sqrt{1-|y|^2/4}\) | \(1-\mathcal A_c=15/(4096h^4)+O(h^{-5})\) |

弦坐标把作用精确二次化，但剩余 Haar 雅可比仍产生非零误差。紧区间
控制与条件亲和度乘积给出 \(r\) 个私有链接的上界
\(\mathcal A_g\le e^{-c_gr/(1+6\beta)^2}\)、
\(\mathcal A_c\le e^{-c_cr/(1+6\beta)^4}\)。
当 \(r\) 与格点体积同阶、\(\beta=O(\log r)\)，两类近似都失去全局
亲和度。允许任意外部边缘分布并不能消除这个条件费用。

这一结论只排除文中明确的条件 Gaussian 家族，不排除相关、非线性或
带真实非 Gaussian 修正的试探态，也不意味着其物理谱一定错误。

**正的修复也已构造。** 用 Newman 显式有理函数，构造精确 Haar 雅可比
\(J\) 的上方包络 \(J_n\)，满足

\[
 0\le J\le J_n\le J+6e^{-\sqrt n}.
\]

保留原始未归一化作用，支付所有外部边缘的变化后，若一个实际传播薄层
选取 \(r\) 条无内部源的私有链接，则

\[
 K\le K_n\le(1+u_n)^rK,
 \quad u_n=\frac{32}{\pi}e^{-\sqrt n},
 \quad
 \frac{\|K_n-K\|}{\|K\|}\le(1+u_n)^r-1.
\]

取 \(n=O(\log^2(r/\varepsilon))\) 即可支付这部分相对误差。若
\(K=A^N\)，分母就是原始 \(\lambda_0(A)^N\)，不额外逐步累加 \(N\)。
端点可取任意有符号或复数物理源；私有内部链接上的任意源不在该结论
范围。核逐点非负也不等于算子半正定。其余外部积分和动力学并未消失。
[NG1–NG3 完整证明](etd43-joint-scaling-20261209/local_nongaussian/REPORT.md)

## 7. PB1–PB2：整段时间的相干带与正性价格

对 \(X_t=(G/\lambda_0)^t\)，\(t\ge1\)，有 \(0\le X_t\le G/\lambda_0\)。
继承真实动能矩界，可直接比较完整传播算子的外部荷带，而不把一步误差
乘以时间步数。这是 ETD42 方法的直接延伸，明确计零；它没有计算出
\(G^t\) 的实际非真空范数。

新增 PB1 表明，对任意正的、有限 Fourier 支撑的相位平均，带宽 \(W\)
上的真空误差具有 \(\beta/(W+C\sqrt\beta)^2\) 量级的下限。该结论使用
真实真空荷原子界，并非对所有可能带状试探算法的下限。

新增 PB2 允许有符号算子比较。对多个切口的联合平均 \(\Phi\)，取

\[
 B_r=I-(I-\Phi)^r,
 \qquad
 \|X_t-B_rX_t\|
 \le C_r\left(\beta\sum_xw_x^{-2}\right)^r.
\]

固定 \(r\) 时带宽保持不变，常数与体积及 \(t\) 无关；但常数随 \(r\)
增长，不能无代价令阶数增长。二阶比较已经可能破坏半正定性：一个精确
三荷主子式为 \(-2225/11664\)。因此它是支付了误差的 Hermitian 比较，
不能当成新的正 Wilson 测度或直接放进要求正性的证明步骤。
[PB 完整证明](etd43-joint-scaling-20261209/propagator_band/REPORT.md)

## 8. 下一主攻输入与诚实计数

最紧迫的任务仍是实际低能源的集体动力学。闭合立方体已经给出非阿贝尔
取向响应及其稀有锁定，新的动能正桥已经进入完整物理窗，并保留真正的
源和 Perron 边缘；并行条件方差结果又明确指出有限块刷新不能自动控制
共同隐变量。下一步应把这些结果合在**实际的源加权联合律**上，证明
固定正物理时间的完整条件方差或有符号损失，而不是将几个局部下界相乘。

具体待证内容是：动能表示完整窗的高阶局部曲率矩与源加权稀有行占有；
原始增长空间格点上的真实跨单元连接及重数/相位耦合；实际联合真空准备
的相对 Perron 储备和完整非真空余项。Maxwell 软模、强相关有质量
Gaussian、共同隐变量锁定与全部电扇区继续作为对照。

本轮完成 10 个来源回攻过程，严格去重保留 **9 个新增返回：KT1–KT2、
PB1–PB2、NG1–NG3、CC1–CC2**。CC3 与晚到 PK43-1 重合计零，PB0 直接
适配也计零。原定 20 项仍缺 **11 项**；不并入另一边的计数。详细复算数量与范围见
[EVENT-LEDGER.json](etd43-joint-scaling-20261209/EVENT-LEDGER.json)、
[CHECK-RECORD.md](etd43-joint-scaling-20261209/CHECK-RECORD.md)。
新的参数值、标准推论、来源刷新、数值检查、复核和发布均不补作研究
循环。没有外部独立模型审计、Lean 运行、完整四维 Gibbs 抽样或目标物理
谱区间认证。质量间隙本身仍开放。

