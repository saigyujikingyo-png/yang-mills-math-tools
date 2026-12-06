# AIRY-WILSON：四维拓扑方法迁移与第一轮攻关（2026-12-06）

状态：研究草稿；本文件中的有限维/有限格恒等式附数学推导，未做 Lean 内核审计，未证明统一红外估计。主分支和既有 verified catalog 不变。不假定 OpenAI Family 381 的全部证明已经独立核验；下面的 A/B/C 命题不依赖异光滑 S^4 的存在性。

## 0. 原目标与接口

同一各向同性四维 SU(2) Wilson 裸轨迹、同一规范不变/必要时中性扇区、固定物理厚度先细化再扩盒。参照 [block-purity](block-purity.md)、[short-circle](short-circle.md)、[sampling](sampling.md)、[spin-cutoff](spin-cutoff.md)、[bridge](bridge.md)、[thermal-limit](thermal-limit.md) 和 [limit-counterexample](limit-counterexample.md)。

当前缺口：真实物理时间核的统一收缩或短圆纯度缺陷的正物理速率；有限格条件恒等式不能替代这一缺口。

## 1. 四张迁移能力卡

### AIRY-PURITY
- 源：[D-purity.tex](https://github.com/openai/math/blob/main/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-purity.tex)。特殊实旋量表示上，8|mu|^2 = 4 tr(rho_D^2)-1+(3d_0+d_1+d_2+d_3)/4，单位旋量的下界为 max(4/r-1,0)/8。
- 可迁移机制：用部分迹、互补谱、正平方分解与饱和条件替换无约束的逐模估计。
- 接口：A1/A2 精确复制交换、C1 奇宽度分解。
- 反检验：矩映射的 r>=4 时该强制性消失；一般有限秩不能使热纯度接近一。不得将辅助旋量纯度等同于 Wilson 热纯度。

### AIRY-RIGIDITY
- 源：[E-shell.tex](https://github.com/openai/math/blob/main/preprints/The-exact-Yamabe-invariant-of-an-exotic-four-sphere-December-4-2026/build/E-shell.tex)。特定规范轨道的矩映射饱和缺陷控制轨道距离平方。
- 可迁移机制：识别平坦方向、分离规范冗余，控制剩余 Hessian；先找可直接证明的局部响应下界。
- 接口：B1 对真实 Wilson 单链接积分给出定量协方差与对数配分 Hessian 下界。
- 反检验：单点凸性不推出全局 Gibbs 凸性；-log Z 的符号相反；热浴 Monte Carlo 时间不是物理欧氏时间。

### SKEIN-SWEEP
- 源：[F-intro.tex](https://github.com/openai/math/blob/main/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-intro.tex)。派生拼接、宽度过滤、商中可逆与局部幂零消元。
- 可迁移机制：先找精确可消去的边界子空间，再控制未消去的宽度尾部。
- 接口：C1 在两副本边界交换的 (Z/2)^B 表示中按字符宽度精确过滤；偶层不贡献全交换缺陷。
- 反检验：Skein 宽度不是物理能量；C1 宽度也不是能量。逐块独立取绝对值会破坏偶层抵消，且固定低宽度检验不能认证未知奇尾。

### MONOPOLE-GLUE
- 源：[D-intro.tex](https://github.com/openai/math/blob/main/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-intro.tex)。泡树、稳定子、紧化及分层拼接。
- 可迁移机制：同一物理尺度上保留真实条件律、分层异常事件、误差和匹配。
- 接口：A2/A3 的对称复制律、真实 slab 条件协方差；配合 [thermal-limit](thermal-limit.md) 原相传递。
- 反检验：经典单极子紧化不等于量子 Wilson Gibbs 测度紧性；不能漏掉低概率但高权重的构型，不能把有限体积隙直接传给指定相。

## 2. A1：纯度 = 交换亲和度（精确）

设 X 为有限空间切片配置空间（乘积 Haar），T 为同一正自伴物理 Wilson 转移，K=T^n 有严格正、对称 Hilbert-Schmidt 核；若选扇区，须另核实核的逐点非负性及原物理扇区匹配。记 Z=Tr K^2，r(x,y)=K(x,y)^2/Z。令 P=r(x,y)r(x',y')，Q=r(x,y')r(x',y)。

u=Tr K^4/Z^2 = integral sqrt(PQ)，因为四重核乘积正是循环迹。故 1-u=H^2(P,Q)= (1/2) integral (sqrt P-sqrt Q)^2。H^2=1-affinity。等式对同一实际 K，不作核替换；与秩一偏差的二阶子式精确对应。

若 T 为有限格正转移并有简单真空，则 u>=1-d>1/2 蕴含真空 Gibbs 权重 p0>=u，激发相对权重总和 <=d/(1-d)。有限格物理隙 >= log((1-d)/d)/(2na)，a 为时间格距。短圆长 2na~C ell log L 且 d<=L^(-s+o(1)) 时，已有 short-circle/thermal-limit 接口在其余假设下给质量阈值 s/(C ell)。

## 3. A2：交叉自由能与尾部

D=log[K(x,y)K(x',y')/(K(x,y')K(x',y))]，M=(P+Q)/2。则 sqrt(PQ)/M=sech(D)，故
1-u=E_M[1-sech D] <= (1/2)E_M[D^2]。
证明 1-sech D <= log cosh D <= D^2/2；后者由 tanh t<=t（t>=0）积分。还可用 min(1,D^2/2) 上界，对任意 b>0 有
(1-sech b) M(|D|>=b) <= 1-u <= b^2/2+M(|D|>b)。
D 精确消去任何加在 log K 上的单侧函数 f(x)+g(y)（M 仍须取真实核的测度，不得据此替换）。这使纯度与真正的跨边界记忆直接关联。

## 4. A3：真实跨边界协方差（精确归约）

在有限 Wilson slab 内，K(x,y)= integral exp[-S(x,y,z)] dz（边界半权重，内部包括所需时间链接和规范投影积分）。取 n>=2，边界不同时出现在单个 plaquette 中。对任意分段光滑边界路径 x_s: x->x'，y_t: y->y'，0<=s,t<=1，固定内部 z。
F(s,t)=log K(x_s,y_t)。光滑紧致有限格上可微分积分，得到
d_s d_t F = Cov_{s,t}(d_s S,d_t S) - E_{s,t}[d_s d_t S]。
后项为零（无直接双端面 plaquette）。所以 D=integral_0^1 integral_0^1 Cov_{s,t}(d_s S,d_t S) ds dt。
Jensen 给
1-u <= 1/2 E_M integral_0^1 integral_0^1 |Cov_{s,t}(d_s S,d_t S)|^2 ds dt。
这里 Cov 是完整真实条件 slab 律，并非独立链或热浴算法时间。路径可取可测分段最短 SU(2) 测地线；反足点任意可测选择，分段积分成立。沿插值路径的端点条件律不是 M 的独立边界样本。
待证：短圆 2na~C ell log L 上右边 <=L^(-s+o(1))，s>0，按原提取次序。这一归约未提供该界；路径跨大体积、裸 beta、求和及异常端点都可能使常数恶化。

## 5. B1：真实 SU(2) 单链接的多项式局部刚性

四维周期格各周期至少四，Wilson 作用 S=beta sum_p(1-ReTr U_p/2)，beta>=0。固定除一个链接外所有变量，六个 staple 的和以四元数表示。链接 u in S^3 的条件密度为 exp(h dot u)/Z(h)，|h|=k<=6 beta。令 W(h)=log integral exp(h dot u) du，则 Hessian W=Cov_h(u)。

命题：Cov_h(u) >= I_4/[4725(1+k)^2]（Loewner 序）。对垂直于 h 的单位方向还有 Var>=1/[90(1+k)]。

证明：沿 h 取 t=u_0（k=0 任取轴），y=1-t in [0,2]。y 密度正比 exp(-k y) sqrt(y(2-y))。delta=1/(1+k)<=1。由于 e^y sqrt(2-y)<=4（最大值 e^(3/2)/sqrt(2)<4），Gamma(3/2)<1，归一积分 Z_y<=4 delta^(3/2)。当 0<=y<=delta，exp(-k y)>=1/3 且 sqrt(2-y)>=1，故 p(y)>=sqrt(y)/(12 delta^(3/2))。
对独立 y,y'，Var(t)=1/2 E(y-y')^2，限制两变量均在 [0,delta]，得
Var(t)>=delta^2/144 * [(2/3)(2/7)-(2/5)^2] = delta^2/4725。
旋转对称使横向条件均值为零，横向方差 E[y(2-y)]/3>=delta/90；纵横协方差为零。取较小下界即证。常数算术可由 Fraction 检查。

任一包含该链接一次的 plaquette 的半迹 f=ReTr(U V)/2 是单位四元数方向的线性函数，故 Var(f|其余链接)>=1/[4725(1+6 beta)^2]。两个独立条件重抽的平方差均值 >=2/[4725(1+6 beta)^2]。此为真实原格的局部结果，一致于体积和全部外场，无需测量。
进一步，若 h,h+b 均在半径 6 beta 球内，W(h+b)-W(h)-grad W(h) dot b >= |b|^2/[9450(1+6 beta)^2]。
注意这是 log Z 对 staple 源的凸性，不是负 log Z 对剩余链接的凸性；不控制长距离跨边界协方差，不给归一化重整场的相对损失率，不给物理时间谱隙。

数值复核：在 k>0 时 A=I_2(k)/I_1(k)，纵向方差=1-A^2-3A/k，横向=A/k；k=0 为 1/4。使用 scaled Bessel 计算仅作检查，不是区间证书。

## 6. C1：复制交换的字符宽度精确消元

切片 x 分成 B 个不重叠链接块。在四副本变量的 Haar L2 中令 A=sqrt P，||A||=1。U_i 交换 x_i,x'_i，彼此交换且是自伴对合。U_all=prod_i U_i，因完整副本交换对 A 不变，有 <A,U_all A>=u。
定义 E_S=prod_{i in S}(I-U_i)/2 prod_{i notin S}(I+U_i)/2，w_S=||E_S A||^2，正交分解 sum w_S=1。
故 1-u=2 sum_{|S| odd} w_S。所有偶宽度完全消去。局部 swap 缺陷 1-<A,U_i A>=2 sum_{S contains i} w_S；盲目相加会计入偶宽度。

反例：X 为两个比特，k(00)=k(11)=2，k(01)=k(10)=1，K(x,y)=k(x)k(y)。u=1，但两个单块 swap 缺陷各为 9/50（有理数穷举）。说明仅控制或测量局部 swap loss 不识别全局跨边界记忆。

定义 F(z)=<A,prod_i[(I+U_i)/2+z(I-U_i)/2]A>=sum_S z^|S| w_S，-1<=z<=1。它是独立随机交换各块（概率 (1-z)/2）的平均亲和度。对 0<z<1，若 odd 且 |S|>W 的总权重<=eta，则
1-u <= z^(-W)[F(z)-F(-z)] + 2 eta。
仅需奇尾，不需控制所有高宽度模式。可固定 W 做低宽度测试，但 eta 必须另证；一般不能从 F(z) 的有限个低分辨率值推出 eta 足够小。W=B 可取 eta=0，选 z=1-1/B (B>=2) 得有限格有界放大因子，但无自动物理收缩。
对分块投影后的物理核在全 Haar 变量层计算，单块交换不是物理规范对称操作；全交换恒等式仍成立，不得把 E_S 当成物理 Hilbert 空间的能量投影。

## 7. 结果与下一攻击点

A1-A3、B1、C1 为本轮可检验数学推导；未声称是文献中全新定理。A3 将目标具体化为真实固定物理 slab 的双边界响应平方，C1 将复制交换误差具体化为奇字符宽度尾，B1 给局部响应的多项式下端。三个结果并不能直接拼成质量间隙。

下一步须尝试在同一原 Wilson 核上取得 A3 的平均上界，或 C1 的低宽度奇信号与奇尾的同时上界；利用已有 sampling 卡测量条件端点响应，保持相同物理尺度、边界条件、共同历史权与误差置信事件。B1 可校准条件分母/局部非退化，但禁止把它当作跨 slab 的收缩上界。以有质量自由场、秩一相关切片及高维近退化序列作反检验。所有实测仍未完成。
