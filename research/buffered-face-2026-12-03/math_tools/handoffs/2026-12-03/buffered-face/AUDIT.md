# 两条边、双端反热和紧段插值的交叉检查

本轮读取固定 [91102da5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91102da50b74060d5e30e3ce87d996a32f7b4658/research/casimir-plane-2026-12-03/math_tools/handoffs/2026-12-03/casimir-plane/README.md) 和 [48a1dc2d](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/48a1dc2d41f83fe503d495a580c5d380107ce7f8/research/face-tower-2026-12-03/math_tools/handoffs/2026-12-03/face-tower/README.md)。两个 ZIP 各 229、21 项，共 237 个不同路径，重复路径同内容。以下针对这两个版本。未发现会推翻这三步的错误。

## 1　两条指定原边

在 [UNIFORM](../casimir-plane/UNIFORM.md) 及[联合稿](../face-tower/README.md)，起点正 y 边和正 z 边取同框左导数。共同左乘共轭整个环，故 \(D_{u,k}f=-D_{v,k}f\) 对该面类函数成立。对这条恒等式再作 \(D_{u,k}\)，求和即 \(A f=\Delta_u f\)，\(A=-\sum D_{u,k}D_{v,k}\)。不能把共同左乘当成单边各自不变。Haar 下每阶导数反自伴，跨边对易，Casimir 与 A 对易，因此密度两侧的分部积分符号正确。两边只同属这一张基本面，缺任一边的测试严格无响应。

\(\Delta_u\chi_l=-\lambda_l\chi_l,\ \lambda_l=l(l+2)\)。对 \(Y^j\) 的最高项，\((-\beta)^j/2^j\) 与 \(\beta^{-j}(-1)^j\) 的符号相消。直接化简有
\[
 (j+1)\prod_{l<j}(\lambda_j-\lambda_l)
 =(j+1)j!\frac{(2j+1)!}{(j+1)!}=(2j+1)! .
\]
因此极限对角为 \(2^{-j}(2j+1)!\)。\(G_j\) 在 Y 的首项乘 \(2^j\)，仅在固定阶的局部响应阵内处理余项。对整个平面逐项相加会额外付体积。有限 \(\beta\in[2,B_*]\) 时改用 \(e^{-S_i}\chi_{2j}\) 或 \(e^{-S_i}\chi_j\) 消去联合密度，**仍保留**外场条件配分 \(1/Z_i\)。按一条边至多读 6 个其他三边组，两个指定边至多读 38 条边，行和分别至多 38D 个块内条目。该费用随 D 变化。

## 2　双端反热的参数与余弧

核公式见 [SECOND](../casimir-plane/SECOND.md) 和 [seed17-proof](../corner-team/seed17-proof.md)。对两列高斯提升完成平方后，\(g/\sqrt\beta=X+Y+\xi\)，\(\xi\sim N(0,I/\beta)\)。反热只作用于 Q 的第一个平直坐标，乘在 X 端的列减 X，得到 \(Q(Y+\xi,X)\)。另一列给 \(Q(X+\xi,Y)\)。对指数生成函数，消除两项自收缩后留下 \(\exp(t\cdot u/\beta)\)，故第 k 项是交换两端后的两份**第一变量**导数内积，系数 \(1/(k!\beta^k)\)。若取标量例 \(Q(X,Y)=XY^2\)，在 \(X=1,Y=2\) 正确的一阶交叉为 4，改成两份第二变量会得到 16。[程序](coverage.py)独立展开高斯矩，检查 900 个单项式配对，多元张量积逐坐标相乘即可。

物理限制要在整个核上压缩。对 \(A^*A=T,A^*R=E_eT\)，极分解 \(A=UT^{1/2}\) 直接给值域及 \(T^{-1/2}E_eT=U^*R\)。余弧两端的幂 \((L-1)/2\) 在平方迹内合并为 \(L-1\) 后才用正路径和交换两端的 Cauchy。交叉本身不须逐点非负。共轭 K 的表示指标只移固定有限步，固定盒固定耦合的多项式增长保证光滑域操作。二次交换子的每行邻域至多 \(1+12+12\cdot11=145\)，这一步将对角控制送到整平面。没有从分数幂的算子正性推出逐点正性。

## 3　紧段的精确插值系数

[POWERS 第三节](../face-tower/POWERS.md) 中的分母可以精确相加。令节点 \(x_j=(j+1)^2-1,\ 0\le j\le N\)，Lagrange 基为 \(L_j\)。直接分解平方差得
\[
 d_j=\prod_{m\ne j}|x_j-x_m|
     =\frac{(N-j)!(N+j+2)!}{2(j+1)^2},
 \qquad \sum_{j=0}^N d_j^{-1}=\frac{4^N}{(2N+1)!}.
\]
第二式由 \(2N+2\) 阶二项分布相对中心的二阶矩按正负配对得到。对 \(l>N\) 有
\[
 \sum_{j=0}^N|L_j(x_l)|
 \le\frac{4^N(l+1)^{2N}}{(2N+1)!}
 \le\frac{\sinh(2(l+1))}{2(l+1)} .
\]
这一界已经对所有基求和。节点上 \(d_l^{\rm elec}\) 只有固定多项式增长，故可与 \(e^{5B_*}(5B_*)^l/l!\) 的一致尾相乘。先选 N 使残项小，再选谱变量截断，正块 Cauchy 保留混合项。不能直接令 \(B_*\) 也发散。[有理重算](coverage.py)核对 N 从 0 到 50 的全部分母和 204 组表外节点。

## 4　来源筛选与适用范围

12 月 3 日用 `python3 -B math_tools/tool.py feeds` 读取 11 组来源，结果文件摘要 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。动态扫描不进入冷复算。核对 [OpenAI 数学手稿](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) 的公开提交索引，未从索引引入任何物理常数。以下文献只按公开内容取用。

* [Hackett–Wagman 的块 Lanczos](https://arxiv.org/abs/2412.04444) 提供多算子配对及原残差比较的背景。本轮投影、热费与区间证书另推。
* [NIST 的 Bessel 级数](https://dlmf.nist.gov/10.25)和[积分表示](https://dlmf.nist.gov/10.32)校对 \(b_0\) 及 \(I_{l+1}/I_1\) 的阶数。四边条件截断、热端分母及预算由本稿直接证明。
* [二维独立面与角点重权](https://arxiv.org/abs/2610.09147) 提醒保留闭合约束。这里只在给定全部外场且暂去中心面后才有四条臂的条件独立。
* [紧方向通量的弱耦合预印本](https://arxiv.org/abs/2612.00849)以固定格数的两个紧方向和磁通量去掉零模。[各向异性预印本](https://arxiv.org/abs/2611.39042)分开控制面耦合。两者都未作为本轮普通各向同性真空的下界。[问题表述讨论](https://arxiv.org/abs/2612.00046)用来检查量词。

原稿的双轴 Stieltjes 结构及首段证明保留。对物理缓冲后整体晚移的同源组合，它们仍缺统一下端。[原无隙高斯例](../casimir-plane/LIMIT.md)和本轮三个正谱原子的例子分别检验这两处风险。
