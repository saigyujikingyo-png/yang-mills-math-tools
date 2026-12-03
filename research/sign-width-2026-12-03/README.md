# 第二十轮工具卡　七边电核、相邻时间余项与空间增宽

2026 年 12 月 3 日。工具侧独立复核。对应[主控原稿](math_tools/handoffs/2026-12-03/sign-width/../spectral-interval/README.md)、[宽切口](math_tools/handoffs/2026-12-03/sign-width/../spectral-cut/README.md)和[七边似然](math_tools/handoffs/2026-12-03/sign-width/../corner-team/seed20-proof.md)。原输入固定为 [3cf8cd7f](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3cf8cd7f31b0533e1749379095e32e0ae9e595c8/research/spectral-cut-2026-12-03/math_tools/handoffs/2026-12-03/spectral-cut/README.md)，[原 74 项包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/3cf8cd7f31b0533e1749379095e32e0ae9e595c8/research/spectral-cut-2026-12-03/wilson-spectral-cut-2026-12-03.zip) SHA256 为 02c01d177d6386ce4ab4a7e236cb75bb40de8948d4c9dfa45a217950aabd8f2e。逐项摘要见[清单](math_tools/handoffs/2026-12-03/sign-width/inputs.json)。

## 本轮可供复核的推导

同起点 \(v=\operatorname{sgn}(p_{xz}-p_{yz})\)，\(c_j=(v,P^jv)\)，\(D_j=c_jc_{j+2}-c_{j+1}^2\)。固定 β，普通四维各向同性 SU(2) Wilson，空间周期柱取时间真空。无限格采用上游的[时间规整片转移与键反射](math_tools/handoffs/2026-12-03/sign-width/../corner-team/seed19-sources.md)。斜反射只给无限格振荡试词加强项。没有独立重证普通轴与斜反射的整套前提。以下均是研究推导，无新增 Wilson 链。

1. [原振荡试词](math_tools/handoffs/2026-12-03/sign-width/CUT.md)的相邻片似然、成本与正负号通过复核。选择 z 高度错开的私有边，保留同一个试词，两档共同的旧符号正交余项取回平方在所有合格有限空间柱大于 \(2\cdot10^{-32}\)，无限格大于 \(10^{-23}\)。这项只用在 \((v,Pv)\)。
2. [新七边电核论证](math_tools/handoffs/2026-12-03/sign-width/TRANSFER.md)用相邻阶第二类 Chebyshev 多项式的反对称组合。把跳跃放在未传播的真实边上，用键反射给 \(D_1\) 下端。在 \(\beta=2.299188,2.510363\) 依次严格大于 \(2^{-1701},2^{-1658}\)。一般 \(\beta\ge2\) 时大于 \(e^{-820\beta}\)。请优先查式 (3) 的随机外场权和逆作用次数、式 (5) 两侧竖边符号及一般 β 的常数。
3. [相邻晚阶](math_tools/handoffs/2026-12-03/sign-width/LATE.md)给全部 \(n\ge1\) 的分母和原符号在 \(r_n=(P-c_{2n+1}/c_{2n})P^nv\) 上的负响应。特别 \((v,r_1)=-D_1/c_2\)。若旧信息已经含 v，不再把这份响应计为新增。令 \(\Gamma_{ab}=D_{a+b}^2/(D_{2a}D_{2b})\)，它量化同一空间字典能否从 a 转给 b。对固定态和固定 \(b_0>0\)，在 \([N,2N)\) 中占比趋一的起点，整个 \(b_0\sqrt N\) 时间窗内两列空间与指定余项的投影变化趋零。稀疏例外可以发生。单用转角不能判断质量隙。
4. [两次局部反演](math_tools/handoffs/2026-12-03/sign-width/SPACE.md)在上述两档无限格，把 \((Pv,P^2v)\) 的 1% 最坏相对范数误差的充分宽度改为 \(W=2^{20000001}\)。这仍然是极大的理论上端。对晚阶 \(n,n+1\)，只逼近 \(Pv\) 也有空间增宽准则。固定态取 \(\log R=o(n)\) 可以支付 \(\Gamma_{0n}/4\)，这份下界允许趋零。
5. [无质量反例](math_tools/handoffs/2026-12-03/sign-width/FREE.md)用四维无质量格标量场同型符号源，整立方全部可测预测，n=1 到 4 的最坏相对**平方**误差及指定余项首次低于 1% 的半径都为 **5、8、11、14**。只确定这四组。无质量场的数值不能代替 Wilson 的宽度。

## 主控可直接使用的检验

在同一态、同一格距、同一源下，若某空间预测对 \(P^a v,P^{a+1}v\) 的最坏平方误差已付 \(\delta\)，则在 b 的最坏范数误差至多
\(\sqrt\delta+\sqrt{1-\Gamma_{ab}}\)。若只检验归一余项对同一个正收缩的响应，变化上端可取
\(\sqrt{1-\Gamma_{ab}}+\sqrt{1-c_{a+b}^2/(c_{2a}c_{2b})}\)。沿整窗可用两端最大收费。未知矩需共同区间且验正分母。反射的虚部和所有交叉保留。热圆、选动量、先细化后扩盒的物理真空分开。

**仍缺输入。** 两列可被预测不蕴含时间损失足够大。要回到[物理四矩行](math_tools/handoffs/2026-12-03/sign-width/../spectral-interval/PHYSICAL.md)，还需实际同源 \(D_{2n+1}\le q^2D_{2n}\) 在无界子列成立，或同一归一余项的一致动力学下端，并核实源覆盖与指定相。收缩与反例均未证明或否证 Clay 问题。

## 来源和复算

12 月 3 日按 48 小时周期重读项目 GitHub、INSPIRE、arXiv 与公司公开数学来源，缓存 SHA256 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd，沿用[同期外部记录](math_tools/handoffs/2026-12-03/sign-width/../corner-team/seed20-sources.md)。定向核对 [DLMF 的 Christoffel–Darboux 公式](https://dlmf.nist.gov/18.2#v)和[三角表示](https://dlmf.nist.gov/18.5#E2)。[OpenAI 的多项式配对](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Analysis/Cotype/ChebyshevBounds.lean#L20-L79)提供了转到角变量再用明确权重的范例。[Anthropic 的全纯估计](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/lattices/proof/QL/Analysis/Calculus/Holomorphic.lean#L20-L79)用于对照邻域支配。两项均核读固定代码，未运行外部工程。这里的半圆权、指数倾斜和反射代价另行推导。最小对照是[不用复移的 36 组双角积分](math_tools/handoffs/2026-12-03/sign-width/angular.py)与[1512 个原矩阵比较](math_tools/handoffs/2026-12-03/sign-width/late.py)。未采用任何外部质量假设。

从解压根目录运行。须有 Python 3、NumPy、SciPy 与 [Lean 工具链](math_tools/handoffs/2026-12-03/sign-width/lean-toolchain)。第一行复读固定 Green 表和六报告，第二行另从整数积分重建 Green 表并运行上游全部入口。Lean 仅有新增 36 条与上游 20 条标量算术。无限维 Gibbs、反射、谱及积分误差的全部证明没有形式化。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/sign-width/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/sign-width/check.py --lean --full --upstream
~~~
