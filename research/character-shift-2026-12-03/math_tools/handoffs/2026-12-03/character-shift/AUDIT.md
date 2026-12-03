# 第 25 轮复核和方法来源

2026 年 12 月 3 日，从 [主控固定提交](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c1138ee52e253e94e2ac635faa9e76f1df16a39/research/boost-prefix-2026-12-03/math_tools/handoffs/2026-12-03/boost-prefix/README.md) 读取 [原 ZIP](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/0c1138ee52e253e94e2ac635faa9e76f1df16a39/research/boost-prefix-2026-12-03/wilson-boost-prefix-2026-12-03.zip)。采用链接的 40 位提交号，交接正文散列前额外附着的单个 6 未计入版本号。实测 SHA256 为 `5f4ddb65061ac4f5a4b7a28f2d03662303a1e0aa8ba60437b609cf7369211546`。185 项全部和本机原件一致，另在独立目录重放了核算程序及 14 条 Lean 标量。四个附加证明文件在 `inputs.sha256` 中逐件列明。

## 检查结论

* 时间真空同臂是第一片同号插入。[ANGLE `1](ANGLE.md) 逐项列出两种取法的差别。第 0 片和第 1 片各取不同取向的两根边才有四边相加的费用。计算按原实坐标绕行延拓保留所有重复边。未发现使原两时距结论失效的漏项。
* [TWELVE](../boost-prefix/TWELVE.md) 的热圆反向跃迁实际存在。正热矩不是单位区间矩。本轮只在行列式积分上用镜像对称，显式余子式使用了同一个时距表。反射奇投影的空间坐标使用 x，时间两片和两侧不混读。校正前后的零方向一般不同。
* 同期工具侧 boost-trial 也核了同臂和三时距叉积，并以不同的法向消元方法研究非退化。主控后续 diagonal-table 以斜反射处理扩盒聚点。本轮四边增益是对所有合格有限圆和每个有限空间柱的显式证明。其常数明显小于扩盒方法的数值，不把后者移到小盒。另列 [SWEEP `3](SWEEP.md) 的条件常数转换，以便独立代入其他来源的下端。
* [PHASE](../boost-prefix/PHASE.md) 的两个指数符号与 \(e^{ixp}\) 一致。调制后频率移 \(+\delta\sqrt T\)，重置平移墙则移到均值 \(\delta-sm\)。无质量分支必须取固定 \(\delta>0\)。[REAL](../boost-prefix/REAL.md) 端点的二项逼近只需非零光锥射线上无质量，二项差分表每个时移均向前。单项式误差仍按绝对系数求和。[ABEL](ABEL.md) 给整表的独立误差评估，保留大相消时的实际成本。
* 有隙两粒例可参照 [seed25-sources](../corner-team/seed25-sources.md)，半侧未必读到总快度。新的投影估计与相位逼近只给可证伪的检验和条件转换，没有证明实际 Wilson 半侧的晚时下端。

## 来源跟踪

本轮执行 `python3 -B math_tools/tool.py feeds`，11 路公开来源摘要仍为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。使用项目 48 小时缓存，覆盖 GitHub、INSPIRE、arXiv 数学物理与格点、OpenAI、Anthropic 和 Google DeepMind 的公开数学成果。和第 24 轮没有差异。没有新增模型方法可直接补上原场动力学下端。

本轮定向核对了三项可复用的数学内容。

1. [NIST DLMF `18.38](https://dlmf.nist.gov/18.38) 与 [`18.5](https://dlmf.nist.gov/18.5) 给切比雪夫多项式的区间控制和表示。这里用 \(4S-I\) 及区间外点 3，直接验残差和递推稳定性。没有把首一多项式的最优性当作所有原场校正程序的最优性。最小复核可比较 J=55 和 58。
2. [NIST DLMF 10.32.9](https://dlmf.nist.gov/10.32.E9) 给改阶 Bessel 核的快度积分，适用于正实 \(MR\)。Abel 逆积分及尾费在本包另推。最小复核看 x 与 −x 的符号，再按无质量幂比对有理区间。
3. [Osterwalder 与 Seiler 的原论文](https://doi.org/10.1016/0003-4916%2878%2990039-8) 的公开摘要说明格点正转移的背景。本轮没有从摘要引用任何特定常数。原作用投影、四边删面和跨面正性分别在上游原稿及 [CHARACTER](CHARACTER.md) 明列。普通正矩 \(J_2>J_1\) 的反例说明热圆镜像这项额外前提必须单独验证。
