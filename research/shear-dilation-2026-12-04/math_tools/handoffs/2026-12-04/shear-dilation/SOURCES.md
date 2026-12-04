# 可移植的方法和外部对照

- Karateev 给出守恒应力的谱分解。这里在每个真实质量壳、每个能量层先计算方位角平均，再使用所有偶次角矩。Osborn 与 Petkou 的自由 Maxwell 应力点核用于独立的有符号对照。两篇工作的输入都保留了点应力的取向。[Karateev](https://arxiv.org/abs/2012.08538) · [Osborn 与 Petkou](https://arxiv.org/abs/hep-th/9307010)
- Lawrence 将反射正谱的线性目标转为原观测的对偶界。Mutzel 与 Tilloy 的 2026 年预印本给出可验证的有限半正定松弛。这里把谱函数下界落实为一条全区间支撑线，用 Sturm 算法核对，再用可逆两态模型使界取等。两种对偶工作可在加入原 Wilson 的新矩后继续应用；对有界分母的额外费用见本卡的 14 矩反例。[Lawrence](https://arxiv.org/abs/2408.11766) · [Mutzel 与 Tilloy](https://arxiv.org/abs/2606.09791)
- 原场在 Wilson 同轨迹上做多层条件积分。新读数只多取一个空间位移。经典多层算法解释独立条件期望如何用于分离源的配对，实际数字使用本项目冻结的场、核和热圆。[Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014) · [原 Wilson 数据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/e4a2da2135494bc82785c3c13855247bdd137a62/research/cone-shear-2026-12-04)
- OpenAI 数学仓记录研究稿与论证修订，Anthropic 发布的 Schwartz 研究记录说明 BootLoops 如何将数值发现变为可检查的不等式证书。此次实现采用这类可公开核验的步骤。两态极值、反号 Maxwell 与真实 Wilson 均有各自的复算入口，Lean 文件只检查 10 条标量恒等式。所需各向同性 Wilson 红外上界仍须由原作用取得。[OpenAI 固定提交](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6) · [Anthropic 研究记录](https://www.anthropic.com/research/claude-shaped-science) · [Anthropic 形式化仓](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)

12 月 4 日本轮读取项目十一项来源的缓存和更新结果。核验仓、Gaugefields.jl、arXiv 数学物理及格点的最近成功时间分别落在当日 04:02–04:04 UTC。其余七项沿用 12 月 2 日已成功的检查，以免反复轮询。定向补读两篇谱对偶原稿。公开证据能给出本卡的计算方法和对照，尚未找到可以直接支付指定 Wilson 真空无界晚时余量的定理。
