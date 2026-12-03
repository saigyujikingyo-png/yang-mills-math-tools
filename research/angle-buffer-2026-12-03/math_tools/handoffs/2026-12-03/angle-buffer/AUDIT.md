# 2026 年 12 月 3 日核对记录

## 原稿与数据

* [angular-pairs 固定 ANGLE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7c10900eb0c30fb8883a5a6d6410e0087637689e/research/angular-pairs-2026-12-03/math_tools/handoffs/2026-12-03/angular-pairs/ANGLE.md)及[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/7c10900eb0c30fb8883a5a6d6410e0087637689e/research/angular-pairs-2026-12-03/wilson-angular-pairs-2026-12-03.zip)。168 项，SHA256 `8f8805c752f7344245a5a2a20a73d1d9faa7319df4c1f364bde556e58e1c5de3`。
* [near-pair 固定说明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cb360f07fd76f4bda95e6993193f4d4e276ef2e/research/near-pair-2026-12-03/math_tools/handoffs/2026-12-03/near-pair/README.md)及[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/8cb360f07fd76f4bda95e6993193f4d4e276ef2e/research/near-pair-2026-12-03/wilson-near-pair-2026-12-03.zip)。12 项，SHA256 `35601d503a21b201e84eb71ab66a8779a9e937937ce050c93a6288b37f747214`。
* 远端包对本机逐件读回，重叠 8 项逐字节相同，合计 172 项在[输入清单](inputs.sha256)。重建 8³ 和 12³ 原帧，重新执行原三份附稿、复矩阵实现、16 项上游 Lean 算术、近端行列式和 265 阶段对照。原单弦上端仍为旧预算的 20.911742 倍。近端正向热矩下端为 \(1.48083544\,10^{-10}\) 与 \(2.85657473\,10^{-10}\)，均沿用各自口径。没有拿它们给本次行定号。
* [本轮 Lean](AngleBuffer.lean)检查 32 项标量，包括调和估计、几何权、热圆切线的平方分解、内移归一和六个大整数比较。另对 3520 组热矩和 Gram 作有理复算。没有把条件概率、连续模型、相支撑、抽样误差或 Yang–Mills 动力学形式化。

## 本轮定向文献与公开方法

运行 `python3 -B math_tools/tool.py feeds`，本轮输出 SHA256 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。GitHub、arXiv、INSPIRE 及公司公开仓按 48 小时缓存核对，与第十三轮相同。外部工作在本轮用作方法及风险校验。

1. [Lüscher 与 Weisz，附录 A](https://arxiv.org/pdf/hep-lat/0108014#page=13)讨论固定边界下的条件不变更新与独立分区。这里一条条件平稳轨迹足够保住均值，但其逐次读数一般相关。[两盒第 3 节](WILSON.md)用跨弧反射乘积读取独立副本的理论成本。最小核查是把 k 设为 1 再与同臂普通成本逐项比较。
2. [Barca 等，第二节的独立子域](https://arxiv.org/pdf/2406.12656#page=3)给 Wilson 作用的单时间片切分及连接边归属。本文的两道切口均用最邻作用。若改进作用跨越该片，必须重新分离。可先检查 256 路径的两个不同切口是否各自复出反射矩。
3. [SU(2) 条件估计手稿](https://arxiv.org/pdf/2611.11534#page=172)列出单点条件控制与全局方差常数分离的例子。对应本轮的核查问题是整条负臂能否越过朝向扣项。[自由场例子](PACKET.md)显示即使给足空间也能失败。没有从局部常数推出物理隙。
4. [DLMF 10.32](https://dlmf.nist.gov/10.32)的修正 Bessel 积分表示用于核对有质量标量的径向 Green 函数。实空间 16 项配对与单粒子 Fourier 极限各自核对，不引入应力张量匹配假设。
5. [OpenAI 公开数学集合](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/README.md)中缓冲比较的可迁移步骤是先列出两份条件律共同可读的边界。第 1 节把它改写成原弧与移后弧的交集，实际比较由 Wilson 条件独立给出。[Anthropic 公开形式化仓](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/README.md)沿用可独立回放、区分纸面假设和算术核验的组织方式。未使用非公开推理过程。没有在以上公开来源中找到能支付本项目长时局部响应的现成四维估计。
