# 来源、证据层级与迁移

2026 年 12 月 13 日。沿用项目 48 小时去重周期，复用[本日的十一源索引](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/43a48e44d42d51eb86ef63a1a98934e884632afe/research/six-questions-2026-12-13/scan.json)及[前批原文筛选](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/43a48e44d42d51eb86ef63a1a98934e884632afe/research/six-questions-2026-12-13/SOURCES.md)。本轮新增的直接输入是以下 28 份仓内固定原稿。逐项 SHA256 见 [upstream.tsv](upstream.tsv)，列为提交、文件 SHA256、相对路径、工作区核对状态。它说明核对的是哪版文字，不能替代证明。原始 16 份场单列在 [FIELD](FIELD.md)。

## 依赖关系

* 第 83 轮提供原始历史、四轴实形状比较和指定各相的低能下端。第 85 轮提供无限体积压力的矩形控制。它们的全部 RG 估计并未在此包重证。
* 第 86 轮 LIFT、DUAL、FORMS 提供共同通量热谱及辅助形状平均。可见中心与覆盖核的方向相反。把辅助谱归一搬回原相用的是共同压强。判定不同物理历史等价不在本轮范围内。
* 第 87 轮给无二阶提升时的反射消失及纯度上端。新审计在此基础上把普通长圆的三元组约束直接用于实长宽比。没有重做原子格大偏差的所有常数。
* 三向平移线只在相同的有理角、分母和宏观提取下用第 86 轮 CUBE、BALANCE、REPLAY。素数大小只用[Bertrand 定理](https://math.stanford.edu/~ksound/Math155W10/Bertrand.pdf)。不需任何未证数论假设。

## 从既有工具与外部公开成果保留的方法

| 公开来源或已有做法 | 本轮实际迁移 | 反向核验 |
|---|---|---|
| [OpenAI 公开手稿目录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md)与前批的算术张量笔记 | 保留全部分级标签，比较取商和先求和的成本，再把单个可变参数改成一串有误差界的选择 | MIRROR 同普通谱异通量检验，先删标签会失去判别力 |
| [Anthropic 模自举报告](https://www.anthropic.com/research/claude-black-hole-physics)与前批的饱和测试 | 先找允许取等的谱配置，再验证候选包络与几何实现 | TWIST 的单加三饱和只说明标量锐性，有限群转移另查 |
| [项目上轮六问复核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/43a48e44d42d51eb86ef63a1a98934e884632afe/research/six-questions-2026-12-13/README.md) | 每项列去前提、推广、等价改写、组合、反例、有限余项 | 卡片中单独标明确定性、条件式及未付实格输入 |
| [第 86 轮电磁通量表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/DUAL.md) | 以同一物理形状的两种辅助热谱总和代替普通首根占优 | 单独反转三项、六项及含非平凡扭曲的分母 |
| [前批外部文献筛选](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/43a48e44d42d51eb86ef63a1a98934e884632afe/research/six-questions-2026-12-13/SOURCES.md) | 继续把三维规范作用的数值结果限定在读法对照 | QUOTIENT 的三维 Z₂ 只核方向与归一，未用于四维动力学 |

表中方法联系由本项目提出。公开手稿、事后研究叙述与程序证书分别计证据。文中八态阈值及反例是本包推导，不归因于未披露的模型思维过程。没有将外部猜想当四维前提。

## 固定原稿

* [physical-cone83/CONE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)
* [physical-rg83/INPUT.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)
* [physical-shape83/AXES.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-shape83/AXES.md)
* [physical-shape83/SPECTRUM.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-shape83/SPECTRUM.md)
* [physical-shape83/SIDE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-shape83/SIDE.md)
* [physical-thermal85/PRESSURE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md)
* [physical-thermal85/RECTANGLES.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/RECTANGLES.md)
* [physical-thermal85/PAIR.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/PAIR.md)
* [physical-cooling85/ANGLE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/ANGLE.md)
* [physical-cooling85/COOL.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/COOL.md)
* [physical-cooling85/RANK.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md)
* [physical-cooling85/WIDE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/WIDE.md)
* [physical-confinement86/LIFT.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/LIFT.md)
* [physical-confinement86/DUAL.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/DUAL.md)
* [physical-confinement86/CUT.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/CUT.md)
* [physical-confinement86/FORMS.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/FORMS.md)
* [physical-confinement86/FLUX.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/FLUX.md)
* [physical-shear86/BALANCE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/BALANCE.md)
* [physical-shear86/AFFINITY.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/AFFINITY.md)
* [physical-shear86/CUBE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/CUBE.md)
* [physical-shear86/REPLAY.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/REPLAY.md)
* [physical-shear86/SEAM.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/SEAM.md)
* [physical-dimension86/CUBIC.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-dimension86/CUBIC.md)
* [physical-shift87/REFLECT.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-shift87/REFLECT.md)
* [physical-shift87/CUBIC.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-shift87/CUBIC.md)
* [physical-transport87/TOPOLOGY.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-transport87/TOPOLOGY.md)
* [physical-transport87/RARE.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-transport87/RARE.md)
* [physical-shift87/FOREST.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-shift87/FOREST.md)
