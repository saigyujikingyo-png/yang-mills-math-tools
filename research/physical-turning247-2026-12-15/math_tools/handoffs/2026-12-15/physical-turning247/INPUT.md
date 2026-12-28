# 第 247 轮　依赖、复算、尚需的输入

2026-12-28。目录日沿用主干归档日。

| 入口 | 结论和限制 | 离线核验 |
|---|---|---|
| [TRN](README.md) | 同一横轴首分量与其时间反射像在任意有限批、总时长小于半周的分散带上等律。TRN16–23 只用普通圆给带弃权的检验 | [脚本](check.py) 34,894 个圆布局，93,609 次有理移动，3,800 组真实步及复移位，32,076 份后验支持，15,625 组价格和 2,040 组含本地依赖的预测，21,321 个缺位符号。 [Lean](Audit.lean) 22 条 |
| [RLY](../physical-relay247/README.md) | 相向两口放在不同位置，上下行从相反两端断开。额外检验是正距离两组原键的联合信息密度。RLY33 用两向开段率的乘积 | 原桥、双隙、标签序、奇谱迹与折叠例。44 条 |
| [CV](../physical-curve247/README.md) | 开段上单串高分沿宽度的衰退及其定性例 | 有限圆、极端低概率和横向连接。20 条 |
| [VRG](../physical-verge247/README.md) | 周界问题的物理面积界及带前缀的离散判据。VRG27i 使用原方体复制散度强式 | 层距、总相关、前缀截断及面积计数。41 条 |

在项目根运行以下各项

~~~sh
for name in turning relay curve verge
do
  OPENBLAS_NUM_THREADS=1 python3 -IB "math_tools/handoffs/2026-12-15/physical-${name}247/check.py" --lean || exit 1
done
~~~

四个脚本不带最后的参数也能复算有限部分。Lean 4.32.0 使用只读 Mathlib 缓存，127 条声明检查有限和及标量，未形式化开段极限、格场几何和解析延拓。没有新增生产样本。TRN 的浮点例以 \(2\cdot10^{-12}\) 量级容差复核。分隔段重复使用 [BU](../physical-bulk201/README.md)，共同取整用 [SEC](../physical-sectors238/README.md)，开段标记与圆上转回用 [LCT](../physical-contiguity242/README.md)，试验沿用 [SLT](../physical-shelter246/README.md)。以任意给定合格窗作第一步，先把窗放在一只足够大的固定真圆内。无误差等式只对文中注明的极限使用。

**资料。** 同日按 [筛选方法](../physical-relay228/WATCH.md) 及 [跟踪表](../physical-prefix229/WATCH.md) 更新，沿用 [上一轮输入记录](../physical-shelter246/INPUT.md) 的 [OpenAI math 固定历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 与可见分支。未发现需要变更本轮论证的外部结果。上述几何和判别新推导不依赖外部新稿。
