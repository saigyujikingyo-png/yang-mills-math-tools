# 第 254 轮的输入、审计和分工

2026-12-28，主文 [ILC](README.md)。四个入口都可在自己的目录运行
```
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
```
不带 `--lean` 只做离线有限检验。带该选项须有项目现存 Lean 4.32.0 与 Mathlib 缓存。三份底库均不写入。

## 同史输入

[BU3–8、29](../physical-bulk201/README.md) 给横向首簇、正列和远窗替换。[ALS1](../physical-aliastight249/README.md) 用同一提取的普通跨形状热迹上端排除物理平移的别名，保留时间半周平移这一步在 ILC22–24 必用。原面拆分沿 [FC3](../physical-fibercut248/README.md)。严格分离带联合等律用 [STC1](../physical-stretch252/README.md)。两批替换与相接几何按 [STN38–42](../physical-stencil253/README.md)。ILC22 的反读和时间交换相差半周，二阶矩阵转置检验只能在这条等式成立后使用。写在所有时间反读上的等式均指半臂位置已经反射对齐。

一般完全正投影的乘积结论可对照 [Jesse Peterson 的算子代数讲义，第八章](https://www.math.vanderbilt.edu/peters10/teaching/spring2020/OperatorAlgebras.pdf#page=142)。ILC12 只用投影 Schwarz 与极化重证。取得共同分母、压缩、两份正交基以及第二反射的应用在主文逐步给出。审核特别检查矩阵指标转置、实结构、压缩后的向量泛函、两臂共享记录与多重极限。没有把角空间上的正性偷放到原格谱投影。

## 四份有限检查

|入口|核对内容|独立 Lean 标量或有限和|
|---|---|---|
|[ILC](check.py)|225 组复块的正负部、共同分母与反表示，2 至 12 阶转置的负子空间，144 种中心翻转和 41616 对离散字符原子|[23](Audit.lean)|
|[HLO](../physical-hollow254/README.md)|开矩形的振幅、另一端的积分和热尾，固定宽管与四轴对照|[42](../physical-hollow254/Audit.lean)|
|[TIL](../physical-tiling254/README.md)|多道分离缝消息、名单和误差的同场支付，横向模型中不能独立乘秩的对照|[26](../physical-tiling254/Audit.lean)|
|[TRL](../physical-trellis254/README.md)|固定中墙后的左右余场乘积参照，密度平方一致可积时的固定秩损失|[7](../physical-trellis254/Audit.lean)|

共 98 条。脚本核对整套声明名和标准公理。没有把程序的矩阵取样、超积、Haar 极限和 Wilson 上游当作 Lean 机证。三份附稿沿用 [NDL](../physical-needle253/README.md) 的给公开墙后再计秩。HLO 的面积代价没有被 ILC 消去，TIL 的消息可复用需按报告算法收费，TRL7 的平方一致可积是待证输入。四件各自只使用其正文列明的条件。

## 上游巡检

本轮 09:58 UTC 按远端分支头回查 [OpenAI 数学库](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 与同源 Wilson 研究分支，沿用[公开对照清单](../physical-relay228/WATCH.md)和[增补](../physical-prefix229/WATCH.md)。可见的 feedback、filling、schur、sector、vertex、ward 六头仍为 c148fd90、52e4ef47、bcc729af、3f99bf5d、85c92a6b、0c664f0c。登记源的缓存对照无新增证明输入。只根据公开可读的对象，不推断私人会话或未发布稿。
