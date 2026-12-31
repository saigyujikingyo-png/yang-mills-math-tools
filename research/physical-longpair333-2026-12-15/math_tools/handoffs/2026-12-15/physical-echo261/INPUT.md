# 第 261 轮交叉审计与复算入口

2026-12-28。承接 [第 260 轮](../physical-winding260/README.md) 的[公开原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d6105d21f9cb27a1818913a35692b2f71161d727/research/physical-winding260-2026-12-15)。三稿都保留原始普通圆和同一提取，不混用全尾有界支与无界支。未开新生产链，未改三座 Lean 封箱底库。

* [ECH](README.md) 的两缝低秩配对和截热误差。独查热列两私片的缩并次序及秩界后，ECH26–31 用整个热窗的二范估计去掉逐根相加的热迹幂，给任一固定阶的残差下端。读[复算](check.py)及 [34 条有限引理](Audit.lean)。没有把反射奇列删去。
* [FAN](../physical-fan261/README.md) 的一位相接读数与两窗条件谱。核对时间两个切口的交点归属、公共报告的真分母、同列正型在列组上取平均、两次投影秩与可测选择。读[程序](../physical-fan261/check.py)及 [33 条有限引理](../physical-fan261/Audit.lean)。该情形的多窗迹尾改进在 FAN24–30，用后段作报告，但最后必须先逐截面付误差。
* [SKT](../physical-socket261/README.md) 的中心混合。复核左乘掩膜的删失底、单层及多步外推时 Haar 顺序、横向外场的两种边缘化、嵌套报告选首个命中、极大行筛选的限制与 SKT30–35 的多步切向二阶差。读[程序](../physical-socket261/check.py)及 [36 条有限引理](../physical-socket261/Audit.lean)。中心混合只限制所检验的操作，不能据此将每组列数封顶为二。

各目录都可用 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean` 复算。Lean 只涵盖列出的有限部分，无完整 Wilson 连续极限机证。

本轮复查十一组登记源，读数与第 260 轮相同。沿用[本日 GitHub 核查](../physical-incidence258/INPUT.md)、[OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)和[公开方法比较](../physical-relay228/WATCH.md)。本轮没有新增外部定理假设。固定字母的 [APR](../physical-aperture260/README.md) 和 [HLO38](../physical-hollow254/README.md) 都只作推理范围反查。
