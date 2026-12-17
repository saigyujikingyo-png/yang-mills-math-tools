# 来源与证明边界

[绝对能窗重数](LEVELS.md) 还用到 [BRIDGE (10)](../physical-block97/BRIDGE.md) 的正秩分位数和 [WINDOW (W3)](../physical-thick97/WINDOW.md) 的全方向指数矩。

本卷在指定本地交接稿上作独立推导和有限代数复算。未重新审定十月构造的全部证明文件，也未作新的外部文献扫描。全局阶段登记、外部扫描及固定版本发布留给主控的合并流程。本子任务只在本目录交付。

| 本卷用途 | 直接来源 | 实际使用的输入 |
|---|---|---|
| 支撑相有谱到同一原场的正窗 | [第 97 轮 WINDOW §1–2](../physical-thick97/WINDOW.md)、[第 84 轮 WINDOW §1–2](../../2026-12-12/physical-audit84/WINDOW.md)、[原格有界代理](../../2026-12-12/uv53/README.md) | 上游指向[十月版本 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。取严格正时分离词稠密、逐相热矩连续、满支撑混合和重心、有限个固定间距反射矩的同一有界局部原格代理。要求正开窗内部余量。 |
| 三维联合指数矩及预测器 | [ANALYTIC](../physical-thick97/ANALYTIC.md)、[CHESS](../physical-thick97/CHESS.md)、[WINDOW §3](../physical-thick97/WINDOW.md) | 等边原格、普通和两层斜向正转移、原半长热迹控制、分组实格极限及棋盘法。主结论只用 (W5) 的对数幂常数，不依赖 [PAIR](../physical-thick97/PAIR.md) 的一致常数或 (W9) 的波动下端。 |
| 单端补位、共同信息 | [REFINE §1–3](../physical-positive97/REFINE.md)、[FOLD](../physical-positive97/FOLD.md)、[TIPS](../physical-positive97/TIPS.md) | 在符合标准 Borel 条件的联合律上用单端随机位历史，互信息按真边缘支付。旧范围用 TIPS 的分位数和固定概率事件。 |
| 时间桥方向与反例 | [BRIDGE](../physical-block97/BRIDGE.md)、[INFO](../physical-block97/INFO.md)、[RESET](../physical-block97/RESET.md) | 全部是同一原热圆的完整空间片。两次不同方向的桥仅用于逐项比较。重置例只检验朴素补带费用，不代表 Wilson 几何。 |
| 长弧中点及负方向 | [MIDPOINT](../physical-block97/MIDPOINT.md)、[METRIC](../physical-block97/METRIC.md)、[正号生成](../physical-source97/FLOOR.md) | 新稿 [MIDPOINT](MIDPOINT.md) 采用不同截断位置，允许剩余相关及误差。无条件符号假设已被[有限原 Wilson 的绕圈反例](../physical-source97/WINDING.md)限制。 |
| 保对角的热迹测试 | [第 84 轮 WINDOW (7)](../../2026-12-12/physical-audit84/WINDOW.md) | 仅 [CLOSE](CLOSE.md) 使用 \(J_R(t)\) 的同历史热下端，主线不依赖该强度的三圆结论。 |

[OVERLAP](OVERLAP.md)、[OPEN](OPEN.md)、[SHARP](SHARP.md)、[GUARDS](GUARDS.md)、[CRITERIA](CRITERIA.md)、[VACUUM](VACUUM.md) 给本轮的附加推导。各篇采用自己列明的核归一，普通首根一的 \(T_s\) 与整圆迹一的 \(U_s\) 关系为 \(U_s=T_s/K_R^{s/R}\)。[OPEN](OPEN.md) 和 [GUARDS](GUARDS.md) 中 \(T_s(x,y)\) 专指对数密度，有别于这条关系中的热算子。所有概率误差按 \({\rm TV}=\|\cdot\|_1/2\)，所有熵和时距系数使用自然对数。
