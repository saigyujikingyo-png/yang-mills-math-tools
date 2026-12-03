# Wilson 时间列与双端桥

三项结果的适用范围各自独立。复算使用 Python 3，前两项只需标准库，第三项需要 NumPy。在包根目录运行下列命令。

| 入口 | 结果 | 范围 |
|---|---|---|
| `python3 -B -m scalar.shear_column_rank` | [二维外场交换、三维障碍、坏墙代价](../../../scalar/shear_column_rank.md) | 原作用确定性比较。两档小概率上界只适用于指定近周期事件 |
| `python3 -B -m scalar.shear_bridge_centered` | [完整桥的中心化四阶矩门槛](../../../scalar/shear_bridge_centered.md) | 继承两盒原纯度工作输入。实际四阶矩待验 |
| `python3 -B -m scalar.shear_mask_projection` | [相邻片条件投影](../../../scalar/shear_mask_projection.md) | 同一 80×72 确认档的回溯成本，两个响应下端仍为零 |

三个同名 JSON 是输出。包内保留两份上游原稿和复算所需的数据子集。完整上游档见[矩形掩码](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/k2-rectangle-mask-2026-12-03)及[完整双端桥](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/joint-omission-2026-12-03)。本包未建立指定相在扩盒、细化及无界阶的统一质量间隙。
