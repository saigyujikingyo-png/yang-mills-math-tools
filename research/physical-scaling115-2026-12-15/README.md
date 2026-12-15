# 第 115 轮　固定低能窗、两圆亲和度与整数热秩

**本轮得到一条条件充分判据。** 固定一个紧单群和同一条十月 Wilson 历史。在 [L1–L8](math_tools/handoffs/2026-12-15/physical-scaling115/CLOSE.md) 所列的实表、热谱、平移和逐相接口下，以 \(u_n=2^nu_0\) 为长度单位，取空间 \((4,8,32)u_n\)。记 \(K_n(t)\) 为时间 \(tu_n\) 的首根归零热迹，保留全部 Gauss 谱及重数。两项条件是
\[
 \sup_{n\gg1}\frac{K_n(1)^2}{K_n(2)}
    \log\!\frac{\sqrt{K_n(1)K_n(32)}}{K_n(33/2)}<\infty,
 \qquad u_n^4P(\infty,u_n,u_n,u_n)\longrightarrow0.
\]
压强用共同四向无限体积减法。两项均在原提取后同一实表的整个后尾成立时，全部指定支撑相有共同正质量下端。第一项的上界不要求小。第二项在此判据中可等价改用 \(K_n(1)/K_n(2)\to1\)，见 L8。未证明实际四维原 Wilson 运行达到两项条件。全文为解析论证加局部复算。

## 1　关键步骤和审查次序

1. [形状 Y3–Y9](math_tools/handoffs/2026-12-15/physical-shape115/README.md) 给有理谱窗的全纯比较。原始热根在复形状下允许碰撞。先在所有有序编号上消去靠零和高能端，再比较两个实形状区间的积分。一份不变的低能阈值足够。
2. [CLOSE §§2–3](math_tools/handoffs/2026-12-15/physical-scaling115/CLOSE.md) 只用 [上轮 C34](math_tools/handoffs/2026-12-15/physical-cusp114/README.md) 在三种固定旁观对上的纵标记下端和一次真半缝。若一份正极限根很小，空间一边加倍就迫使它几乎加倍。即使它的三维动量为零也成立。C34 依赖 [E1](math_tools/handoffs/2026-12-15/physical-energy114/README.md) 的临界原子排除。[DET](math_tools/handoffs/2026-12-15/physical-scaling115/DET.md) 给 E1 末段的另证与有信息损失的版本。
3. [首能归零计数 YA1](math_tools/handoffs/2026-12-15/physical-yaudit115/README.md) 与 [原指数计数 PA1](math_tools/handoffs/2026-12-15/physical-paudit115/README.md) 独立核对了从极限到实际层的顺序。若固定窗的计数上升，选第一份越界编号，三次空间加倍后仍在离零的正紧窗内。极限根的增长方向排除这种跨越。更精确地，任意固定 \(1<\sigma<16\) 和足够小的固定 \(e>0\) 都有 \(N_{n+1}(e)\le N_n(e/\sigma)\)，见 L6。
4. 计数稳定在整数 \(k\ge1\)。在每个正紧形状盒上，首根归零热迹与只减共同无限压强的热迹都趋于 \(k\)。第 \(k\) 根以后的尾和与三份半缝都趋零，遂有 [严格有限初值和回传](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)。[PA14–PA18](math_tools/handoffs/2026-12-15/physical-paudit115/README.md) 还给指数余量。未将 \(k\) 设为一，未替换指定真空相。

## 2　其余结果的逻辑位置

* [压强 P1–P40](math_tools/handoffs/2026-12-15/physical-pressure115/README.md) 研究二阶谱质量是否在首指数量级，给出对三方向无限压强的限制和达到固定常数的模型。结合本轮结论，凡同时假定无严格初值和上述两项条件的结论，只保留为分段反证。不能用它们断言实测有正下端。
* [单缝 S1–S10](math_tools/handoffs/2026-12-15/physical-select115/README.md) 用不同伸长顺序、剪切和带重数的交叉预算独立得到 \(129/800\) 的必要下端，所选链路不需要全纯有理窗。该下端不再是 L1 的限制。
* [PA13](math_tools/handoffs/2026-12-15/physical-paudit115/README.md) 单列部分只使用在所有固定层移上压强消失的聚点，需核对相应局部输入。允许其他层的大压强时，原指数计数仍可能在那些层上升。
* [#103 FAMILY](math_tools/handoffs/2026-12-14/physical-affinex103/FAMILY.md) 的光子加静态直和保留四轴普通谱及全部斜缝，第一项有界而立方首指数不消失。该对照没有原 Wilson 局部性。对真实运行应分别核算两项。

## 3　复算

从项目根执行以下命令，或在发行包根运行 `python3 -B replay-all.py`。各脚本只用标准库。

~~~sh
for part in scaling shape yaudit paudit pressure select
do
  python3 -I -B "math_tools/handoffs/2026-12-15/physical-${part}115/check.py" || exit 1
done
~~~

本目录核对有理谱窗、固定倍数下的计数与递推、周期高斯的截尾和 Fejér 平均。各独立目录另列验证对象。有限复算不验证原历史的两条费用假设、所有复根的解析延拓或连续极限。未新增生产链。
