# 第 240 轮　同圆来源与独立核对

2026-12-27。使用 [THN §1](README.md) 的同一原史、正距、菜单和限序。物理部分检验普通全尾 S1、标准热秩有界、正峰与各首分量固定开窗信号全消失的合取。在有限格单独成立的估计见各稿，不把条件分支结论移给一般规范场。

| 原稿 | 主要输入与结论 | 适用边界 |
|---|---|---|
| [XZH](../physical-shifts240/README.md) | 用真正换轴与混合缝比较，沿 \(x,z\) 两轴的三个非零半移都要付热压力差 | 纯 \(y\) 半移仍须额外输入 |
| [THN1–27](README.md) | 两轴同时放大，逐中心积分谱尾。固定保留份额按最重热概率切分，真均值取完整熵 | 固定菜单先做原提取，保留真正长回程 |
| [RECT](../physical-rectangle240/README.md) 与 [THN28–32](README.md) | 同一矩形给底后估中墙信息及开积分分解费用。按真实内部筛选也能给平均下端 | 真中墙与最优分解分别估，不能相加 |
| [THN33–45](README.md) | 两份独立普通圆上的单带交叉比消去首根及单端势。给开口项相加的拟合误差和相对熵下端 | 需要归组后交叉差的一致可积性。裸局部作用含内部未积变量 |
| [TSL](../physical-slit240/README.md) | 切除一臂后，考察真实开口积分按其两边边缘归一所得的近一奇异方向 | 分母与旧整圆的分母有别 |
| [TCU](../physical-tree240/README.md) | 项可选不同切口时以对偶检验估算带符号费用 | 不能直接套共同非负标签下端 |
| [RHO](../physical-diffusion240/README.md) | 单轴实圆的常数与加密代价，含连续、跳跃的对照 | 沿单轴的例子不控制混合缝 |

## 复算与出处

六目录运行下列入口。每次均从源文件重算，Lean 需封箱项目已有的 Mathlib 缓存，只读使用。

~~~bash
for name in thinning diffusion rectangle shifts slit tree
do
  OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-"$name"240/check.py --lean
done
~~~

逐声明查公理并将警告作错。按上述顺序分别有 45、34、52、40、47、29 项，共 247 项。THN 的 finiteOpenFit 同时用完整概率表、匹配误差和共同次表支配证明有限 KL 步。其余包括标量、有限和及有限命题。本文的连续积分、谱极限、物理输入与开窗标记构造未整体形式化。THN 入口重算 34,560 组群平移检查、194,400 个谱尾位置、1,600 组真实闭迹上的两片试验、120 张允许内部筛选的八元表、360 组拟合和 16,380 个有理边缘。浮点验证仅用于查符号和归一。各伴稿另列各自精度。没有启动生产链。

本轮订阅结果同上轮。沿用 [OpenAI 数学提交](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)、[八稿筛选](../physical-prefix229/WATCH.md) 和 [Astra Pro 查询线](../physical-collar212/WATCH.md)，计算和证明不依赖未核的外部结论。前轮主输入为 [POS、DEN](../physical-positive239/README.md) 及 [SEC](../physical-sectors238/README.md)。三类物理对照和仍缺的反向估计见 THN §6.4。
