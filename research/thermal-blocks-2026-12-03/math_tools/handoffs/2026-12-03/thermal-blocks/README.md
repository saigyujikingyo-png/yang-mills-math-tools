# 普通 Wilson 热圆的逐块亲和度与带符号参考片

研究工具卡 thermal-blocks，2026 年 12 月 3 日。针对原普通周期 SU(2)，保持同一空间、同一裸耦合与末端规范投影。**这一轮给出了有限格的分块上界，尚未证明所需的跨物理盒衰减。**

## 从主控的三圆与轴移开始

对长短圆相对片分布，目标 \(D=1-H^2\)，H 是亲和度。对长圆的第二片作一次固定物理平移，目标 \(\delta=1-H\)。在两种候选分布中公平选一次，按真实样本逐块揭示。记 \(r_i\) 为共同前缀下下一块的条件亲和度，定义
\[
 B=E_{\rm mix}\!\left[1-\prod_i r_i\right].
\]
全程只要一个有界量。任意分块和任意块数下
\[
 B_D\le D\le1-(1-2B_D)_+^2\le4B_D,\qquad B_z/2\le\delta\le2B_z .
\]
一般分布中上界的线性系数 4 不可再缩小。在[主控原式 (19)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/math_tools/handoffs/2026-12-03/thermal-return/AFFINITY.md)的四词、限序和支撑相条件下，若 \(at\sim C\log Q\)，\(B_D=o(1), B_z=O(Q^{-2})\) 足以给 \(3/C\)。目前缺真实全前缀的这两项上端。单个首块和相同周期的零点不能替代它们。

|用法|结果与限制|
|---|---|
|[逐式复核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/thermal-blocks-2026-12-03/research/thermal-blocks-2026-12-03/math_tools/handoffs/2026-12-03/thermal-blocks/AUDIT.md)|GRAM (4)、CHORD (10)、AFFINITY (18) 成立。新式 (B) 将两个有共同 D 的成本在根号内相加。保留反向跃迁、两个独立平移和真实四词。|
|[分块乘积](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/thermal-blocks-2026-12-03/research/thermal-blocks-2026-12-03/math_tools/handoffs/2026-12-03/thermal-blocks/PRODUCT.md)|证明上面两个双向界。另在不等弧的真实中间圆上给出倒数乘积恒等式，可能有大尾。|
|[有限内扫和球谐余量](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/thermal-blocks-2026-12-03/research/thermal-blocks-2026-12-03/math_tools/handoffs/2026-12-03/thermal-blocks/PROFILES.md)|两边各一次真实条件平稳起点可作有限扫描的保守行。任意前缀每律 \(O(\log^3N)\) 个实矩能把整片角度截断误差压到任意固定负幂，仍须估计条件矩本身。|
|[带符号短圆和长圆上端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/thermal-blocks-2026-12-03/research/thermal-blocks-2026-12-03/math_tools/handoffs/2026-12-03/thermal-blocks/RAYS.md)|将正负系数重新分组，两组正振幅的一次比较精确给投影余量的下确界。长圆另用互逆正读数，以两份完整普通样本验收。|
|[原 6³ 回放](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/thermal-blocks-2026-12-03/research/thermal-blocks-2026-12-03/math_tools/handoffs/2026-12-03/thermal-blocks/LINES.md)|对两片各一条直绕线的 12 条链接做条件积分，平移差整链标准误缩小 3.06、3.67、5.77 倍。只有一块，不能得总亏量上端。|

## 数据边界与下一项实验

β=2.510363，四、六、八层各 16 条旧链各 96 帧。六层的对称横移差 J 为 .00145989 ± .00008465，误差为整链标准误。对应固定轴奇差下界的代入数为 .00070219。长圆纯度用二元符号表回溯，前八链选号，后八链异链交乘，所得上端公式的代入数为 .99772156。两种估计方向相反，均无独立验收。第 265 阶段同长圆交换另计。未开新链。

优先在一个固定前缀上做三次对照。先同周期同地址，测有限内扫自身的费用。再同周期移位，最后换不同时长。在同一前缀内可以耦合两边，拟合时要固定地址和位移方向，保留未读链接。跨前缀用独立完成场或另证条件均值上端。上界若在第一个零点已经过大，增加同类前缀不能补救。

## 独立复算

从发行包根运行。需 Python 3、NumPy、SciPy，Lean 4.32.0 检验标量。可选原场重放使用 Linux、g++ 13.3、C++17 和 nice。全部编译在临时目录内，未验证其它工具链的末位一致性。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/thermal-blocks/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/thermal-blocks/check.py --lean --replay --jobs 3
~~~

[26 项锁定输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/thermal-blocks-2026-12-03/research/thermal-blocks-2026-12-03/math_tools/handoffs/2026-12-03/thermal-blocks/inputs.json)取自五个公开包。六份报告包括 180 个有理前缀树、56 个含复相位转移核、504 个正谱窗、256 个有理投影和 48 个交换表。28 条 Lean 只核标量步骤。原场重放核 41472 个旧数值、18432 个新增逐帧值与 4704 个逐链系数。

## 对照来源

主控的 [thermal-return](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/math_tools/handoffs/2026-12-03/thermal-return/README.md)、[diagonal-return](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d7527f8b9d41c2498e2a07de5eb978f05d2848f3/research/diagonal-return-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-return/README.md) 和 [face-library](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c25a3bbfcae2cf6540a560e5477b49b515cff49f/research/face-library-2026-12-03/math_tools/handoffs/2026-12-03/face-library/README.md) 各自保留限序。[资料侧 circle-pins](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/circle-pins-2026-12-03) 提供旧链和单侧条件行，[工具侧上一轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/pressure-passage-2026-12-03) 提供随机平移比较。

[Giusti–Meyer](https://arxiv.org/abs/1011.2727)提供平移接缝的热动量背景，[Daskalakis–Pan](https://arxiv.org/abs/1612.03164)用于对照局域图分解下的 Hellinger 界。角色展开和 Bessel 积分见有限内扫文稿。12 月 3 日扫描的 OpenAI math 3344da59、Anthropic formal-math 487d5598 与费马项目 6e837e75、DeepMind Superhuman 9b620a92 和 AlphaProof Nexus 0647711a 未提供本轮缺失的原场估计。没有引入外部模型的未公开假设。
