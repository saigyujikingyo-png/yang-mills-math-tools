# ETD56 · 公开材料、失败处和回攻范围

基点 [918ec261](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/918ec2615dbaefbba3cc99dbee76272a47722f28)。主门 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 OPEN。按 [项目口径](../../../RESEARCH-WORKFLOW.md) 用同一问题入场，合并同一原理的推论。以下六次源文回攻，沿用 20 的研究目标，尚缺 14。未将同组核对、代码重放、重算常数、旁证或不同体积的重复测量加计。文献核对有些在本地推导之后完成，已返回相应步骤重写适用范围。前人已有纯度准则，本次不申报优先权。

|编号|失败的估计|读取范围及回攻|尚缺|
|---|---|---|---|
|DL|把 ETD55 的固定物理边有界直接当作红外衰减，或者把时间加倍后空间仍旧的热谱当成新盒热谱|[OpenAI，Haldane §4，概率平方与两方向插值](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex#L15-L201)、[Grover，高维扩展](https://arxiv.org/abs/2611.07400)、[Francescato，三维 Lemmas 3.1–3.2](https://hexagonmath.org/pdf/2612.00919v1#page=7)。[DL1–4](DILATION.md) 用正迹而非量子自旋链的偶次约束，把末方向递推写成四维的三个压力差与一次平方。用 [dilation.py](dilation.py) 有理夹出不动点，证明一个起点足够|目标作用的起点不等式|
|RF|同一时刻扩张各轴不能覆盖任意长宽比。无限伸长的轴会将短向热迹放大|[总纯度稿 Lemma 4.5、Theorem A](https://rstation.ai/problems/yang_mills/papers/4)。[RF1](RECTANGLE.md) 对每条边用目标边与当前双倍时长的较小值，按活动轴数直接传播最后一个方向的费用。初始量与源文总纯度不同，未互换阈值|未将全谱下界传给一个已构成的连续真空|
|RF–W|小物理盒的正隙并不说明能出现所需起点|[Pei，Theorem 1.1、Proposition 7.4、§7.4](https://hexagonmath.org/pdf/2701.01119v1#page=2) 的绕圈上界。[RF2–3](RECTANGLE.md) 用头两根纯度下界与停边反推，在其假设和对应裸耦合下排除整段更短起点。[rectangle.py](rectangle.py) 核对停边|不能跨裸轨道套用。没有复证其 Hypothesis 2.2|
|SD|两大配分作差的精度差，有限探针给出的互信息下界方向也不对|[Poole 等，式 (1)](https://arxiv.org/pdf/1905.06922#page=2) 的预测上界、[Lüscher–Weisz，§4](https://arxiv.org/pdf/hep-lat/0108014#page=8) 的逐层条件积分。[SD1–3](SEED.md) 从真实对径律转成生成树外的逐键信息，再用三份条件重抽和四元数积分消去未知密度分母。[seed.py](seed.py) 保留同一次抽样平方的错误对照|条件重抽与罕见历史上界|
|SD–WG|平均信息代价未知，能否在原 Wilson 作用上给一个真实通过例|回到 [单键球面弦距，§3 相关段](https://hexagonmath.org/pdf/2610.00341v4#page=8)、[比较定理 §2.3](https://arxiv.org/pdf/1308.4117#page=8) 与 [WG1–2 自含版](../etd47-swap-projection-20270101/axis47.md)。[SD4](SEED.md) 将全厚度交叉比直接用于同端点纯度，横截面只付一次，给出 β=1/14 的有限起点|较强裸参数范围已不能用这一常数|
|LK|原三周长输入要从零耦合积分，连续双缝又要控制接近端点的权|[de Forcrand–Noth，式 (3.1)](https://arxiv.org/pdf/hep-lat/0506005#page=11)、[逆二项似然](https://doi.org/10.1371/journal.pcbi.1008483)、[单键积分](https://arxiv.org/pdf/hep-lat/9804004#page=8)。[LK](LINK.md) 用离散改接的四格混合及两个单键条件概率，单缝项局部消去。[PI](PILOT.md) 以顶边森林积分测第一格，给冷、热两条链的点噪声与分块误差|首格不支付全表，未认证平衡或总和|

### 其余来源及不重复计数的结果

* [Reperta Laboratory 与 Lara，第 1 页、Example 9](https://hexagonmath.org/pdf/2612.07152v1) 给出局域硬约束反例的先例及带附加假设的逆向背景。与其引述的固定格距下极限条件对照后，[GA](AUDIT.md) 限于先加细后扩盒的逐子列压力，给出明确的斜率分支。[CO](CONTROL.md) 在四轴给一个硬约束版本，再用五个矩形时间长度检验整数重数。未用二维严格正权结论推四维规范场。
* [OpenAI 跨年 388 V](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-V-Returning-profiles-and-control-across-viscosities-December-28-2026/build/main.tex#L3599-L3665) 的同步窗口、[390 VI](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L3245-L3306) 的移动条带与弱极限丢失问题，均重读原 TeX 标注段。对照 GA3–4 的固定历史与统一起点。不能把每个尺度实现上极限的不同子列拼接。直接数学来源是上面的纯度与正迹论证。未把引力或流体定理移入 Wilson 作用。
* [Anthropic 合作稿，二维模自举 §2.1](https://hexagonmath.org/pdf/2611.00174v1#page=8) 仅比对非负指数权与单独处理真空，不使用二维模对称。[Google DeepMind Aletheia，App. C p.26](https://arxiv.org/pdf/2602.21201#page=26) 仅回查行列式分解的实际秩与计数，不能用低秩代替热迹中的整数重数。均计零。
* [复算记录](REPLAY.json) 内有原始指令、文件哈希与标准输出。同组交叉核对覆盖 GA 和 DL 的解析推导，未做外部独立审稿或 Lean。上游 PR 中 ETD45 的历史评审不在本次变更范围，未将本轮检查推广到旧脚本。
