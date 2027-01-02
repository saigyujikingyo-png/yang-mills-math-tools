# 跨年物理稿 · 六处证明细节怎样改变本题

上海时间 [1 月 1 日的报道](https://www.ithome.com/1/050/719.htm) 对应 [OpenAI 仓库 12 月 31 日条目](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/history.md)。按该条目直接列出的 55 个 PDF，物理相关的三组是 5 篇无外力流体、6 篇真空引力坍缩和 5 篇牛顿动力学与半经典极限，另 39 份属算术张量曲线。[完整路径和阅读范围](../etd53-wilson-local-rank-20270102/OPENAI-MAP.md)。下文按 TeX 行定位，分开记源文的估计和本轮推导。11 月 15 日的 [Yang–Mills 原稿](../etd53-wilson-local-rank-20270102/COVER.md) 另计。没有核验这 55 篇的全部主定理或形式化工程。

|系列|前轮逐篇定位|本轮加读的证明段|本题受影响的位置|
|---|---|---|---|
|388|[I–V](../etd53-wilson-local-rank-20270102/NS388.md)|V 的同步历史与缓冲区|[MT1–3](MATCH.md) 内外两档截断|
|390|[I–VI](../etd53-wilson-local-rank-20270102/CAUSAL.md)|III 的长周期、IV 的混合端点、VI 的一致逆界|[GM](GRAM.md)、[SS](SHOOT.md)、[ST](STOP.md)|
|391|[I–V](../etd53-wilson-local-rank-20270102/NEWTON.md)|III 的两级逆控制、V 的移动读窗|[MX](MIXED.md) 的导数费用、[ST3](STOP.md) 的取整与次序|

## 1 · 放在相同坐标系后，位置误差仍有代价

[388 V，3599–3665](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-V-Returning-profiles-and-control-across-viscosities-December-28-2026/build/main.tex#L3599-L3665) 比较两条历史时，在腔室缓冲内分开延拓、测试和裁切区域。第 j 个后继时段内的速度含连乘因子，比较乘积会多出 $j+1$ 个插入位置。原稿用缩短的同步时间给 $\sum_{j\ge0}(j+1)(2/n^2)^j$，连末次未完成时段也一致。这里的 n 属于原稿。

对 Wilson 标签不能靠几何相近：一个硬测试翻转就会跳变。MT 对共同短记录要求完全相等，对移植设 $1/64$，对可直接配对的输出设 $1/512$。差的宽度覆盖投影前的块内余数和一格外读。每次与新参考截面比。若每个后继层都从上一层已经截短的表再截一次，内区会逐次消失。额外的插入位置也可单独计价。设加权误差递推的最大传播因子为 $\theta=3/81$，一次标记可落在传播链的任一步或源头，绝对和至多 $\sum_{j\ge0}(j+1)\theta^j=(27/26)^2$ 倍。这一估计不假定相邻误差相消。

## 2 · 长周期的一致性应证明在局部窗口上

[390 III，4370–4518](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L4370-L4518) 先区分固定周期的有限调和维数与增长周期。对冻结系统在一段有界频率上选局部近似原像，再用频率分割组合。气体的年龄截断给有限传播和指数尾，另一算子的逆用第 k 次幂的线性传播范围及几何衰减。紧性是在有多余正则度的固定窗口中用的。最后按条带距离的可和核及 Schur 界求和。

Wilson 自由核只需借用其中可验证的部分。p.128 第 k 条链的**完整依赖**长度是 $O((k+1)M)$，绝对权有 $e^{-c M k}$。GM 在 $k\asymp p/M$ 截断。把这层思想推进到混合气体时，链长要换成一整个相交簇的覆盖数和 D。MX2 先把树、似然、冻结值及同一高斯边缘放在组件内部，再在连通簇外层截断 D。若只逐条截链，很多短链仍能合作绕完一圈。[精确环形例子](mixed.py) 中每个因子都只读两个相邻符号，联合期望却有完整环长的乘积项。

## 3 · 哪个端点该固定

[390 IV，2848–2908](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L2848-L2908) 的长通道对收缩方向取入口数据，对扩张方向取出口数据，并区分局部通过和完整通过的多项式损失。不能从该命题推断 Wilson 有相同的椭圆通道。

它促使我们取消原本额外要求的第二个粗端条件。只在参考物理周期校准粗端。另一盒的真实输入从同一裸耦合及自己的 Wilson 启动进入，粗端允许留在工作带内任一位置。ST2 用首次越界反证，剩余粗积分只付一次点数。反过来，若每盒各选一次成功射击，同一领先渐近式也不保证两个裸参数相差 $o(n^{-4})$。以 $|\Delta\log Z|\le C n^4|\Delta\beta|$ 去代换会留下未知大项。

## 4 · 只看弱极限会漏掉什么

[390 VI，3245–3306](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L3245-L3306) 把假定失效的归一化伴随解平移到选中条带，取局部弱极限。指数权共轭只产生小扰动，排除非零极限后，作者还需一项局部高频论证，才能排除中心质量随弱收敛丢失。投影到不断移动的正交基向量就是这种失效的最简模型，其秩始终为一而每个固定向量读数都趋零。

本题先做加权再求和，完整范数含重数。令 $W_m=p_m^4\log(eB_m)$，$z_m=W_m d_m$。SS3 给
$$
 z_{m-1}\le (3/81)z_m+W_{m-1}\tau_m .
$$
故也允许**非逐点**的源预算。若 $\sup(z_N+\sum W_{m-1}\tau_m)\le E$，从 $W_k>4E$ 开始即可排除出带，且 $\sum z_m\le27 E/26$。配合 SS2，只需另付真实标量方向的试探差正部，见 SS4。ST 采用较易检查的逐点高幂作为充分条件。不能以固定输入全列收敛替代这个预算。

## 5 · 一次响应与二次余量要分别计数

[391 III，12404–12470](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Tidal-observation-and-steering-in-the-Newtonian-N-body-problem-December-29-2026/build/main.tex#L12404-L12470) 的末端逆控制先把实际指令参数拉回校准坐标。线性参数响应只付一次逆变换，二次剩余项至多付两次输入变换加一次逆变换。原文的 $0.020A$ 与 $0.060A$ 是其具体尺度，与本题无关。

在 MX 取周期 Hessian 时，单个导数有 $(t')^{-1}$，二阶付 $(t')^{-2}$。对 l 个组件乘积，多出至多 $l^2$ 种导数位置。按每簇完整覆盖 D 吸收后再对长簇付指数，而不是先按大盒枚举两个任意位置。强制权的归一化还有一个不同量级。$w^{-1}$ 大过任意固定耦合幂，故 $e^{-cM}$ 一般不够，原稿 p.158 也特意区分。MT 要求对数成本纳入入场条件，不允许将所有“很小”项合并成同一个数。

## 6 · 读窗变大并不使联合概率单调

[391 V，6352–6381](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6352-L6381) 区分同一时刻单个窗的嵌套和连续读数的联合律。在论文的初始收敛、绝对连续和实验设定下，联合律的总变差极限可以遍历 $[0,e]$，e 是落入两端失效事件并集的经典概率。该论断不能直接当成格点规范场的反例。

可在两维亲自检查。初态 $x=(1,-1)/\sqrt2$，先投到第一坐标，再投到 $(1,1)/\sqrt2$ 的张成空间，连续通过概率 $1/4$。将第一个窗扩为恒等，概率降为 0。[stop.py](stop.py) 作精确核对。故本轮只对由完整正传递产生的**压力**用逐轴单调性。ST3 把不可分块的 j 向下舍到 r 时不搬动观测投影，且始终保持同一 N 和同一裸耦合。对联合记录仍沿用 [RC](../etd53-wilson-local-rank-20270102/RECORD.md) 的真实乘积。

## 本轮可证伪的下一问

在相同窗口、共同裸参数下，用同一完整记录的有限提升枚举，找最小的**短**规则组件，使得两边的单位场值、二阶导数或多重性不同。这会直接驳倒 MX1 的 L。如果查出差别只在阈值外的长记录，转查其加权命中和。即使 L 通过也要继续查下一步 F 对后续规约的依赖。这个测试能区分一个局部约定错误和真正的长距离损失。

