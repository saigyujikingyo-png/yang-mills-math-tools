# ETD57 · 复核、原始来源与实际回攻

2027-01-02。起点 [ETD56 分支快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/1eb5d648d258d89dfa235e8a545b908f3b2d417c)。P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 OPEN。按仓库沿用的二十次目标，合并同源推论后记录 **7/20，缺 13**。同组审读、过滤器变体、独立重算、重放和来源刷新未额外计数。部分来源在先行计算后回查，已回到推导核实适用条件。

### 公开原稿怎么用

再次比较 [OpenAI 数学仓库固定版本](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/README.md) 与 main，比较时提交相同。仓库标明是未具名内部模型的公开材料，821 篇稿件、386 个系列，验证程度不一。这里只使用公开的原文、源码与索引，未调用内部模型。以 [更新记录](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/history.md) 2026-12-31 条目为准。新近三个物理系列另选了与上轮不同的段落。

|本次重读的源码|本题上实际核对的内容|
|---|---|
|[388 流体 IV，定一次参数覆盖全部有限前缀](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex#L20016-L20060)|BR3 必须先固定参考层和误差，再放任意细的截止。逐 N 各选一次有利参考盒无效。|
|[390 真空引力 V，频带外残余](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L26474-L26509)|CN4 的小误差须带可求和的高能权，单个模的绝对误差不能直接累加。频率与传递能谱是不同对象。|
|[391 牛顿多体 IV，对稀薄输入的控制](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Universal-computation-and-algorithmic-randomness-in-Newtonian-gravity-December-29-2026/build/main.tex#L6451-L6485)|CH5 给到达历史的逐步误差和未决项。若按时完成的部分自选归一，稀薄失败可以全部被删掉。|

这些段落用于检查量词和误差，均计零。直接转用的是 215 与 268 中的正传递、热迹计数、空间插入、参考盒和扇区分解。未借用二维模型的渐近自由系数、孤立极点、旋转群重数或重整化结论。

### 七项实质回攻

|项|遇到的失败和回读的来源|回攻结果、反例、剩余输入|
|---|---|---|
|ST|先升到加倍时间才读软态会丢失体积比例。重读 [Ospina 操作的 Claude 稿 Lemma 4.5](https://rstation.ai/problems/yang_mills/papers/4) 和 [Francescato Lemma 3.2](https://hexagonmath.org/pdf/2612.00919v1#page=8)。|[ST](STRESS.md) 在末档中间读谱，按活动轴保留体积比，严格反证常数从 4 提高到 8.79865。[LS](LIMITS.md) 的割线、五矩回查、等率和幂次判据随复核附上，不另计。仍需同一裸作用的软态实证。|
|SC|单一短时碰撞无法识别带电慢态。[Haldane 扇区反演与质量约束](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/initialization.tex#L12-L90) 及 [O(4) 自旋中心反演](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/07-matching.tex#L494-L542)。|[SC](SECTORS.md) 使用规范中心的八项质量上界和一次中性碰撞，给出共同总量放宽后的有理门槛。两组谱的短时碰撞同为 0.38，漏掉 111 扇区会假通过。真实联合区间仍缺。|
|CH|先估计两边密度再开方有偏。回读 [Mendo，算法 1 和幂函数特例](https://arxiv.org/pdf/1612.08923#page=5) 与 [Lüscher–Weisz 的条件积分](https://arxiv.org/pdf/hep-lat/0108014#page=8)。|[CH](CONDITIONAL.md) 用后验符号和停时构成逐键硬币，固定同一对端点抽两路。用秩一模型检出内层样本少时的严重损失。未解决真实全条件场重抽成本。|
|BR|参考起点不能靠固定盒定性收敛直接传给全体加细。[O(3) 的一次选盒](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex#L26-L109) 与 [乘积向量的几何距离](https://arxiv.org/abs/quant-ph/0307219)。|[BR](BRIDGE.md) 以两张对径片构造保奇异值的条件提升，用联合律 KL 及遗失信息共同支付一次角误差。隐藏标签反例。覆盖整条加细的代价上界仍缺。|
|CN|直接对所有低能副本计费可能随体积指数增长。[O(3) 极点稿热迹乘积与正多项式](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/build/sections/06-counting.tex#L39-L208)。|[CN](COUNT.md) 转轴、补长时矩、双向计数与公倍数比较。先试的相近边界估计不能覆盖扁盒，改为逐轴停止后求和。任意长宽比的截断隙有统一误差，低于两倍阈值的计数随体积至多线性。均需起点。|
|PE|全谱隙本身没有给出周期态局域极限。[O(3) 跨片插入与体积极限](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex#L262-L395)。|[PE](PERIODIC.md) 先插入时间键观测再积分，从最长边逐档封顶。证明条件性周期极限、半空间标准差混合与固定格距反射空间界。未构造连续态。|
|PL|对无界能量只知截断收敛，可能全部激发逃逸。[Wilson 时间规分解](https://arxiv.org/pdf/hep-lat/9804029#page=8)、[自伴正传递](https://doi.org/10.1007/BF01614090) 与 [WG](../etd47-swap-projection-20270101/axis47.md)。|[PL](PLAQUETTE.md) 只在不变向量上消去投影。四键算子下界与单键条件密度给实际一步连通相关下界和格能上界。对固定非零耦合可去掉截断。目标物理单位的上界仍随截止变坏。|

### 旁证与审读边界

另查 [Anthropic 合作稿 §2.1](https://hexagonmath.org/pdf/2611.00174v1#page=9) 的单独真空系数，和 [Google DeepMind Aletheia 附录 C](https://arxiv.org/pdf/2602.21201#page=26) 的秩与行列式。这里只把它们作为反查，未引入二维模对称，也未从试探态数目上界推出真实谱重数。相同来源的重复核对计零。对无质量光子、有质量自由场、隐藏慢态及 CO 局域方向反例，沿用 [DL5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2bc312e58b6ca98f6c34045a874341e85dfb4039/research/convergence-airy-gccr-20261206/etd56-wilson-dilation-20270102/DILATION.md) 的范围，不把高斯或独立链当 Wilson 样本。若出现无质量的同形起点反例，应先查是否舍弃中心、零模或改变了裸参数。

同组分别重读 DL/RF、SD/LK/PI、GA/CO、CN/BR 后修订。明确 BR 的乘积底测度、CN 的 LS4 依赖、冻结边和热迹归一。未复证第三方长篇 RG 定理，未做外部同行审稿或 Lean 验证。未改发布证书。
