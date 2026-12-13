# 公开方法筛选与本轮取舍

日期为 2026 年 12 月 13 日。记录针对这次判断有用的材料和未采用原因。
[项目来源快照](feeds.json) 按原有的轮询间隔读 11 个来源，
保留各条自身检查时刻。公开仓库的提交记录不代表学术认可。
本研究只吸收公开手稿中能明确陈述的构造和核验方式。
模型未公开的推理过程、注意力分配与训练细节没有作为证据。

## 1　张量几何给出哪些可操作步骤

* [OpenAI 的十二月记录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md) 把第 382 组算术工作与此前的欧氏张量工作联系起来。
  [欧氏引言](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L116) 中可转用的做法是先摆放各条张量腿，
  让一张共享标签的价格由跨越它的切割决定，再以投影长度平均这些切割。
  [GEOMETRY](GEOMETRY.md) 为真热圆的概率谱重写这条链，
  用层状空间正交化、经验频数和全部交叉得到 (G1)。
  这只给指定类上界，没有在所有张量上构造一个谱点。
* [算术稿的单切割证明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L391-L480) 用子式的整除下端与奇值上端。
  其后更一般的比较容纳实误差及模误差。这里取单切割的有限维部分，
  在 [MIXED](MIXED.md) 同时放入多个互素模数和一列递进的实近似。
  保留同一张清分母整数表。不将原 Wilson 积分当精确整数，也未调用
  Schanuel、Mumford–Tate 或其他数论猜想。
* [同版第 382 组形式化说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md) 明列比较器的覆盖边界。
  一般张量界不在该页列明的形式化结论内。本文的解析论证也不是 Lean 证书。
* [加权切片秩](https://arxiv.org/abs/2012.14412)、
  [高阶张量的量子泛函](https://arxiv.org/abs/2604.18283)
  和[渐近谱连通性](https://arxiv.org/abs/2611.34664) 提供比较背景。
  本文只用实际切割的展平秩。连通性及单个谱点不会给出 Wilson 热迹上端。

## 2　近似、共享标记与原路径

| 原始材料 | 在本轮中的使用与限制 |
|---|---|
| [Cuff 的信道合成](https://arxiv.org/abs/1208.4415) 与[软覆盖](https://arxiv.org/abs/1605.06396) | [CAPACITY](CAPACITY.md) 用截断似然比和样本平均的二阶矩。变化中信道及标签表逐项给界。 |
| [Yu–Tan](https://arxiv.org/abs/1709.02168)、[Tyagi–Watanabe](https://arxiv.org/abs/1805.04625) | 固定信道的强逆结果和换测度方法。[OVERLAP](OVERLAP.md) 直接处理随距离趋零的相关、重叠测度和有残余相关的同一费用。 |
| [Braverman 等对 Krivine 的研究](https://arxiv.org/abs/1103.6161) | [BRIDGE](BRIDGE.md) 与 [FIBER](FIBER.md) 用奇张量及高斯符号舍入。[SINE](SINE.md) 用逐标签正弦乘子和反双曲正弦预处理控制二阶余量。不需要最优 Grothendieck 常数。 |
| [Jarzynski 换元](https://arxiv.org/abs/cond-mat/0109461) 和[双向接受率](https://arxiv.org/abs/0809.2256) | [OPEN](OPEN.md) 分别处理正反概率、真实雅可比和条件亲和损失。路径可逆不保证有正的物理接受率。 |
| [用流改进的 Jarzynski 重整化](https://arxiv.org/abs/2612.06428) | 可启发选择可逆图，但未给这里的四维规范不变原轨迹上端。图的拟合损失不能代替两臂未读条件律的误差。 |
| [Mityagin 实解析零集](https://arxiv.org/abs/1512.07276) | [WARD](WARD.md) 群推广中仅用非零实解析函数的零集为零测。 |
| [Anthropic 的费马形式化工作](https://www.anthropic.com/research/formalizing-fermats-last-theorem) 与[黎曼问题研究](https://www.anthropic.com/research/riemann-zeta) | 借鉴将陈述、依赖和验证范围分开记录。没有引用未核对的数论结论。 |
| [Google DeepMind 的公开题组](https://github.com/google-deepmind/superhuman) | 仅用于审阅用例分组，未找到可直接替代四维低温压力的输入。 |

同批 arXiv 中，[二维空间紧 U(1) 的张量网络](https://arxiv.org/abs/2612.16889)
适合对照通量管的离散试量。[含物质的硬件格点研究](https://arxiv.org/abs/2612.15713)
和[自对偶理论离壳关系](https://arxiv.org/abs/2612.06426) 的动力学与这里不同，
未计入原 Wilson 正号。来源快照仅是导航，覆盖不到全部出版物。

## 3　和主项目的具体接点

* [第 92 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e81305ce408ff339f900e746acb04b5505656c11/research/physical-balance92-2026-12-13/math_tools/handoffs/2026-12-13/physical-balance92/README.md) 取相容真实形状表下的普通全迹门槛。这里用
  \(7/4<1.79721\ldots\)，保留充分大的起点要求和同一空间。四元数的模型参数与
  [原有有限群重放](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e81305ce408ff339f900e746acb04b5505656c11/research/physical-balance92-2026-12-13/math_tools/handoffs/2026-12-13/physical-balance92/rotor.py) 对齐，计算另行实现。
* [第 93 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2c0e9a3bc01e55eafd2618e6b919f6150f2caf80/research/physical-partner93-2026-12-13/math_tools/handoffs/2026-12-13/physical-partner93/README.md) 以真实原圆作根。半正定更新的一次两票规则与
  [OPEN](OPEN.md) 双向可逆换元、[FLOW](FLOW.md) 非归一票比分别计量。
* [第 94 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7fe2a01c2ba2ccf8fcf1222d108d16ddce8d0075/research/physical-speed94-2026-12-13/math_tools/handoffs/2026-12-13/physical-speed94/README.md) 的配置扩散低窗给出 [FIBER](FIBER.md) 的条件输入，
  本文在该条件下改用一个字符的有界乘积检验。
* [第 95 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/README.md) 以信息密度和低秩作必要条件。
  [RANK](RANK.md) 反向构造有时间代价，[SHARP](SHARP.md) 证明
  对一般正转移不能缩掉。长圆生成片的 (L3)–(L4) 由主控随后提出，
  [FLOW](FLOW.md) 独立核对归一、条件信息和对数凸性，保留主控归属。
* 本组对第 92、94、95 轮引用的逐相结论均依赖相应原稿的分析假设。
  这里没有重新验证十月全部存在性构造，也没有新增四维生产链。

* [第 96 轮的真实生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md)
  结合本侧 [OPEN](OPEN.md) 与主控的长圆条件平方。(3)–(4) 的独立核对在
  [FLOW](FLOW.md)，[共同解码](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/MIXED.md)
  的壳历史及解码收费在 [SWAP](SWAP.md)。主控
  [BINARY (18)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/BINARY.md)
  独立得到了二元模型的同一首项。[OVERLAP](OVERLAP.md) 保留三项代价的单份归约。
