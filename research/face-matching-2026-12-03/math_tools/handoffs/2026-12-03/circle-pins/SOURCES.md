# 来源、同一裸端点与复核范围

2026 年 12 月 3 日。GitHub、INSPIRE、arXiv 的项目索引按 48 小时窗复用，`python3 -B math_tools/tool.py feeds` 输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。另查原论文与代码，保留下列可核步骤。

* [Giusti 与 Meyer 的平移配分](https://arxiv.org/abs/1011.2727) 把热动量的特征函数接到移位边界。此处用移动第二端片地址在同一普通长圆上估相对熵。温度、空间和固定物理位移同时保留。
* [Venkat 与 Weissman 关于失配估计的论文](https://arxiv.org/abs/1110.6654) 给高斯信道中信息量与估计误差的关系。本文采用球面径向变量直接对 $f\log(f/g)$ 求导，消去高斯观测时间，使用真实四元数磁钉条件积分。[DLMF 修正 Bessel Wronskian](https://dlmf.nist.gov/10.28) 给 $k(r)$ 的闭式。没有采用训练误差替代条件均值。
* [十月构造的离散场界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) 和 [运行路径](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L215-L251) 区分固定列表的分离矩和运行参数。本文沿用主控四词传递条件，不从路径相等推导不同周期裸端接近。
* [OpenAI 数学仓的有限体积判据](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex) 可迁移的步骤是先保全真实热迹，再做轴交换。本文只代入本项目已证的 SU(2) 强耦合常数。
* [Anthropic 的形式化工作](https://www.anthropic.com/research/formalizing-fermats-last-theorem) 与 [AlphaProof 公开说明](https://deepmind.google/blog/ai-solves-imo-problems-at-silver-medal-level/) 用于区分形式语句、数值核验和原问题证明。新 20 条 Lean 只审计标量关系。没有把新推导的球面微分、条件律或极限列入形式化范围。

## 原始输入

主控 [thermal-return，91cfbddf](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/math_tools/handoffs/2026-12-03/thermal-return/README.md) 的 55 项[独立包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/wilson-thermal-return-2026-12-03.zip) 已匿名下载，SHA256 `ef35b336f87dab2e8cd386f6beaa1894ad1d3c6324e63b2c31723177af196cfd`。全部与本地逐字节一致，独立解压复核原稿及三份附录、14 条 Lean 算术。另纳入 [seed-envelope](../seed-envelope/README.md) 的 53 项和[已公开三轴增长](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/pressure-tail-2026-12-03)。加原 Wilson 热浴源码，合并相同文件后 98 项输入。

旧短梯、两长批和旧移位表均只按归档摘要复算。新五时长普通圆单独按原种子重放。未找到足以给出指定弱裸耦合下逐弦统一上端的外部结果。
