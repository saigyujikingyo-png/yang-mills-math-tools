# 第 54 轮分析侧补篇　短圆热熵与单边条件力

**目的**　将同一普通 Wilson 作用的短圆热熵上端改成逐根边、可有限步上控的力差平方和。保留全部中心扇区。树外 \(2L^3+1\) 根边逐根揭示，每次只向当前边加入热噪声。热时间上限和相对误差常数仅依赖于群和度量。另给一个四维强耦合的确定性核验区间。

取 \(t=na\)，\(n\ge4\) 为偶数。\(Z(t)\) 按完整转移的真空本征值归一，\(S_2(t)=2\log Z(t)-\log Z(2t)\)。\(I_n\) 是一张 \(n\) 圆上两对径片的互信息。基本 \(SU(2)\) 的三球热生成元取 \(\Delta\)，热时间取 1。两种读法满足
\[
 .79 I_n\le J_n^{(2)}\le I_n,\qquad S_2(t)\le2I_n,
 \qquad .79 S_2(t)\le J_n^{(4)}\le S_2(t).
\]
其他紧连通群用热核下端代替 .79。

| 需求 | 可复核推导 | 成本或风险 |
|---|---|---|
| 一张热圆给热熵上端 | [HEAT (1)–(6)](HEAT.md) | 已读树和后续前缀均须保留。同时间的反向比较有反例。把目标圆延长固定正物理时长后只损失对数因子 |
| 同时长读出同一热熵 | [FOUR (7)–(10)](FOUR.md) | 外层必须为两倍长度的长圆。短圆的给定前缀可能非常罕见 |
| 有限遍数上下端与截断 | [MEASURE (11)–(14)](MEASURE.md) | 正负支分别保留或放开远片，给定真根后两支独立。短圆预测器不能偷读远片 |
| 直接证明一段原作用上端 | [STRONG (15)–(19)](STRONG.md) | \(18c<1\) 为充分条件。强耦合下给全部空间盒 \(Z(na)-1=O_L(e^{-\alpha n})\)。两档生产耦合都不满足 |
| 对照与旧档 | [RING](RING.md) | 八个可解环、十六份四维原档、有限离散反例分别报告 |

**原群数值**　实归一迹的一般紧矩阵群在 \(\beta=1/20\) 可取 \(\alpha>1.12197502\)。基本 \(SU(2)\) 的单邻边总变差精确为 (18)。在 \(\beta=31/400\)，可取 \(\alpha>2.45098536\)，且 \(12^3\times12\) 上 \(I_{12}<2.7840\times10^{-8}\)。这些是格点单位。旧 \(12^3\times6\) 数据上给出的 2.212、1.202 等仅是 (13) 零次预测费用的经验诊断。

**到物理结论的距离**　[第 54 轮的判据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)要求先固定 \(R\) 细化，再扩盒。取 \(t_R\sim C\log R\)，若力差总量的二重下极限增长幂至多 \(\delta<1\)，则在该文的存在性与相覆盖输入下各支撑相共同 \(\Delta_\xi\ge3(1-\delta)/C\)。当前还缺真实弱裸耦合的同一总量上端。[三维位置路线](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12)及其[时间差代理](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12)允许另一组指数，需另付预测余量或带源代理成本。

## 复算

从压缩包根目录执行。依赖 Python、NumPy、SciPy，前三项离线，第四项只读固定的原场字节。已有原件可用末行替换第四行。

~~~sh
cd math_tools/handoffs/2026-12-12/entropy-forces
export OPENBLAS_NUM_THREADS=1
python3 -B check.py
python3 -B strong.py
python3 -B ring.py
python3 -B fields.py --published
python3 -B fields.py --fields ../../../../scalar/mixed_paired_cover_probe_data
~~~

[工具卡](card.json) · [热熵对照](RESULTS.txt) · [群常数](STRONG.txt) · [可解环](RING.txt) · [原场](FIELDS.txt)。精确算术、浮点检查和理论证明按文件分别标注。没有新增生产链或完整形式化证明。

## 来源核查

* [Holevo 界的有限维证明，定理 12](https://arxiv.org/pdf/quant-ph/0109050#page=12) 适用于 (1) 的有限截断。[Holevo 与 Shirokov](https://arxiv.org/abs/quant-ph/0408176) 讨论一般系综。此处对每个有限分箱先作有限维逼近。
* [Wibisono 与 Jog](https://arxiv.org/abs/1801.06968) 给互信息沿热流变化的方法。本文在紧群上对两种条件密度直接分部积分，不调用热流凸性。
* [Rebeschini 与 van Handel](https://arxiv.org/abs/1308.4117) 讨论 Gibbs 比较定理。(17) 在本作用上逐项算邻边数。[NIST DLMF](https://dlmf.nist.gov/4.36#E1) 的双曲正弦乘积用于求三球极值。
* [Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014) 提供条件分层抽样背景。这里 (11) 的有限步误差来自真实根条件正交，不能由别的观测的降噪率外推。
* 同一项目的[早期整片噪声](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/79b61fbb814b64a46afad04d87b2cf15d54be8c5/research/face-noise-2026-12-03/math_tools/handoffs/2026-12-03/face-noise/HEAT.md)处理不同时间圆的联合亲和度。这里改变了比较的概率律和噪声位置，按前缀逐边读取。沿用[同日外部来源核查](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/SOURCES.md)的原构造与公开资料边界。
