# ETD63 · 障碍、原文及回到同一问题的结果

2027-01-02，接 [ETD62](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/7229c656a20653e5d53bba39d635c1757accc9fb)。按独立数学障碍合并为 20 条。P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 OPEN。公开稿方法、项目内先前引理和本轮结论分列在各证明中。未将外部检索、代码检查、常数改动、交叉审校或发布本身计入。没有进行二十次外部模型调用。

## 同裸参数的两个输入

1. **AF1–2**　高纯度才能启动 [Haldane 平方递推](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/bootstrap.tex#L23-L55)。回查[热保真度式 (4)](https://arxiv.org/pdf/0806.4633#page=4)，把谱比实现为两片联合律，插入额外整数圈并消去第二种测量。[单一三倍周长重叠](AFFINITY.md) 控完整立方差。仍需无折扣和。
2. **AF3–4**　绝对熵的冷端过远。回读[固定裸参数的时间变化](https://arxiv.org/pdf/0809.2842#page=1)、[TA1](../etd55-wilson-local-transplant-20270102/THERMAL.md) 的冷盒减法。改从未缩放的时间斜率反解，保留末项，用原始核控制到对数档数，并以近简并谱证明不可将两种目标互换。[核验](affinity.py)。

## 升温时先拆单键

3. **GT1–2**　单键平移混合若直接比密度会损失过大的指数。读[卷积问题](https://doi.org/10.1016/j.jfa.2013.05.029)及 [Rothaus 引理](https://arxiv.org/pdf/math/0607147#page=24)，对高斯中心间的整条线积分。[混合常数](GAIN.md) 的指数为 $2\delta$，任意其余读数都允许。
4. **GT3**　缺一代价相加可能多出 m。由[高斯信息导数](https://arxiv.org/abs/cs/0412108)和[熵变分](https://web.math.princeton.edu/~rvan/APC550.pdf#page=63)，固定同一终点，用条件得分将 m 种代价加回一份满端信息。得到有参数假设的幂次消失，保留冗余项。
5. **GT4–5**　冗余项不满足独立链式上界。读 [Caputo–Menz–Tetali](https://arxiv.org/abs/1405.0608) 和 [Herbst](https://www.tifr.res.in/~piyush.srivastava/teaching/mon-2018-toolkit/docs/entropy-1.pdf#page=1)，仅检验两族函数，容许不同常数及例外源。强度移位和常数变化不另计。
6. **GT6**　未来读数的有效作用丢失四维局部性。回读 [van Handel 的条件张量化](https://web.math.princeton.edu/~rvan/APC550.pdf#page=63)，把熵检验经独立高斯退回成对切口热浴，只在所需函数上使用。[核验](gain.py)。常数仍 OPEN。

## 局部交换与重抽

7. **FX1**　真实后验似然和补读后的平滑似然不能互换。[真空坍缩 III 的一阶投影](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L13188-L13219)提示先抽出噪声配对项。[FX1](CURRENT.md) 将替换误差精确写成右端响应条件均值。
8. **FX2–4**　两族熵常数仍然太强。回查 [Paulin 等 Definition 2.5](https://tropp.caltech.edu/reports/PMT14-Deriving-Matrix-TR.pdf#page=8)，将交换核用在一个向量右端，内部更新不收费，保留解残差和条件二阶矩的正超限。[核验](current.py) 还反查只更新切口的错误做法。
9. **RT1**　端点只给条件信息。由[辅助变量链算子](https://arxiv.org/pdf/0804.0671#page=7)和 [Rényi 与 Hellinger](https://arxiv.org/abs/1206.2459)，在原后验上将其变为真实似然平方根的 Dirichlet 费用。[重抽链](RETURN.md) 不用 W 作转移。
10. **RT2–3**　向量位移和数据依赖的方向会引入维数。由[正反鞅分解](https://t-kumagai.w.waseda.jp/Cornell-Kuma.pdf#page=23)及 [SC2](../etd60-wilson-cubes-20270102/SCORE.md)，配对正反独立创新串，限制选择方向的倾斜。得跨 k 步平均误差。两串内部各独立，正反之间不作独立假设。
11. **RT4**　V 缺少 NS1 的单记录分解。用[条件独立与全变差](https://arxiv.org/abs/2401.06177)及 [SL1](../etd62-wilson-stars-20270102/SLAB.md) 的双弧核，直接造近乘积密度，再用桥随机候选得到 $\mathcal E_V$ 界。需要更早的迹。
12. **RT5–6**　全链最慢方向可能根本读不到。[真空坍缩 V 双步证明](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L18919-L18940)促使在取范数前保留第二次读出。得到不对易联合谱窗与双链点积检验。[核验](return.py)。慢项仍 OPEN。

## 真实空间薄壳

13. **SH1–2**　不同尺度会否同时失效。读 [Montanari–Semerjian](https://arxiv.org/pdf/cond-mat/0603018#page=4) 和[反射正性 §IX](https://arxiv.org/pdf/1607.07126#page=41)，在同一真实源中用长条、两轨和跨面矩把外壳一根键搬回。[正概率反例](SHELL.md) 同时排除逐源收缩与逐源远块衰减。几何和倾斜在这里合计一次。
14. **SH3**　共同中心轨道上的相关有多少来自翻转。读[同条件副本](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/02-replicas.tex#L34-L90) 和 [Aizenman 等 (3.5)](https://arxiv.org/pdf/1907.06459#page=7)，用割分量交换消除分离项，保留绕圈例外。
15. **SH4**　同数据的非割分量不能直接按独立概率求和。用[连通面计数](https://arxiv.org/pdf/1811.09770#page=28)和 [GS1](../etd62-wilson-stars-20270102/GAUGE.md) 处理分工及拓扑长度，消去中心内的全部远层费用，轨道均值仍在。
16. **SH5**　SH2 的反例是否也破坏原 [FR6](../etd62-wilson-stars-20270102/FAR.md) 加权判据。重新对原生成噪声做负二次指数积分，按局域连通集和未缩放盒迹汇总。[核验](shell.py)。长串弱源坏盒可付，其余未定。

## 时间谱

17. **LW1**　[Pei 定理 1.2](https://hexagonmath.org/pdf/2701.01119v1#page=3) 的极限谱不能直接代替当前周期场。对当前传递模截断，先推到记录上再用 Gram 正性。[低带稿](LOW.md) 显示隐变量处不能当作正测度。
18. **LW2**　截断的零点使对数导数不稳定。用[向量观测恒等式](https://arxiv.org/abs/cs/0412108)的 SC1 乘子先截对数，再比较三份平方根。得到双向一致误差，仍需早迹。
19. **LW3**　希望消去 W，但带符号隐测度上通常的条件风险解释失效。按[凸投影](https://cmps-people.ok.ubc.ca/bauschke/Research/39.pdf#page=3)限制动作并用变分风险，保留高带误差。
20. **LW4**　低带记录还含无限维 w。[测量 Fisher 上界](https://arxiv.org/abs/quant-ph/9808009) 的非归一版本去掉 w，单独处理零零块。[核验](low.py)。未证低带矩阵导数一致界。

脚本数、重放、来源清单、原稿形式化目录检查和同组交叉复核均未另计。
