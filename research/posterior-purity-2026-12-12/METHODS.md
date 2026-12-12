# 12 月 12 日的十二份手稿怎样读，怎样实际转用

[发布记录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026)对应所示截图。按[仓库署名](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/README.md)，这是 OpenAI 未具名内部模型的工作。手稿标日 12 月 11 日，收录公告为 12 月 12 日。公告另提到 Levent Alpöge 与同事使用 Claude 的部分重合题目及其 Lean 命题。仅凭公告不能把两组证明视为同一证明。以下归纳据公开文本和检验说明，未取得模型的内部推理轨迹、注意力数据或训练过程。

## 1　从计算复杂性到数论

[11 月 24 日的张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf)原来问许多局部操作如何共享信息。12 月的变换是把同一张表放进实数范数和不同素数处的算术限制。若有人提出一个精确代数关系，它必须同时通过这些检查。关系会沿整条对称轨道传播，因而一次失败可以强迫一大批约束。难点在于定量证明这些约束不能全满足。

下表左两列是稿件的陈述或证明手段。右列是本项目的迁移或限制。采用外部主要结论的推论均以该结论成立为前提。

| 系列与原稿 | 公开结果及关键动作 | 可学习的操作 |
|---|---|---|
| 382 [算术张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) | 共享指标的成本取点集凸包半周长乘指标位数。将实范数误差与可被大二次幂整除的误差同记 | 判断多臂是否真能共享一次抽样。几何成本公式有代数表示假设，不给 Wilson 的信息下界 |
| 382 [阿代尔比较与 Hodge 滤过](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf) | 用全局高度控制各处测量的总偏差。满足高度及可用性条件时，一对嵌入承担一组测试 | 在选证书前先量化测试集合。[共同换接律](MULTI.md)恰能量出代价 |
| 382 [单值群与周期关系](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf) | 某点的多项式关系延至连通单值群的整条轨道，以轨道维数逼出超越次数 | 用真实的中心作用及片置换生成互相约束的行，不能任意赋独立样本数 |
| 382 [复 Schanuel](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026/paper.pdf) | 将 $z$ 写成从 1 到 $e^z$ 的对数积分。输入的有理秩给所有输入及指数值的超越次数下端 | [有限指数和判零](FINITE.md)可查某些阈值与 Gram 子式的精确相消 |
| 382 [阿贝尔簇的 Mumford–Tate](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-Mumford-Tate-conjecture-for-abelian-varieties-December-11-2026/paper.pdf) | 数域上阿贝尔簇各素数比较，并把一阶上同调全周期矩阵的超越次数与群维联系 | 核对不同表示下保护的是同一个对象。未给一般紧群热核的动力学估计 |
| 382 [奇数 ζ 值](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/paper.pdf) | $\pi,\zeta(3),\zeta(5),\ldots$ 联合代数独立，多重 ζ 值用 2、3 词作基 | 对明确已化到这些常数的项查真抵消。未覆盖任意格点积分 |
| 382 [Leopoldt 与 Gross–Kuz’min](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-conjectures-of-Leopoldt-and-Gross-Kuzmin-December-11-2026/paper.pdf) | 正规化 $p$ 进对数先找有理关系，再描述多项式关系和调节子秩 | 先商掉规范恒等式和已知零方向，再测试未知残差 |
| 382 [$p$ 进 Schanuel](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-p-adic-Schanuel-conjecture-December-11-2026/paper.pdf) | 在各素数的指数收敛开圆盘内给秩下端，另讨论代数簇上的局部维数 | 适用域写在输入合同上。开圆盘和实 Wilson 圆不是同一对象 |
| 383 [abc](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/paper.pdf) | 显式截断后可枚举最优常数。另证反常高度的二进区间数上限 | 量化尾误差，区分原则可算、现实可算和本轮已经算完 |
| 383 [Vojta 与强 Bombieri–Lang](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) | 用同余条件构造辅助点，复现一个违反者的整除性。计算例外集和常数 | 围绕同一慢方向构造多个有联系的测试，并支付全部交叉代价 |
| 383 [混合 Shimura 的有效 Zilber–Pink](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/paper.pdf) | 按特殊闭包中的余维区分最优子簇，递归控制次数总和，在给定代数数据时枚举 | 先列哪些中心或对称扇区可以逃逸，再分别设失效条件 |
| 384 [Dedekind ζ 的扩展黎曼假设](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf) | 把偏离临界线的零点转成一段伸缩上持续的素数加权超额。用 Stepanov、Bombieri 式重数与张量秩增量比较 | 同一小量能否多次出现而只付一次主要成本。复制时须同时追踪抬升的秩和误差 |

**核验边界。** 官方 [382 范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)列复数和 $p$ 进 Schanuel、四指数、奇数 ζ 等。它明确排除一般张量界、Hodge 比较、周期单值定理和 Mumford–Tate 等比较命题。[383 范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/383.md)给整数 abc 有效界、Vojta、Lang 和 Zilber–Pink 的具体版本，强有限性未给仅依曲线亏格和数域的统一计数。[384 范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/384.md)含所有数域的扩展黎曼假设。这里核读了官方说明、原稿及目标链接，未独立编译这些 Lean 项目，未核尽全部非形式化证明。正式纠错以[原仓历史](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md)后续版本为准。

## 2　四个能够独立写出的衍生结果

1. **常数的独立性。** 若取复 Schanuel，用 $1,i\pi$，两者在有理数上线性独立，指数为 $e,-1$，故 $e,\pi$ 代数独立。进一步加入独立的正代数数的实对数及其它指数，得到[有限指数和按对数关系合并的规则](FINITE.md)。代数独立本身没有给一个大表上统一的最小奇异值。
2. **组合维数。** 取奇数 ζ 稿的多重 ζ 基底结论。按 2、3 字的末字拆分，权 $w$ 的维数 $d_w=d_{w-2}+d_{w-3}$，$d_0=1$、负标为零。权 0 至 10 维数为 $1,0,1,1,1,2,2,3,4,5,7$。可以先确定线性系统大小，前提是被展开的系数确属这个代数。
3. **整数幂方程的统一截断。** 取 abc 稿的 $c\le K_\varepsilon\operatorname{rad}(abc)^{1+\varepsilon}$。设 $x^p+y^q=z^r=N$ 为本原正整数解，底数至少二，三个指数至少二，$s=1/p+1/q+1/r<1$。把指数排序，最接近一的和来自 $2,3,7$，故 $s\le41/42$。具体地，最小指数至少三时至多 $1/3+1/3+1/4$。最小为二，次小为三时第三至少七，次小为四时第三至少五，次小更大则和至多 $.9$。因 $\operatorname{rad}(xyz)\le xyz\le N^s$，取 $\varepsilon=1/82$ 得 $N\le K_{1/82}N^{83/84}$，即 $N\le K_{1/82}^{84}$。指数也不超过 $\log_2N$。原文的保守 $K_\varepsilon$ 可取以 $10^{15}(1+\lceil1/\varepsilon\rceil)$ 为起点迭代六次二次幂。可枚举性与现实成本相差极大。
4. **零点位置与定量界的距离。** 数域取 $\mathbb Q$ 给普通 RH。若扩展 RH 成立，在 $3/4$ 为中心、半径 $r<1/4$ 的圆内 $1/\zeta_K$ 全纯，Cauchy 给
$$
 |(1/\zeta_K)^{(n)}(3/4)|\le n!r^{-n}\max_{|s-3/4|=r}|1/\zeta_K(s)|.
$$
   右侧边界范数仍随数域和半径改变。原稿对 Artin 函数给临界带中零、极点的位置，不能删除“极点”一词或由此直接推出 Artin 全纯猜想。

## 3　迁移到本项目的四个问题

* **先固定共同对象。** 单条换接能否共用一份中间律？[MULTI](MULTI.md) 给出精确的最坏 KL 和一个反例。所有双份比较容易时，任意多排列共用证书的代价仍可发散。
* **把一次错误放大到可验收量。** [第 61 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md)把支撑相有低能谱的假设扩大成 $R^3e^{-gt}$ 量级的压力下限。要找的是同盒原作用的相反上界。这里与 384 的联系是重数和成本怎样分开计算，未从数论估计直接导出物理界。
* **有限检验先付尾。** [SWITCH](SWITCH.md) 的 21 种先验用 Fourier 尾和几何尾控制理想积分，再对真路径另收一个非负误差。[FINITE](FINITE.md) 展示在一个小格上把单点变成整段的整数证明。
* **把例外写进定理。** [SCALE](SCALE.md) 显式排除一段起始尺寸，并用两个圆长检验中心通量修正。若这一步失效，应先检查时长和未读扇区，不能靠增加同一时长的统计量解决。

这套用法优先搬运可复现的证明动作。对尚未覆盖的 Wilson 量，须重新给出不等式和反例。
