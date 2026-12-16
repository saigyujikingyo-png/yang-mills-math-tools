# 来源及可复核范围

## 原项目

* [第 88 轮普通热表](../physical-loop88/ORDINARY.md) 的 (L1)、(L3)、(L6) 和 §五给真实扩盒上的输入。[STRIPS](../physical-loop88/STRIPS.md) 的两次换轴使用条带分离。[LIMIT](../physical-loop88/LIMIT.md) 说明原极限顺序和带电读数范围。[LOOP-AUDIT](../physical-vacuum88/LOOP-AUDIT.md) 核对反射、奇步和共同压强。
* [PLATEAU](../physical-scale88/PLATEAU.md)、[FROZEN](../physical-flux88/FROZEN.md)、[TENSION](../physical-flux88/TENSION.md)、[RATE](../physical-flux88/RATE.md) 给普通秩条件、中心标号和面积常数。[扭转表](../physical-twist88/README.md) 的带标号结论与本文普通投影分开使用。只搬动原群中心面堆。
* [HARMONIC](../physical-shear86/HARMONIC.md) 的有限格相位试验用于 (C2)。[SCALES](../../2026-12-12/physical-audit84/SCALES.md) 给第一层表的一致端点。[原核输入](../../2026-12-12/physical-rg83/INPUT.md)、[原场读取锥](../../2026-12-12/physical-rg83/CELLS.md) 与 [原层体积和路项](../../2026-12-12/bulk-loop61/SOURCE.md) 用于区分真原格、推前律和路径参数。

核过的十月快照为 `OpenAI-YM-20261028-3456e5e75cf8d4cd558955a5c7638fba2d68f464`。下表路径相对快照根，保留文件 SHA-256。

| 文件 | 所读行及用途 | SHA-256 |
|---|---|---|
| YM/Lattice/Scale.lean | 28–81、99–128，尺度、原周期和奇块长 | d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1 |
| YM/Wilson/Law.lean | 29、55–87，原作用与概率 Haar | 8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c |
| YM/RG/Patch.lean | 50–57、83–98、102–185，局部盒、分支唯一性条件、轴规与预测 | c85cca3ad0fe6c6394a1396f076121f38e254a45b1573126c9560d4c39577e2a |
| YM/RG/Block.lean | 32–79、123–156、158–208，共用站点标签、直连和噪声积分 | f6c75b9e072cf30c89a7a5974d62584d37e429cc575f0c2203dea0a6a7a3c341 |
| YM/RG/History.lean | 45–158、165–250，层间条件与逐点推前 | ab604669cec205cd92020d34e4e672417ab40a0f484621067803548ba7bf81f6 |

## 文献对照

* [T. Kanazawa, Generalizing the Tomboulis–Yaffe Inequality to SU(N) Lattice Gauge Theories and General Classical Spin Systems, arXiv:0808.3442](https://arxiv.org/pdf/0808.3442)，§2，特别是 (29)–(41)。对照中心 Fourier 插入、反射和标准矩形。本文的中段联合读数和十六孔推论须另证。
* [T. G. Kovács 与 E. T. Tomboulis, Vortex waistlines and vortex gas, arXiv:hep-lat/0110123](https://arxiv.org/pdf/hep-lat/0110123)。对照将扭转局限在有边界区域时，外部条件数据在证明中出现的位置。
* [S. Chatterjee, A probabilistic mechanism for quark confinement, arXiv:2006.16229](https://arxiv.org/abs/2006.16229)。读其中心对称与边界条件框架。这里未引用额外的全边界混合假设。

(C1)–(C22) 的组合、适用条件和反例为本稿的推导。未进行 Lean 形式化。运行 `python3 check.py` 可复算有限样本与代数退化情形，不检验所选十月历史是否通过 (66)，也不检验去格距后的角块费用、直路分解或单片矩条件。
